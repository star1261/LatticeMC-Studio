// Optional diagnostics for this application's nested transport graph.
// Build in an isolated directory. This target is excluded from all speed tests.
// CUPTI 12.9 activity API. Only kernel names and timings are recorded.
#include <cupti.h>
#include <cuda_runtime_api.h>
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <map>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>

#if CUPTI_API_VERSION != 28
#  error The optional activity recorder has only been checked against CUPTI 12.9.
#endif

namespace lattice_trace {
namespace {
using U64 = std::uint64_t;
struct Record {
    U64 start, end, node;
    unsigned graph, stream, context, device, symbol, registers, spill;
    int blocks, threads;
};
struct Log {
    std::atomic<unsigned> errors{};
    std::atomic<std::size_t> dropped{};
    std::mutex mu;
    std::map<std::string,unsigned> functions;
    std::vector<Record> data;
    CUpti_SubscriberHandle subscription{};
};
Log& storage() {
    // The callback may free its last buffer after main has returned.
    static auto* ptr = new Log;
    return *ptr;
}

void step(CUptiResult err, const char* what) {
    if (err != CUPTI_SUCCESS) {
        const char* detail = nullptr;
        cuptiGetResultString(err, &detail);
        throw std::runtime_error(std::string("CUPTI ")+what+": "+(detail ? detail : "error"));
    }
}
void CUPTIAPI listener(void*,CUpti_CallbackDomain,CUpti_CallbackId,const void*) {}
void CUPTIAPI request(std::uint8_t** bytes,std::size_t* n,std::size_t* records) noexcept {
    *n = 8*1024*1024;
    *records = 0;
    *bytes = static_cast<std::uint8_t*>(std::malloc(*n));
    if (!*bytes) {
        *n = 0;
        ++storage().errors;
    }
}

void CUPTIAPI collect(CUcontext ctx, std::uint32_t stream, std::uint8_t* bytes,
                      std::size_t, std::size_t valid) noexcept {
    auto& log = storage();
    try {
        if (valid > 0) {
            std::lock_guard<std::mutex> lock(log.mu);
            CUpti_Activity* rec = nullptr;
            while (true) {
                auto status = cuptiActivityGetNextRecord(bytes, valid, &rec);
                if (status == CUPTI_ERROR_MAX_LIMIT_REACHED) break;
                if (status != CUPTI_SUCCESS) { ++log.errors; break; }
                if (rec->kind != CUPTI_ACTIVITY_KIND_CONCURRENT_KERNEL) continue;
                auto const& k = *reinterpret_cast<CUpti_ActivityKernel9 const*>(rec);
                if (!k.start || k.end <= k.start || !k.name || log.data.size() >= 2000000) {
                    ++log.errors;
                    continue;
                }
                auto id = log.functions.try_emplace(k.name,static_cast<unsigned>(log.functions.size()));
                log.data.push_back({k.start,k.end,k.graphNodeId,k.graphId,k.streamId,k.contextId,
                                    k.deviceId,id.first->second,k.registersPerThread,k.localMemoryPerThread,
                                    k.gridX*k.gridY*k.gridZ,k.blockX*k.blockY*k.blockZ});
            }
        }
        std::size_t missed = 0;
        if (cuptiActivityGetNumDroppedRecords(ctx,stream,&missed) != CUPTI_SUCCESS) ++log.errors;
        log.dropped += missed;
    } catch (...) {
        ++log.errors;
    }
    std::free(bytes);
}
} // namespace

void start() {
    auto& log = storage();
    log.data.reserve(250000);
    step(cuptiSubscribe(&log.subscription,listener,nullptr),"subscribe");
    step(cuptiActivityRegisterCallbacks(request,collect),"activity callbacks");
    step(cuptiActivityEnable(CUPTI_ACTIVITY_KIND_CONCURRENT_KERNEL),"kernel tracing");
}

void finish() {
    if (cudaDeviceSynchronize()!=cudaSuccess) throw std::runtime_error("CUDA trace synchronization failed");
    step(cuptiActivityDisable(CUPTI_ACTIVITY_KIND_CONCURRENT_KERNEL),"disable");
    step(cuptiActivityFlushAll(CUPTI_ACTIVITY_FLAG_FLUSH_FORCED),"flush");
    auto& log = storage();
    step(cuptiUnsubscribe(log.subscription),"unsubscribe");
    std::lock_guard<std::mutex> lock(log.mu);
    if (log.errors || log.dropped || log.data.empty())
        throw std::runtime_error("Incomplete CUDA trace: errors="+std::to_string(log.errors.load())+
                                 ", lost="+std::to_string(log.dropped.load())+
                                 ", records="+std::to_string(log.data.size()));
    std::sort(log.data.begin(),log.data.end(),[](Record a,Record b){return a.start<b.start;});
    std::ofstream f;
    f.exceptions(std::ios::badbit|std::ios::failbit);
    f.open("cuda-symbols.tsv");
    f << "id\tkernel\n";
    for(auto const& v:log.functions) {
        if(v.first.empty() || v.first.find_first_of("\n\t\r")!=std::string::npos)
            throw std::runtime_error("Unexpected kernel label");
        f << v.second << '\t' << v.first << '\n';
    }
    f.close();
    f.open("cuda-events.csv");
    f << "start_ns,end_ns,device,context,stream,graph,node,kernel,blocks,threads,registers,local_bytes\n";
    for(auto v:log.data)
        f << v.start << ',' << v.end << ',' << v.device << ',' << v.context << ',' << v.stream
          << ',' << v.graph << ',' << v.node << ',' << v.symbol << ',' << v.blocks << ','
          << v.threads << ',' << v.registers << ',' << v.spill << '\n';
    f.close();
    f.open("cuda-trace.csv");
    f << "api,kernels,symbols,lost,errors\n" << CUPTI_API_VERSION << ',' << log.data.size() << ','
      << log.functions.size() << ',' << log.dropped << ',' << log.errors << '\n';
    f.close();
}
} // namespace lattice_trace
