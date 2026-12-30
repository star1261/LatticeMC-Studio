// Sparse post-step reactions for the Geant4 water benchmark. Uses the same
// public Celeritas model views, executors and InteractionApplier as the normal
// dispatch. The specialized photon executors use their original translation unit.
#include "PostQueue.cuh"
#include "celeritas/global/ActionSequence.hh"
#include "celeritas/track/TrackInitParams.hh"
#include "celeritas/em/model/MollerBhabhaModel.hh"
#include "celeritas/em/executor/MollerBhabhaExecutor.hh"
#include "celeritas/em/model/SeltzerBergerModel.hh"
#include "celeritas/em/executor/SeltzerBergerExecutor.hh"
#include "celeritas/em/model/RelativisticBremModel.hh"
#include "celeritas/em/executor/RelativisticBremExecutor.hh"
#include "celeritas/em/model/LivermorePEModel.hh"
#include "celeritas/em/executor/LivermorePEExecutor.hh"
#include "celeritas/em/model/RayleighModel.hh"
#include "celeritas/em/executor/RayleighExecutor.hh"
#include "celeritas/em/model/EPlusGGModel.hh"
#include "celeritas/em/executor/EPlusGGExecutor.hh"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string_view>
#ifdef LATTICE_TRACE_KERNELS
#include <vector>
#endif

namespace lattice_queue {
namespace {
using namespace celeritas;
constexpr char const* tags[groups]={
    "ioni-moller-bhabha","brems-sb","brems-rel","photoel-livermore",
    "g4-compton-scatter","g4-pair-conversion","scat-rayleigh","annihil-2-gamma"};
void ok(cudaError_t e) {
    if(e!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(e));
}
void need(bool v,char const* msg) {
    if(!v) throw std::runtime_error(msg);
}

#ifdef LATTICE_TRACE_KERNELS
// Diagnostic build only, one graph and one field. Copy the task counts after
// indexing and before dispatch, with no host synchronization inside the loop.
constexpr unsigned trace_limit=65536;
__device__ unsigned queue_lengths[trace_limit*groups];
__global__ void sample_queue_lengths(Stats const* stats) {
    auto step=stats->steps-1;
    if(step<trace_limit)
        queue_lengths[step*groups+threadIdx.x]=stats->size[threadIdx.x];
}

void save_queue_lengths(std::uint64_t steps) {
    need(steps<=trace_limit,"Queue trace capacity exceeded");
    std::vector<unsigned> lengths(steps*groups);
    ok(cudaMemcpyFromSymbol(lengths.data(),queue_lengths,lengths.size()*sizeof(unsigned)));
    std::ofstream file("dispatch-lengths.csv");
    file<<"step";
    for(auto tag:tags) file<<','<<tag;
    file<<'\n';
    for(std::uint64_t i=0;i<steps;++i) {
        file<<i+1;
        for(unsigned g=0;g<groups;++g) file<<','<<lengths[i*groups+g];
        file<<'\n';
    }
    file.close();
    need(bool(file),"Could not save queue trace");
}
#endif

// Queue at most one slot ID per original thread. Block size is a multiple of
// the warp size. The predicate is the exact post-step ActionId test used in
// IsStepActionEqual. No assumptions about the energy or parent are needed.
__global__ void index_actions(CoreParamsPtr<MemSpace::native> params,
                              CoreStatePtr<MemSpace::native> state,
                              Map map, Stats* stats, unsigned* slots, unsigned count) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i==0) ++stats->steps;
    if(i>=count)return;
    CoreTrackView track(*params,*state,ThreadId{i});
    unsigned id=track.sim().post_step_action().unchecked_get();
    unsigned code=id<action_limit?map.groups_by_action[id]:0;
    if(!code) return;
    unsigned g=code-1;
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 700
    unsigned lane=threadIdx.x&31u;
    unsigned peers=__match_any_sync(__activemask(),g);
    int leader=__ffs(peers)-1;
    unsigned start=0;
    if(lane==unsigned(leader)) {
        unsigned n=__popc(peers);
        start=atomicAdd(&stats->size[g],n);
        atomicAdd(&stats->queued[g],static_cast<unsigned long long>(n));
        atomicAdd(&stats->input_warps[g],1ULL);
    }
    start=__shfl_sync(peers,start,leader);
    unsigned entry=start+__popc(peers&((1u<<lane)-1));
#else
    unsigned entry=atomicAdd(&stats->size[g],1u);
    atomicAdd(&stats->queued[g],1ULL);
    atomicAdd(&stats->input_warps[g],1ULL);
#endif
    if(entry>=count) atomicOr(&stats->errors,8u);
    else slots[g*count+entry]=i;
}
} // namespace

Queue::~Queue() noexcept {
    if(slots_) cudaFree(slots_);
    if(device_) cudaFree(device_);
    if(host_) cudaFreeHost(host_);
}

void Queue::prepare(celeritas::StepperInput const& input,DeviceState& state,
                    unsigned mask,cudaStream_t stream) {
    using namespace celeritas;
    need(mask && mask<(1u<<groups) && stream && !device_ && state.size()>0 &&
         state.size()<=131072 && !state.has_action_range() && state.ref().track_slots.empty()
         && input.params->init()->track_order()==TrackOrder::init_charge,
         "Reaction queues require ordinary unsorted slots in charge-initialization order");
    int next=-1;
    for(auto const& ptr:input.actions->actions().step()) {
        auto const& a=*ptr;
        auto label=a.label();
        if(next<0) {
            if(label=="physics-discrete-select") next=0;
            continue;
        }
        if(next==int(groups)) {
            need(label=="geo-boundary","Unexpected additional model after reaction dispatch");
            ++next;
            break;
        }
        auto id=a.action_id().get();
        need(id<action_limit && label==tags[next] && a.order()==StepActionOrder::post,
             "Unexpected model in reaction dispatch");
        for(int j=0;j<next;++j) need(id!=ids_[j],"Repeated model action ID");
        ids_[next]=id;
        if(mask&(1u<<next)) map_.groups_by_action[id]=static_cast<unsigned char>(next+1);
        ++next;
    }
    need(next==int(groups)+1,"Missing reaction sequence");
    mask_=mask;
    stream_=stream;
    capacity_=state.size();
    ok(cudaMalloc(&slots_,sizeof(unsigned)*capacity_*groups));
    ok(cudaMalloc(&device_,sizeof(Stats)));
    ok(cudaMallocHost(&host_,sizeof(Stats)));
    ok(cudaMemsetAsync(device_,0,sizeof(Stats),stream));
}

bool Queue::dispatch(Action const& a,celeritas::CoreParams const& core,DeviceState& state) {
    using namespace celeritas;
    if(!mask_)return false;
    auto id=a.action_id().get();
    if(id>=action_limit || !map_.groups_by_action[id])return false;
    auto g=static_cast<unsigned>(map_.groups_by_action[id])-1u;
    need(g<groups && a.label()==tags[g] && id==ids_[g] && state.size()==capacity_ &&
         !(used_&(1u<<g)),"Changed action during queue capture");
    if(!used_) {
        ok(cudaMemsetAsync(device_->size,0,sizeof(device_->size),stream_));
        index_actions<<<(capacity_+255)/256,256,0,stream_>>>(
            core.ptr<MemSpace::native>(),state.ptr(),map_,device_,slots_,capacity_);
        ok(cudaPeekAtLastError());
#ifdef LATTICE_TRACE_KERNELS
        sample_queue_lengths<<<1,groups,0,stream_>>>(device_);
        ok(cudaPeekAtLastError());
#endif
    }
    used_|=1u<<g;
    View q{device_,slots_,capacity_,g,a.action_id()};
    switch(g) {
        case 0: kern::submit(core,state,q,
            MollerBhabhaExecutor{dynamic_cast<MollerBhabhaModel const&>(a).device_ref()},stream_);break;
        case 1: kern::submit(core,state,q,
            SeltzerBergerExecutor{dynamic_cast<SeltzerBergerModel const&>(a).device_ref()},stream_);break;
        case 2: kern::submit(core,state,q,
            RelativisticBremExecutor{dynamic_cast<RelativisticBremModel const&>(a).device_ref()},stream_);break;
        case 3: kern::submit(core,state,q,
            LivermorePEExecutor{dynamic_cast<LivermorePEModel const&>(a).device_ref()},stream_);break;
        case 4: case 5: photon(a,core,state,q,stream_);break;
        case 6: kern::submit(core,state,q,
            RayleighExecutor{dynamic_cast<RayleighModel const&>(a).device_ref()},stream_);break;
        case 7: kern::submit(core,state,q,
            EPlusGGExecutor{dynamic_cast<EPlusGGModel const&>(a).device_ref()},stream_);break;
        default: throw std::runtime_error("No device executor for reaction");
    }
    return true;
}

void Queue::check_capture() const {
    need(used_==mask_,"Not all requested reactions are queued");
}

void Queue::transfer() {
    if(mask_) ok(cudaMemcpyAsync(host_,device_,sizeof(Stats),cudaMemcpyDeviceToHost,stream_));
}

void Queue::verify(std::uint64_t steps) const {
    if(!mask_)return;
    auto& h=*host_;
    need(h.steps==steps && steps && !h.errors,"Reaction queue evidence is inconsistent");
#ifdef LATTICE_TRACE_KERNELS
    save_queue_lengths(steps);
#endif
    std::ofstream out("dispatch.csv");
    out<<"id,action,enabled,capacity,steps,nonempty,peak,submitted,processed,input_warps,output_warps\n";
    for(unsigned i=0;i<groups;++i) {
        bool enabled=mask_&(1u<<i);
        need(h.peak[i]<=capacity_ && h.queued[i]==h.processed[i] && h.nonempty[i]<=steps &&
             h.queued[i]<=std::uint64_t(capacity_)*h.nonempty[i] &&
             h.queued[i]>=h.nonempty[i] && h.queued[i]>=h.input_warps[i] &&
             h.input_warps[i]>=h.output_warps[i] && h.output_warps[i]>=h.nonempty[i] &&
             h.queued[i]<=32*h.output_warps[i] && (enabled || !h.queued[i]),
             "Invalid reaction queue counters");
        out<<ids_[i]<<','<<tags[i]<<','<<enabled<<','<<capacity_<<','<<h.steps<<','
           <<h.nonempty[i]<<','<<h.peak[i]<<','<<h.queued[i]<<','<<h.processed[i]<<','
           <<h.input_warps[i]<<','<<h.output_warps[i]<<'\n';
    }
    out.close();
    need(bool(out),"Could not save reaction counters");
    std::cout<<"reaction_mask="<<mask_<<" steps="<<h.steps<<" stats_bytes="<<sizeof(Stats)
             <<" index_bytes="<<sizeof(unsigned)*capacity_*groups<<'\n';
}
} // namespace lattice_queue
