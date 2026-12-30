#include "RunLimits.hh"
#include "DevicePrecision.hh"
#include <cuda_runtime.h>
#include <math_constants.h>
#include <cstdio>
#include <string>
#include <type_traits>

namespace lattice_precision {
namespace {
static_assert(std::is_trivially_copyable<Checkpoint>::value, "Checkpoint must be a POD transfer");
static_assert(sizeof(Checkpoint) % alignof(Batch) == 0, "Misaligned scratch storage");

void check(cudaError_t status) {
  if (status != cudaSuccess)
    throw std::runtime_error(std::string("GPU precision: ") + cudaGetErrorString(status));
}

void check_pointer(void const* p) {
  if (!p) throw std::runtime_error("Missing precision input");
  cudaPointerAttributes attr{};
  check(cudaPointerGetAttributes(&attr,p));
  if ((attr.type!=cudaMemoryTypeDevice && attr.type!=cudaMemoryTypeManaged)
      || attr.devicePointer!=p)
    throw std::runtime_error("Precision inputs must be CUDA device pointers");
}

// Parallelize independent events and counters, never the order of additions
// within a counter. A tree reduction can change a threshold decision by 1 ulp.
__global__ void merge(Batch const* parts, int shards, Batch* compact,int const* event) {
  int lane=threadIdx.x;
  auto id=(event ? *event : 0)+int(blockIdx.x);
  parts+=std::size_t(id)*shards;
  Batch& dest=compact[id];
  if (lane<4) {
    double energy=0.;
    for (int k=0;k<shards;++k) energy=__dadd_rn(energy,parts[k].edep[lane]);
    dest.edep[lane]=energy;
  } else {
    unsigned long long count=0;
    for (int k=0;k<shards;++k) {
      auto part=lane==4 ? parts[k].hits : parts[k].outside;
      if (count+part<count) {
        // An overflow cannot look like a valid batch in either output path.
        count=lane==4 ? 0ULL : 1ULL;
        break;
      }
      count+=part;
    }
    if (lane==4) dest.hits=count;
    else dest.outside=count;
  }
}

// Two warps allow the serial packet digest and the three independent
// Welford recurrences to make progress together. Match Precision.hh in
// binary64, including rounding after the product in the M2 update.
__global__ void assess(Batch const* batch, int n, int stride, std::uint64_t const* hashes,
                       int goal_bp, int previous, double seconds, Checkpoint* out,int const* event) {
  if(event) {
    n=*event+1;
    if(n<12 || n%2) return;
    out+=n/2-6;
    previous=n==12 ? 0 : (out-1)->streak;
  }
  __shared__ double rse[3];
  int lane=threadIdx.x;
  std::uint64_t hash=14695981039346656037ULL;
  bool missing=false;
  if (lane==0) {
    for (int i=0;i<n*50;++i) {
      auto h=hashes[i];
      missing=missing || !h;
      hash=(hash^h)*1099511628211ULL;
    }
  } else if (lane>=32 && lane<35) {
    int g=lane-32+1;
    double mean=0., m2=0.;
    bool ok=true;
    for (int i=0;i<n;++i) {
      double x=0.;
      for (int j=i*stride;j<(i+1)*stride;++j) {
        Batch const& b=batch[j];
        double e=b.edep[g];
        ok=ok && b.hits && !b.outside && isfinite(e) && e>=0.;
        x=__dadd_rn(x,e);
      }
      double diff=__dsub_rn(x,mean);
      mean=__dadd_rn(mean,__ddiv_rn(diff,double(i+1)));
      m2=__dadd_rn(m2,__dmul_rn(diff,__dsub_rn(x,mean)));
    }
    // Zero mean is a valid (unmet) precision target. Negative RSE marks
    // invalid input or numerical overflow and is converted to a host error.
    double se=__dsqrt_rn(__ddiv_rn(m2>0. ? m2 : 0.,double(n*(n-1))));
    rse[g-1]=ok && isfinite(mean) && isfinite(m2)
              ? (mean>0. ? __ddiv_rn(se,mean) : CUDART_INF) : -1.;
  }
  __syncthreads();
  if (lane==0) {
    double goal=__ddiv_rn(double(goal_bp),10000.);
    bool valid=rse[0]>=0. && rse[1]>=0. && rse[2]>=0.;
    bool pass=valid && rse[0]<=goal && rse[1]<=goal && rse[2]<=goal;
    // Negative block counts carry failures in the same single transfer.
    *out=Checkpoint{missing ? -1 : (valid ? n : -2), {rse[0],rse[1],rse[2]},
                    pass ? previous+1 : 0,hash,seconds};
  }
}
} // namespace

Device::Device(Grid const& g)
    : parts_(g.batches), count_(g.batch_count), shards_(g.shards) {
  if (g.host_only || count_<1 || shards_<1 || shards_>1024 || (shards_&(shards_-1)))
    throw std::runtime_error("Invalid GPU precision grid");
  check_pointer(parts_);
  // One allocation. Single-shard scores already have the desired layout.
  check(cudaMalloc(&result_,sizeof(Checkpoint)+(shards_==1 ? 0 : sizeof(Batch)*count_)));
}

Device::~Device() noexcept {
  auto status=cudaFree(result_);
  if (status!=cudaSuccess)
    std::fprintf(stderr,"GPU precision cleanup: %s\n",cudaGetErrorString(status));
}

Batch const* Device::regional(int finished) {
  if (finished<1 || finished>count_) throw std::runtime_error("Invalid batch checkpoint");
  // The scorer may have submitted work to a non-default Celeritas stream.
  check(cudaDeviceSynchronize());
  if (shards_==1) return parts_;
  auto dst=reinterpret_cast<Batch*>(result_+1);
  merge<<<finished,6>>>(parts_,shards_,dst,nullptr);
  check(cudaGetLastError());
  return dst;
}

Checkpoint Device::checkpoint(int finished, int packet, std::uint64_t const* device_hashes,
                              int goal_bp, int prev_streak, double seconds) {
  auto packets=std::int64_t(finished)*packet;
  auto blocks=packets/50;
  // Keep the same integer denominator n*(n-1) used in measure().
  if ((packet!=1 && packet!=50) || finished>count_ || packets<600 || packets%100
      || blocks>std::numeric_limits<int>::max()/(blocks-1)
      || goal_bp<1 || goal_bp>1000 || prev_streak<0 || prev_streak==std::numeric_limits<int>::max()
      || !std::isfinite(seconds) || seconds<0.)
    throw std::runtime_error("Invalid precision checkpoint");
  check_pointer(device_hashes);
  auto batch=regional(finished);
  int n=int(blocks);
  assess<<<1,64>>>(batch,n,50/packet,device_hashes,goal_bp,prev_streak,seconds,result_,nullptr);
  check(cudaGetLastError());
  Checkpoint r{};
  check(cudaMemcpy(&r,result_,sizeof(r),cudaMemcpyDeviceToHost));
  if (r.blocks==-1) throw std::runtime_error("Source packet missing");
  if (r.blocks!=n) throw std::runtime_error("Bad batch at checkpoint");
  return r;
}

Batch const* Device::capture(cudaStream_t stream,int const* event,int packet,
                             std::uint64_t const* hashes,int goal_bp,Checkpoint* history,unsigned width) {
  if(width!=1 && (goal_bp || width!=unsigned(count_))) throw std::runtime_error("Invalid pool merge");
  if(!stream || !event || !hashes || goal_bp<0 || goal_bp>1000 ||
     (goal_bp && (packet!=50 || count_<14 || count_>lattice_limits::max_blocks || count_%2 || !history)))
    throw std::runtime_error("Bad graph precision setup");
  auto compact=reinterpret_cast<Batch*>(result_+1);
  if(shards_!=1) {
    merge<<<width,6,0,stream>>>(parts_,shards_,compact,event);
    check(cudaPeekAtLastError());
  }
  Batch const* batch=shards_==1 ? parts_ : compact;
  if(goal_bp) {
    assess<<<1,64,0,stream>>>(batch,0,1,hashes,goal_bp,0,0.,history,event);
    check(cudaPeekAtLastError());
  }
  return batch;
}

void Device::download(Batch* host, int finished) {
  if (!host) throw std::runtime_error("Missing batch output");
  auto batch=regional(finished);
  check(cudaMemcpy(host,batch,sizeof(Batch)*finished,cudaMemcpyDeviceToHost));
}
} // namespace lattice_precision
