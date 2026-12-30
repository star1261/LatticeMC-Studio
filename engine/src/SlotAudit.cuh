#pragma once
// Testing only. Observe each active slot after scoring and before secondary
// compaction. No draws from the random stream and no writes to track data.
#include "celeritas/global/CoreTrackView.hh"
#include "celeritas/phys/Secondary.hh"
#include <cuda_runtime.h>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace lattice_slot_audit {
using namespace celeritas;
using Word=unsigned long long;
struct History {
    Word visits,secondaries,rng,path;
};
static_assert(sizeof(History)==32);
static_assert(CELERITAS_CORE_RNG==CELERITAS_CORE_RNG_XORWOW);

__device__ inline Word mix(Word x,Word v) {
    // Order-sensitive rolling fingerprints, not cryptographic proofs.
    x^=v+0x9e3779b97f4a7c15ULL+(x<<6)+(x>>2);
    return (x^(x>>29))*0x94d049bb133111ebULL;
}
__device__ inline Word scalar(Word x,double v) {
    return mix(x,static_cast<Word>(__double_as_longlong(v)));
}
__global__ void observe(CoreParamsPtr<MemSpace::native> params,
                        CoreStatePtr<MemSpace::native> state,History* out,unsigned n) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n) return;
    TrackSlotId slot{i};
    CoreTrackView t(*params,*state,slot);
    auto sim=t.sim();
    if(sim.status()==TrackStatus::inactive) return;
    auto& h=out[i];
    auto const& random=state->rng.state[slot];
    Word r=mix(h.rng,random.weylstate);
    for(unsigned j=0;j<5;++j) r=mix(r,random.xorstate[j]);
    h.rng=r;
    auto phys=t.physics_step();
    auto particle=t.particle();
    auto geo=t.geometry();
    Word a=mix(h.path,static_cast<Word>(sim.status()));
    a=mix(a,sim.event_id().unchecked_get());
    a=mix(a,sim.num_steps());
    a=mix(a,sim.post_step_action().unchecked_get());
    a=mix(a,particle.particle_id().unchecked_get());
    a=scalar(a,sim.step_length());
    a=scalar(a,particle.energy().value());
    a=scalar(a,phys.energy_deposition().value());
    for(unsigned j=0;j<3;++j) {
        a=scalar(a,geo.pos()[j]);
        a=scalar(a,geo.dir()[j]);
    }
    a=mix(a,phys.secondaries().size());
    for(auto const& sec:phys.secondaries()) {
        a=mix(a,sec.particle_id.unchecked_get());
        if(sec) {
            ++h.secondaries;
            a=scalar(a,sec.energy.value());
            for(unsigned j=0;j<3;++j) a=scalar(a,sec.direction[j]);
        }
    }
    h.path=a;
    ++h.visits;
}

class Audit {
    History* device_{};
    History* host_{};
    unsigned count_{};
    static void check(cudaError_t status) {
        if(status!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
    }
  public:
    Audit()=default;
    Audit(Audit const&)=delete;
    Audit& operator=(Audit const&)=delete;
    ~Audit() noexcept {
        if(device_) cudaFree(device_);
        if(host_) cudaFreeHost(host_);
    }
    void prepare(unsigned n,cudaStream_t stream) {
        if(!n || n>131072 || count_) throw std::runtime_error("Invalid audit slot count");
        count_=n;
        check(cudaMalloc(&device_,n*sizeof(History)));
        check(cudaMallocHost(&host_,n*sizeof(History)));
        check(cudaMemsetAsync(device_,0,n*sizeof(History),stream));
    }
    void capture(CoreParamsPtr<MemSpace::native> params,
                 CoreStatePtr<MemSpace::native> state,cudaStream_t stream) const {
        if(!count_)return;
        observe<<<(count_+127)/128,128,0,stream>>>(params,state,device_,count_);
        check(cudaPeekAtLastError());
    }
    void transfer(cudaStream_t stream) const {
        if(count_)check(cudaMemcpyAsync(host_,device_,count_*sizeof(History),
                                        cudaMemcpyDeviceToHost,stream));
    }
    void save(Word expected) const {
        if(!count_)return;
        Word steps=0,added=0;
        for(unsigned i=0;i<count_;++i) {
            steps+=host_[i].visits;
            added+=host_[i].secondaries;
        }
        if(steps!=expected || !steps) throw std::runtime_error("Missing audited track steps");
        std::ofstream f("slot-audit.u64",std::ios::binary);
        f.write(reinterpret_cast<char const*>(host_),count_*sizeof(History));
        f.close();
        if(!f) throw std::runtime_error("Failed writing slot audit");
        std::cout<<"slot_audit="<<count_<<" steps="<<steps<<" secondaries="<<added
                 <<" bytes="<<count_*sizeof(History)<<'\n';
    }
};
} // namespace lattice_slot_audit
