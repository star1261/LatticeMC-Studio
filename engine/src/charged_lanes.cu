// Indexed execution of existing charged-particle along-step operations.
// Sequence and executor construction follow Celeritas 0.7.1 AlongStepKernels.cu.
// Copyright Celeritas contributors. SPDX-License-Identifier: Apache-2.0 OR MIT
#include "ChargedLanes.cuh"
#include "GroupReserve.cuh"
#include "celeritas/alongstep/detail/LinearTrackPropagator.hh"
#include "celeritas/alongstep/detail/MscApplier.hh"
#include "celeritas/alongstep/detail/MscStepLimitApplier.hh"
#include "celeritas/alongstep/detail/PropagationApplier.hh"
#include "celeritas/alongstep/detail/TimeUpdater.hh"
#include "celeritas/alongstep/detail/TrackUpdater.hh"
#include "celeritas/em/msc/UrbanMsc.hh"
#include "celeritas/track/TrackInitParams.hh"
#include <iostream>
#include <memory>
#include <type_traits>
#include <utility>

namespace lattice_lanes {
namespace {
using namespace celeritas;

// Every occupied lane reserves one slot in exactly one bucket. The atomic
// ordering does not affect particle, material, RNG, secondary or score access.
// The caller requires a multiple of 32 slots and 128 threads per block.
template<unsigned Bins,bool Fuse,class Executor>
__global__ void gather(CoreParamsPtr<MemSpace::native> params,
                       CoreStatePtr<MemSpace::native> state,ActionId id,
                       Index t,Executor execute) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=t.capacity)return;
    auto* s=t.counter;
    CoreTrackView track(*params,*state,ThreadId{i});
    bool take=IsAlongStepActionEqual{id}(track);
    unsigned active=__ballot_sync(0xffffffffu,take);
    if(!take)return;
    unsigned lane=threadIdx.x&31u;
    if(lane==unsigned(__ffs(active)-1))atomicAdd(&s->before,1ULL);
    unsigned key=0;
    if constexpr (Bins==4) {
        auto e=track.particle().energy().value();
        // These thresholds affect assignment of hardware lanes only.
        key=unsigned(e>=.25)+unsigned(e>=.75)+unsigned(e>=2.);
        // Experimental scheduling only: keep the same four work lists,
        // allocate the last one exclusively to positrons.
        if(t.path==6) key=track.particle().charge().value()>0 ? 3u : min(key,2u);
    }
    unsigned pos=0;
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__>=700
    unsigned peers=active;
    if constexpr (Bins==4)peers=__match_any_sync(active,key);
    auto leader=__ffs(peers)-1;
    if(lane==unsigned(leader))pos=atomicAdd(&s->size[key],unsigned(__popc(peers)));
    pos=__shfl_sync(peers,pos,leader);
    pos+=unsigned(__popc(peers&((1u<<lane)-1u)));
#else
    pos=atomicAdd(&s->size[key],1u);
#endif
    if(pos>=t.capacity || track.track_slot_id().unchecked_get()!=i) {
        atomicOr(&s->fault,1u);
        return;
    }
    t.slot[key*t.capacity+pos]=i;
    if constexpr (Fuse)execute(ThreadId{i});
}

// Classify after propagation: only the schedule reads this prediction.
// The built-in scattering and loss executors still make all physics decisions.
__global__ void classify_step(CoreParamsPtr<MemSpace::native> p,
                              CoreStatePtr<MemSpace::native> q,Index t) {
    auto* s=t.counter;
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    unsigned slot=t.capacity;
    #pragma unroll
    for (unsigned j=0;j<4;++j) {
        if (i<s->size[j]) {
            if (i<t.capacity) slot=t.slot[j*t.capacity+i];
            break;
        }
        i-=s->size[j];
    }
    unsigned mask=__ballot_sync(0xffffffffu,slot<t.capacity);
    if (slot>=t.capacity) return;
    CoreTrackView tr(*p,*q,ThreadId{slot});
    auto sim=tr.sim();
    unsigned key=0;
    if (sim.status()==TrackStatus::alive) {
        auto particle=tr.particle();
        bool boundary=sim.post_step_action()==tr.boundary_action()
                   || sim.post_step_action()==tr.propagation_limit_action();
        auto const& msc=tr.physics_step().msc_step();
        bool active=msc.geom_path>0. && !boundary;
        double path=active?msc.true_path:sim.step_length();
        double range=tr.physics().dedx_range();
        bool stop=!boundary && (path==range ||
                   particle.energy()<tr.physics().particle_scalars().lowest_energy);
        unsigned state=stop?0u:(boundary?1u:((active && msc.is_displaced)?2u:3u));
        unsigned band=particle.charge().value()>0?3u:
                      (unsigned(path>=range*.02)+unsigned(path>=range*.45));
        key=state*4+band;
    }
    unsigned dst=lattice_groups::reserve(s->post,mask,key);
    if (dst>=t.capacity) {atomicOr(&s->fault,16u);return;}
    t.slot[(4+key)*t.capacity+dst]=slot;
}

// Flatten only the indices. Keep the existing executor and check that this
// pass accounted for exactly the original number of along-step operations.
__global__ void pack_step(Index t) {
    auto* s=t.counter;
    __shared__ unsigned ends[16];
    unsigned j=threadIdx.x;
    if (j<16) {
        unsigned sum=s->post[j];
        #pragma unroll
        for (int d=1;d<16;d*=2) {
            unsigned v=__shfl_up_sync(0xffffu,sum,d,16);
            if (j>=unsigned(d)) sum+=v;
        }
        ends[j]=sum;
    }
    __syncthreads();
    unsigned i=blockIdx.x*blockDim.x+j;
    if (!i) {
        unsigned n=s->size[0]+s->size[1]+s->size[2]+s->size[3];
        if (n!=ends[15] || n>t.capacity) atomicOr(&s->fault,32u);
        s->regrouped+=ends[15];
        s->size[0]=ends[15]<=t.capacity?ends[15]:0;
        s->size[1]=s->size[2]=s->size[3]=0;
    }
    if (i>=ends[15] || ends[15]>t.capacity) return;
    unsigned key=0;
    #pragma unroll
    for (int k=8;k>=1;k/=2) if (i>=ends[key+k-1]) key+=k;
    unsigned offset=key?ends[key-1]:0;
    t.slot[i]=t.slot[(4+key)*t.capacity+i-offset];
}

template<unsigned Bins,class Executor>
void collect(CoreParams const& p,DeviceState& state,ActionId id,Index t,
             cudaStream_t s,Executor limit) {
    constexpr unsigned block=128;
    unsigned grid=(t.capacity+block-1)/block;
    if(t.path&1u) {
        gather<Bins,true><<<grid,block,0,s>>>(p.ptr<MemSpace::native>(),state.ptr(),id,t,limit);
        ok(cudaPeekAtLastError());
    } else {
        gather<Bins,false><<<grid,block,0,s>>>(p.ptr<MemSpace::native>(),state.ptr(),id,t,limit);
        ok(cudaPeekAtLastError());
        submit(t,s,limit);
    }
}
}

Index* create(unsigned path,unsigned capacity,bool grouped) {
    if(grouped && (path!=6 || (capacity!=98304 && capacity!=131072)))
        throw std::runtime_error("Invalid grouped charged capacity");
    if(path<1 || path>6 || capacity<2048 || capacity>131072 || capacity%32)
        throw std::runtime_error("Invalid charged slot schedule");
    auto t=std::make_unique<Index>(Index{path,capacity,nullptr,nullptr,grouped});
    if(path!=1) {
        ok(cudaMalloc(&t->counter,sizeof(Counters)));
        try {
            ok(cudaMemset(t->counter,0,sizeof(Counters)));
            ok(cudaMalloc(&t->slot,(grouped?20u:(path<4?1u:4u))*capacity*sizeof(unsigned)));
        } catch(...) {
            cudaFree(t->counter);
            throw;
        }
    }
    return t.release();
}

void finish(Index*& ptr,bool keep) {
    if(!ptr)return;
    std::unique_ptr<Index> t(ptr);
    ptr=nullptr;
    Counters h{};
    if(t->path!=1) {
        ok(cudaMemcpy(&h,t->counter,sizeof(h),cudaMemcpyDeviceToHost));
        if (keep) ok(cudaMemset(t->counter,0,sizeof(h)));
        else {
            ok(cudaFree(t->slot));
            ok(cudaFree(t->counter));
        }
        if(h.fault || !h.steps || !h.selected || !h.peak || h.peak>t->capacity ||
           h.packed>h.before || h.before>h.selected || 32*h.packed<h.selected ||
           h.selected>static_cast<unsigned long long>(h.steps)*h.peak)
            throw std::runtime_error("Invalid charged compaction diagnostics");
    }
    if(t->grouped) {
        if(h.regrouped!=h.selected) throw std::runtime_error("Charged regrouping did not cover every slot");
        std::cout<<"ct_regrouped="<<h.regrouped<<" bins=16 errors="<<h.fault<<"\n";
    }
    std::cout<<"charge_path="<<t->path<<" slots="<<t->capacity
             <<" bins="<<(t->path==1?0:(t->path<4?1:4))
             <<" fused="<<(t->path==3||t->path==5?1:0)
             <<" steps="<<h.steps<<" selected="<<h.selected<<" before="<<h.before
             <<" packed="<<h.packed<<" peak="<<h.peak<<"\n";
    if(keep)ptr=t.release();
}

void begin(celeritas::CoreParams const& p,DeviceState& state,MscData const& msc,
           celeritas::ActionId id,Index t) {
    using namespace celeritas;
    auto s=stream(state);
    if(!s || t.capacity!=state.size() || state.has_action_range() ||
       !state.ref().track_slots.empty() || p.init()->track_order()!=TrackOrder::init_charge)
        throw std::runtime_error("Charged compaction requires original, unsorted track slots");
    auto make=[&](auto op) {
        // The factory forwards its last argument. An lvalue creates a kernel
        // parameter carrying a reference to a host automatic object.
        auto exec=make_along_step_track_executor(p.ptr<MemSpace::native>(),state.ptr(),id,std::move(op));
        static_assert(!std::is_reference_v<typename decltype(exec)::Applier>,
                      "Device kernel must own its applier");
        return exec;
    };
    auto limit=make(detail::MscStepLimitApplier{UrbanMsc{msc}});
    if(t.path==1) {
        submit(t,s,limit);
    } else {
        ok(cudaMemsetAsync(t.counter,0,sizeof(t.counter->size),s));
        if(t.path<4)collect<1>(p,state,id,t,s,limit);
        else collect<4>(p,state,id,t,s,limit);
    }
    submit<true>(t,s,make(detail::PropagationApplier{detail::LinearTrackPropagator{}}));
    if(t.grouped) {
        ok(cudaMemsetAsync(t.counter->post,0,sizeof(t.counter->post),s));
        classify_step<<<t.capacity/128,128,0,s>>>(p.ptr<MemSpace::native>(),state.ptr(),t);
        pack_step<<<t.capacity/128,128,0,s>>>(t);
        ok(cudaPeekAtLastError());
    }
    submit(t,s,make(detail::MscApplier{UrbanMsc{msc}}));
    submit(t,s,make(detail::TimeUpdater{}));
}

void end(celeritas::CoreParams const& p,DeviceState& state,celeritas::ActionId id,Index t) {
    using namespace celeritas;
    submit(t,stream(state),make_along_step_track_executor(
        p.ptr<MemSpace::native>(),state.ptr(),id,detail::TrackUpdater{}));
}
} // namespace lattice_lanes
