#pragma once
// Scheduling test for the fixed Celeritas 0.7.1 along-step sequence.
// Only indices move. The Celeritas executor always receives its original ID.
#include "celeritas/global/CoreParams.hh"
#include "celeritas/global/CoreTrackView.hh"
#include "celeritas/global/CoreState.hh"
#include "celeritas/global/TrackExecutor.hh"
#include "celeritas/em/data/UrbanMscData.hh"
#include "corecel/sys/Device.hh"
#include "corecel/sys/Stream.hh"
#include <cuda_runtime.h>
#include <stdexcept>

namespace lattice_lanes {
struct Counters {
    unsigned size[4];
    unsigned steps;
    unsigned peak;
    unsigned fault;
    unsigned long long selected;
    unsigned long long before;
    unsigned long long packed;
    unsigned post[16];
    unsigned long long regrouped;
};
struct Index {
    unsigned path,capacity;
    Counters* counter;
    unsigned* slot;
    bool grouped{};
};
using DeviceState=celeritas::CoreState<celeritas::MemSpace::device>;
using MscData=celeritas::DeviceCRef<celeritas::UrbanMscData>;
Index* create(unsigned path,unsigned capacity,bool grouped);
void finish(Index*& index,bool keep=false);
void begin(celeritas::CoreParams const&,DeviceState&,MscData const&,celeritas::ActionId,Index);
void end(celeritas::CoreParams const&,DeviceState&,celeritas::ActionId,Index);
inline void ok(cudaError_t e) {
    if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));
}
inline cudaStream_t stream(DeviceState& state) {
    return celeritas::device().stream(state.stream_id()).get();
}

// In the original launch the Celeritas action guard is evaluated separately
// in each of six kernels. Preserve it on every visit, even after compaction.
// This header is shared between two translation units: the Celeritas actions
// retain their default contraction and Urban loss retains --fmad=false.
template<unsigned Bins,bool Record,class Executor>
__global__ void visit(Index t,Executor execute) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    if constexpr (Bins==0) {
        if(i<t.capacity)execute(celeritas::ThreadId{i});
    } else {
        auto* s=t.counter;
        if constexpr (Record) {
            if(!i) {
                unsigned n=0;
                #pragma unroll
                for(unsigned j=0;j<Bins;++j)n+=s->size[j];
                if(n>t.capacity)atomicOr(&s->fault,2u);
                ++s->steps;
                s->selected+=n;
                s->packed+=(n+31u)/32u;
                if(n>s->peak)s->peak=n;
            }
        }
        #pragma unroll
        for(unsigned j=0;j<Bins;++j) {
            unsigned count=s->size[j];
            if(i<count) {
                if(i>=t.capacity) { atomicOr(&s->fault,4u);return; }
                unsigned slot=t.slot[j*t.capacity+i];
                if(slot>=t.capacity) { atomicOr(&s->fault,8u);return; }
                execute(celeritas::ThreadId{slot});
                return;
            }
            i-=count;
        }
    }
}

template<bool Record=false,class Executor>
inline void submit(Index t,cudaStream_t s,Executor execute) {
    constexpr unsigned block=128;
    unsigned grid=(t.capacity+block-1)/block;
    if(t.path==1) visit<0,Record><<<grid,block,0,s>>>(t,execute);
    else if(t.path<4) visit<1,Record><<<grid,block,0,s>>>(t,execute);
    else visit<4,Record><<<grid,block,0,s>>>(t,execute);
    ok(cudaPeekAtLastError());
}
} // namespace lattice_lanes
