#pragma once
#include "PostQueue.hh"
#include "QueuePolicy.hh"
#include "celeritas/global/CoreTrackView.hh"
#include "celeritas/phys/InteractionApplier.hh"
#include <stdexcept>

namespace lattice_queue {
namespace kern {
using namespace celeritas;
// The work queue changes only which hardware lane visits a slot. The thread
// ID passed to the Celeritas executor must remain the *original* one. Sorted
// thread-to-slot indirection is rejected by Queue::prepare.
template<class T>
__global__ void process(CoreParamsPtr<MemSpace::native> params,
                        CoreStatePtr<MemSpace::native> state, View q, T apply) {
    const unsigned g=q.group;
    auto* s=q.stats;
    unsigned size=s->size[g];
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i==0) {
        if(size>q.capacity) atomicOr(&s->errors,1u);
        if(size) {
            s->nonempty[g]++;
            if(size>s->peak[g]) s->peak[g]=size;
        }
        // Historical dispatch.csv counter: minimum packed warps, independent
        // of launch layout. Actual blocks and threads are recorded separately.
        s->output_warps[g]+=(size+31)/32;
    }
    if(size>q.capacity) return;
    for(;i<size;i+=blockDim.x*gridDim.x) {
        auto slot=q.slots[g*q.capacity+i];
        if(slot>=q.capacity) {
            atomicOr(&s->errors,2u);
            continue;
        }
        CoreTrackView track(*params,*state,ThreadId{slot});
        if(track.track_slot_id().unchecked_get()!=slot ||
           track.sim().post_step_action()!=q.action) {
            atomicOr(&s->errors,4u);
            continue;
        }
        // Count actual entries independently from the gather operation.
        unsigned live=__activemask();
        if((threadIdx.x&31u)==unsigned(__ffs(live)-1))
            atomicAdd(&s->processed[g],static_cast<unsigned long long>(__popc(live)));
        apply(track);
    }
}

template<class Model>
inline void submit(CoreParams const& params,DeviceState& state,View q,Model model,
                   cudaStream_t stream) {
    auto apply=InteractionApplier{Model{model}};
    unsigned blocks=launch_blocks(policy(),q.group,q.capacity);
    auto threads=launch_threads(policy(),q.group);
    process<<<blocks,threads,0,stream>>>(params.ptr<MemSpace::native>(),state.ptr(),q,apply);
    auto status=cudaPeekAtLastError();
    if(status!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}
} // namespace kern
} // namespace lattice_queue
