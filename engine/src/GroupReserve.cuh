#pragma once
#include <cuda_runtime.h>

// All participating lanes have selected exactly one class. Atomic order only
// assigns positions; it cannot change the track's physical slot or RNG.
namespace lattice_groups {
__device__ __forceinline__ unsigned reserve(unsigned* count,unsigned active,unsigned key) {
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 700
    const unsigned lane=threadIdx.x&31u;
    const unsigned peers=__match_any_sync(active,key);
    const unsigned leader=unsigned(__ffs(peers)-1);
    unsigned start=0;
    if(lane==leader) start=atomicAdd(count+key,unsigned(__popc(peers)));
    return __shfl_sync(peers,start,leader)+__popc(peers&((1u<<lane)-1u));
#else
    return atomicAdd(count+key,1u);
#endif
}
} // namespace lattice_groups
