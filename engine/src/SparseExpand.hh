#pragma once
#include <algorithm>
#include <cstddef>
#include <cstring>
#include <cstdint>
#include <vector>
#include <stdexcept>

namespace studio {
// Expand the dense logical field in original x,y,z order. The last entry
// of each row (energy outside the scoring domain) has its own bit.
inline void restore_zeros(std::vector<double>& data,std::size_t used) {
    if(!used) return;
    auto n=data.size();
    auto words=(n+63)/64;
    if(used>n/2 || used+words>n)
        throw std::runtime_error("Invalid CT sparse length");
    std::vector<std::uint64_t> flags(words);
    double* const base=data.data();
    double* read=base+n-used;
    std::memcpy(flags.data(),read-words,words*sizeof(std::uint64_t));
    if((n&63) && (flags.back()>>(n&63)))
        throw std::runtime_error("Invalid CT sparse padding");
    auto* out=base;
    auto* end=base+n;
    for(auto bits:flags) {
        auto count=std::min<std::size_t>(64,end-out);
        auto take=static_cast<std::size_t>(__builtin_popcountll(bits));
        if(take>std::size_t(end-read) || out+count>read+take)
            throw std::runtime_error("Invalid CT sparse offset");
        if(take==count) {
            std::memmove(out,read,take*sizeof(double));
            read+=take;
        } else {
            // At most 63 live words here. If a zero run overlaps the input
            // of this chunk, preserve that input before clearing the output.
            double live[64];
            if(take) std::memcpy(live,read,take*sizeof(double));
            std::memset(out,0,count*sizeof(double));
            unsigned j=0;
            for(;bits;bits&=bits-1) out[__builtin_ctzll(bits)]=live[j++];
            read+=take;
        }
        out+=count;
    }
    if(out!=end || read!=end)
        throw std::runtime_error("Incomplete CT sparse return");
}
} // namespace studio
