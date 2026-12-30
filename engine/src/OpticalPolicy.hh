#pragma once
#include "GridShape.hh"
#include <cstddef>
#include <cstdint>
#include <stdexcept>

namespace lattice_gamma {
// Performance policy only. No sampling of material labels, no HU threshold,
// and no influence on the geometry, cross sections, RNG, or dose grid.
// Equal or greater than one transition per 16 internal faces is the
// conservative activation threshold from the synthetic screening suite.
struct OpticalPolicy {
    std::uint64_t adjacent{}, mixed{};
    bool integral() const { return adjacent && 16*mixed>=adjacent; }
    // The validated native CT suite covers pitches up to 3 mm on each
    // axis. A coarse high-energy-per-voxel stress test exceeded the
    // absolute block limit. Keep BOTH algorithms on their original paths
    // outside the tested envelope, without resampling or cropping the CT.
    static bool supports_pitch(studio::GridShape const& g) {
        for (int i=0;i<3;++i)
            if (!(g.spacing(i)>0 && g.spacing(i)<=3.0)) return false;
        return true;
    }

    static OpticalPolicy classify(studio::GridShape const& g,
                                  unsigned char const* labels,std::size_t n) {
        // No classification for independent, partial or legacy score grids.
        if (g.nx==0 && g.ny==0 && g.nz==0) return {};
        if (!labels || g.nx<1 || g.ny<1 || g.nz<1 || n>2000000000ULL || g.count()!=n)
            throw std::runtime_error("Invalid optical CT layout");
        OpticalPolicy result;
        // Contiguous scan over real interior faces. Never count the wrap
        // from the end of a row or slab to the start of the next one.
        for (unsigned axis=0;axis<3;++axis) {
            std::size_t const offset=axis==0 ? std::size_t(g.ny)*g.nz : axis==1 ? g.nz : 1u;
            std::size_t const span=offset*g.dim(axis);
            if (span==offset) continue;
            result.adjacent+=n-n/g.dim(axis);
            for (std::size_t start=0;start<n;start+=span) {
                std::size_t end=start+span-offset;
                for (std::size_t i=start;i<end;++i)
                    result.mixed+=labels[i]!=labels[i+offset];
            }
        }
        return result;
    }
};
} // namespace lattice_gamma
