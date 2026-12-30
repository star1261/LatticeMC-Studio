#pragma once
#include "GridShape.hh"

#ifdef __CUDACC__
#  define DOSE_GRID_BOTH __host__ __device__
#else
#  define DOSE_GRID_BOTH
#endif

namespace studio {
// A second, directly scored grid. Particle navigation always uses the CT.
// energy[count()] is the energy deposited outside the requested box.
struct DoseGrid {
    GridShape shape{};
    double lo[3]{}, hi[3]{}, center[3]{};
    double* energy{};
    // Zero keeps the historical paired-grid diagnostic. Otherwise this is
    // the only scored grid, with one [energy..., outside] row per 50 packets.
    unsigned blocks{};
    DOSE_GRID_BOTH std::size_t stride() const { return shape.count()+1; }
    DOSE_GRID_BOTH std::size_t entries() const { return stride()*(blocks ? blocks : 1u); }

    // Slab intersection on [0,1]. Local upper faces are exclusive for
    // point deposits. At a physical CT exit, follow the native chord rule.
    DOSE_GRID_BOTH double clip(double const* p, double const* q, bool neutral,
                               GridShape const& ct, double* a, double* b) const {
        double start = 0., stop = 1.;
        for (int i = 0; i < 3; ++i) {
            // The transport detector already clips to the physical CT domain.
            // Keep the native endpoint convention including roundoff at exits.
            if (lo[i] == -ct.half(i) && hi[i] == ct.half(i)) continue;
            const double from = neutral ? q[i] : p[i];
            const double delta = q[i] - from;
            if (delta == 0.) {
                const double h = ct.half(i);
                if (from < lo[i] && !(lo[i] == -h && from >= -h-1.e-8))
                    return 0.;
                if (from >= hi[i] && !(hi[i] == h && from <= h+1.e-8))
                    return 0.;
            } else {
                double first = (lo[i] - from) / delta;
                double last = (hi[i] - from) / delta;
                if (delta < 0.) {
                    const double temp = first;
                    first = last;
                    last = temp;
                }
                if (start < first) start = first;
                if (stop > last) stop = last;
                if (!(start < stop)) return 0.;
            }
        }
        for (int i = 0; i < 3; ++i) {
            const double from = neutral ? q[i] : p[i];
            const double delta = q[i] - from;
            a[i] = (start == 0. ? from : from + start*delta) - center[i];
            b[i] = (stop == 1. ? q[i] : from + stop*delta) - center[i];
        }
        return stop-start;
    }
};
} // namespace studio

#undef DOSE_GRID_BOTH
