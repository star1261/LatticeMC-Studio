#pragma once

// Experimental scalar safety adapter for the centered Studio CT boxes only.
// The caller must pass the canonical World *volume* ID, not the material ID.
// All distances are native Celeritas CGS (cm). This is independent of the
// directional navigator and must never be used for DistanceToIn(p,d).
#include "corecel/Macros.hh"

namespace studio_air_lab {
template<class Track, class Id>
inline CELER_FUNCTION double g4box_safety(Track& track, Id world, double limit) {
    // AirInsert has the same material as World, but contains voxel boundaries.
    if (track.volume_id()!=world) return track.find_safety(limit);
    auto p=track.pos();
    double m=0.;
    for (int i=0;i<3;++i) {
        double a=p[i]<0. ? -p[i] : p[i];
        m=m<a ? a : m;
    }
    double in=m-15., out=30.-m;
    double safety=in<out ? in : out;
    if (safety<=0.) return 0.;
    return safety<limit ? safety : limit;
}
} // namespace studio_air_lab
