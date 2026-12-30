#pragma once

// Host-only checks. Call require_libraries() before importing a tagged CT
// geometry, and validate_geometry() before its first GPU track. Do not call
// either for the Geant4 CPU reference or an untagged legacy geometry.
//
// Two tagged layouts share this Guard:
//   * historical 50^3 / 100^3 cubic grids (root flags 0x5a15, no GENERIC bit)
//   * native-grid writer output (root flags 0x5b15, GENERIC=0x100)
// An optional CT-v3 build adds 0x400 only to a calibrated native layout.
// A v2 binary cannot consume a v3-only layout or link v3 libraries.
#include "orange/OrangeParams.hh"
#include "orange/OrangeTrackView.hh"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <dlfcn.h>
#include <stdexcept>
#include <string>

namespace studio_ct_nav {
#ifdef STUDIO_CT_DENSITY_NAV
inline constexpr unsigned nav_abi = 0x5a100003u;
#else
inline constexpr unsigned nav_abi = 0x5a100002u;
#endif
inline constexpr unsigned old_abi = 0x5a100001u;

inline void require_libraries() {
    // No direct linkage to extension symbols.
    using Version = unsigned (*)();
    for (auto name : {"studio_ct_nav_orange_abi", "studio_ct_nav_celeritas_abi"}) {
        ::dlerror();
        auto symbol=::dlsym(RTLD_DEFAULT,name);
        auto error=::dlerror();
        if (error || !symbol || reinterpret_cast<Version>(symbol)()!=nav_abi)
            throw std::runtime_error(std::string("CT navigation library missing or incompatible: ")+name);
    }
}

inline bool is_generic(celeritas::OrangeParams const& geo) {
    using namespace celeritas;
    auto const& p=geo.host_ref();
    if (p.simple_units.empty() || p.volume_records.empty()) return false;
    auto const& root=p.simple_units[SimpleUnitId{0}];
    if (root.volumes.empty() || root.volumes[LocalVolumeId{0}].get()>=p.volume_records.size())
        return false;
    return (p.volume_records[root.volumes[LocalVolumeId{0}]].flags
            & detail::StudioCtNav::generic_marker)!=0;
}

inline void validate_geometry(celeritas::OrangeParams const& geo) {
    using namespace celeritas;
    auto const& p=geo.host_ref();
    auto check=[](bool ok) {
        if (!ok) throw std::runtime_error("Tagged CT geometry does not match the Studio navigator");
    };
    check(detail::StudioCtNav::active(p));
    auto const& root=p.simple_units[SimpleUnitId{0}];
    auto const& grid=p.rect_arrays[RectArrayId{0}];
    bool generic=is_generic(geo);
    auto const leaves=p.simple_units.size()-1;
    auto const records=3+2*leaves;
    check(leaves>=5 && leaves<=256 && p.volume_records.size()==records);
#ifdef STUDIO_CT_DENSITY_NAV
    if (leaves!=5)
        check(generic && (detail::StudioCtNav::root_flags(p)&detail::StudioCtNav::density_marker));
#else
    check(leaves==5);
#endif
    check(!root.background && root.surfaces.size()==12 && p.univ_types.size()==leaves+2
          && p.univ_types[UnivId{1}]==UnivType::rect_array);
    auto surface_coord=[&](unsigned sid) {
        LocalSurfaceId id{sid};
        return p.reals[p.real_ids[root.surfaces.data_offsets[id]]];
    };
    auto surface_type=[&](unsigned sid) {
        LocalSurfaceId id{sid};
        return p.surface_types[root.surfaces.types[id]];
    };
    auto child=p.volume_records[root.volumes[LocalVolumeId{1}]].daughter_id;
    check(static_cast<bool>(child) && p.daughters[child].univ_id==UnivId{1});

    static constexpr SurfaceType expected[]={
        SurfaceType::px,SurfaceType::py,SurfaceType::pz};
    std::uint64_t total=1;
    for (int a=0;a<3;++a) total*=static_cast<std::uint64_t>(grid.dims[a]);

    if (!generic) {
        // Exact historical checks; any change here would invalidate ct-nav-v1.
        auto n=grid.dims[0];
        check((n==50 || n==100) && grid.dims[1]==n && grid.dims[2]==n);
        check(p.volume_instance_ids.size()==total+13 && p.volume_ids.size()==total+13);
        for (unsigned i=0;i<12;++i)
            check(surface_type(i)==expected[(i%6)/2]
                  && surface_coord(i)==(i%2?1.:-1.)*(i<6?30.:15.));
        for (unsigned k=0;k<p.transforms.size();++k)
            check(p.transforms[TransformId{k}].type==TransformType::no_transformation);
        for (int axis=0;axis<3;++axis) {
            auto edges=p.reals[grid.grid[axis]];
            check(edges.size()==n+1);
            for (unsigned k=1;k<n;++k)
                check(std::abs(edges[k]-(2.*k-n)*15./n)<1.e-12);
        }
    } else {
        int dims[3];
        std::uint64_t count=1;
        for (int a=0;a<3;++a) {
            dims[a]=static_cast<int>(grid.dims[a]);
            check(dims[a]>=3 && dims[a]<=1000000);
            count*=static_cast<std::uint64_t>(dims[a]);
        }
        check(count<=2000000000ull && count==total);
        check(grid.daughters.size()==total
              && p.volume_instance_ids.size()==total+records
              && p.volume_ids.size()==total+records);
        double half[3], world[3];
        for (int a=0;a<3;++a) {
            half[a]=std::fabs(surface_coord(6+2*a));
            world[a]=std::fabs(surface_coord(2*a));
#ifndef STUDIO_CT_DENSITY_NAV
            if ((half[a]*dims[a])/dims[a]!=half[a])
                throw std::runtime_error("CT exterior plane rounding requires CT-v3 navigation");
#endif
            check(half[a]>0. && world[a]>half[a]
                  && std::abs(world[a]-(half[a]+15.))<1.e-9*std::max(1.,world[a]));
        }
        for (unsigned i=0;i<12;++i) {
            int axis=static_cast<int>((i%6)/2);
            double expected_value=(i<6?world[axis]:half[axis])*(i%2?1.:-1.);
            check(surface_type(i)==expected[(i%6)/2]
                  && std::abs(surface_coord(i)-expected_value)
                     <1.e-9*std::max(1.,std::abs(expected_value)));
        }
        for (unsigned k=0;k<p.transforms.size();++k)
            check(p.transforms[TransformId{k}].type==TransformType::no_transformation);
        for (int axis=0;axis<3;++axis) {
            auto edges=p.reals[grid.grid[axis]];
            check(edges.size()==static_cast<std::size_t>(dims[axis]+1));
            for (int k=1;k<dims[axis];++k) {
                double expected_value=(2.*k-dims[axis])*half[axis]/dims[axis];
                check(std::abs(edges[k]-expected_value)
                      <1.e-11*std::max(1.,std::abs(expected_value)));
            }
        }
    }

    for (unsigned leaf=1;leaf<=leaves;++leaf) {
        auto const& unit=p.simple_units[SimpleUnitId{leaf}];
        check(unit.volumes.size()==2 && unit.surfaces.size()==0
              && !p.volume_records[unit.volumes[LocalVolumeId{1}]].daughter_id);
    }
    auto water=ImplVolumeId{static_cast<ImplVolumeId::size_type>(total+6)};
    VolumeInstanceId parent=p.volume_instance_ids[ImplVolumeId{1}];
    check(parent && p.volume_instance_ids[water]==parent);
}

} // namespace studio_ct_nav
