//------------------------------- -*- C++ -*- -------------------------------//
// Copyright Celeritas contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file celeritas/setup/Model.cc
//---------------------------------------------------------------------------//
#include "celeritas/setup/Model.hh"

#include "corecel/cont/VariantUtils.hh"
#include "corecel/io/Logger.hh"
#include "corecel/io/StringUtils.hh"
#include "corecel/sys/Environment.hh"
#include "geocel/DetectorParams.hh"
#include "geocel/GeantGeoParams.hh"  // IWYU pragma: keep
#include "geocel/SurfaceParams.hh"
#include "geocel/VolumeParams.hh"
#include "geocel/inp/Model.hh"
#include "celeritas/geo/CoreGeoParams.hh"  // IWYU pragma: keep


// Modified build-local factory, adapted from orange/OrangeParams.cc.
#include <iostream>
#include "StudioCtInput.hh"
#include "corecel/io/Join.hh"
#include "corecel/sys/ScopedProfiling.hh"
namespace celeritas
{
namespace {
void map_volume_instances(OrangeInput& input, VolumeParams const& volumes)
{
    std::vector<Label> unmatched;
    for (auto& u : input.universes)
    {
        auto* unit = std::get_if<UnitInput>(&u);
        if (!unit)
        {
            continue;
        }
        for (auto& v : unit->volumes)
        {
            auto const* label = std::get_if<Label>(&v.label);
            if (!label)
            {
                continue;
            }
            VolumeId vol_id
                = label->ext.empty()
                      ? volumes.volume_labels().find_unique(label->name)
                      : volumes.volume_labels().find_exact(*label);
            if (!vol_id)
            {
                if (!(starts_with(label->name, "[")
                      && ends_with(label->name, "]")))
                {
                    unmatched.push_back(*label);
                }
                continue;
            }

            VolumeInstanceId vi_id;
            if (vol_id == volumes.world())
            {
                vi_id = volumes.world_instance();
            }
            else
            {
                auto parents = volumes.get(vol_id).parents();
                CELER_VALIDATE(parents.size() == 1,
                               << "cannot map ORANGE volume '" << *label
                               << "' to a canonical volume instance: it has "
                               << parents.size() << " placements");
                vi_id = parents.front();
            }
            v.label = vi_id;
        }
    }

    if (!unmatched.empty())
    {
        CELER_LOG(warning) << "ORANGE volumes do not correspond to any "
                              "canonical volume: "
                           << join(unmatched.begin(), unmatched.end(), ", ");
    }
}

//---------------------------------------------------------------------------//
std::shared_ptr<OrangeParams> studio_orange_input(
    std::string const& filename, OrangeParams::SPConstVolumes volumes)
{
    CELER_LOG(info) << "Loading ORANGE geometry from JSON at " << filename;
    ScopedProfiling profile_this{"orange-load-json"};

    OrangeInput result;

    std::ifstream infile(filename);
    CELER_VALIDATE(
        infile, << "failed to open geometry at '" << filename << '\'');
    // Use the `from_json` defined in OrangeInputIO.json to read the JSON input
    auto const parsed = ::studio_ct_input::read(infile, result);
    std::cout << "ct_input_reader=" << (parsed ? "native-v1" : "original")
              << " ct_input_cells=" << parsed << '\n';

    if (!volumes || volumes->empty())
    {
        return std::make_shared<OrangeParams>(std::move(result));
    }

    map_volume_instances(result, *volumes);
    return std::make_shared<OrangeParams>(std::move(result),
                                          std::move(volumes));
}

} // namespace
} // namespace celeritas

namespace celeritas
{
namespace setup
{
namespace
{
//---------------------------------------------------------------------------//
struct GeoBuilder
{
    using result_type = std::shared_ptr<CoreGeoParams>;

    //! Canonical volumes used by the rest of the problem setup
    std::shared_ptr<VolumeParams const> volumes;

    //! Build from GDML (or JSON) filename
    result_type operator()(std::string const& filename)
    {
        if (filename.empty())
        {
            CELER_LOG(debug) << "Skipping geometry setup";
            return nullptr;
        }
        if (CELERITAS_CORE_GEO == CELERITAS_CORE_GEO_ORANGE
            && ends_with(filename, ".json"))
        {
#if CELERITAS_CORE_GEO == CELERITAS_CORE_GEO_ORANGE
            // Match the JSON volume names to the canonical volumes (e.g.,
            // from Geant4) so that volume-based data such as materials is
            // consistent
            return studio_orange_input(filename, volumes);
#else
            CELER_ASSERT_UNREACHABLE();
#endif
        }

        return CoreGeoParams::from_gdml(filename);
    }

    //! Build from Geant4
    result_type operator()(G4VPhysicalVolume const* world)
    {
        if constexpr (CELERITAS_CORE_GEO == CELERITAS_CORE_GEO_ORANGE)
        {
            // NOTE: this is used to allow a custom "ideal" TestEM3 definition
            // in our regression suite
            static char const fi_hack_envname[] = "ORANGE_FORCE_INPUT";
            auto const& filename = celeritas::getenv(fi_hack_envname);
            if (!filename.empty())
            {
                CELER_LOG(warning)
                    << "Using a temporary, unsupported, and dangerous hack to "
                       "override the ORANGE geometry file: "
                    << fi_hack_envname << "='" << filename << "'";
                return (*this)(filename);
            }
        }

        /*!
         * \todo Fix the input loading: for now, we assume the given world
         * already has been loaded into a Celeritas GeantGeoParams data
         * structure. Going forward, the 'world' input should only be used in
         * FrameworkInput.cc to build the Geant4 geometry for the first
         * time.
         */
        CELER_VALIDATE(world,
                       << "null world pointer in problem.model.geometry");
        auto ggp = celeritas::global_geant_geo().lock();
        CELER_VALIDATE(
            ggp && ggp->world() == world,
            << "inconsistent Geant4 world pointer given to model setup");
        return CoreGeoParams::from_geant(ggp);
    }
};

auto build_geometry(inp::Model const& m,
                    std::shared_ptr<VolumeParams const> volumes)
{
    return std::visit(GeoBuilder{std::move(volumes)}, m.geometry);
}

std::shared_ptr<VolumeParams> build_volumes(inp::Model const& m)
{
    return std::visit(
        Overload{[](inp::Volumes const& v) {
                     return std::make_shared<VolumeParams>(v);
                 },
                 [](std::shared_ptr<VolumeParams const> const& v) {
                     if (v)
                     {
                         return std::const_pointer_cast<VolumeParams>(v);
                     }
                     return std::make_shared<VolumeParams>();
                 }},
        m.volumes);
}

bool has_volume_data(inp::Model const& m)
{
    return std::visit(
        Overload{[](inp::Volumes const& v) { return static_cast<bool>(v); },
                 [](std::shared_ptr<VolumeParams const> const& v) {
                     return static_cast<bool>(v);
                 }},
        m.volumes);
}
}  // namespace

//---------------------------------------------------------------------------//
/*!
 * Load a core geometry model.
 *
 * This is for unit tests and as an implementation detail of \c problem.
 */
ModelLoaded studio_model(inp::Model const& m)
{
    ModelLoaded result;

    // Construct volume params if it was added to the input
    if (!has_volume_data(m))
    {
        CELER_LOG(debug) << "Volume structure data is unavailable";
    }
    result.volume = build_volumes(m);

    // Load geometry: use existing world volume or reload from geometry file
    result.geometry = build_geometry(m, result.volume);

    // Construct surfaces
    if (!m.surfaces)
    {
        CELER_LOG(debug) << "No surfaces are defined";
    }
    result.surface
        = std::make_shared<SurfaceParams>(m.surfaces, *result.volume);

    if (has_volume_data(m))
    {
        result.detector
            = std::make_shared<DetectorParams>(m.detectors, *result.volume);
    }
    else
    {
        result.detector = std::make_shared<DetectorParams>();
    }

    return result;
}

//---------------------------------------------------------------------------//
}  // namespace setup
}  // namespace celeritas
