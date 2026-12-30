// Opt-in host entry point. Includes only the installed public Celeritas API
// and the packaged, explicitly named CT setup functions. No runtime overrides.
#pragma once

#include <cstdlib>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string_view>

#include "accel/SetupOptions.hh"
#include "accel/SharedParams.hh"
#include "../CtGeometry.hh"
#include "../StudioMedia.hh"
#include "StudioCtParams.hh"
#include "Guard.hh"

#if !defined(STUDIO_CT_NAV) || !defined(STUDIO_FAST_CT_INPUT)
#    error "The CT input factory requires the verified CT navigation build"
#endif
#if defined(STUDIO_CT_EXTENDED_MEDIA) != defined(STUDIO_CT_DENSITY_NAV)
#    error "Inconsistent CT navigation overlay and material count"
#endif

namespace studio_ct_input
{
class Dispatch
{
    std::unique_ptr<celeritas::SharedParams> original_;
    std::unique_ptr<celeritas::StudioCtParams> ct_;

  public:
    explicit Dispatch(celeritas::SetupOptions const& options)
    {
        auto const* geometry = std::getenv("LAB_CT_GEOMETRY");
        if (!studio::is_ct() || !geometry
            || options.geometry_file != "phantom.json"
            || std::string_view(geometry) != "ct-geometry.json")
        {
            original_ = std::make_unique<celeritas::SharedParams>(options);
            return;
        }
        // These are the exact relative filenames produced by Backend.prepare.
        // A failed guard or partially constructed core must never be retried
        // in this process. Only unsupported JSON layouts use the stock parser.
        studio_ct_nav::require_libraries();
        for (auto file : {"phantom.json", "ct-geometry.json", "ct-material.u8"})
        {
            if (!std::filesystem::is_regular_file(std::filesystem::symlink_status(file)))
                throw std::runtime_error("Missing, linked, or invalid CT input");
        }
        ct_ = std::make_unique<celeritas::StudioCtParams>(options);
    }

    auto const& Params() { return ct_ ? ct_->Params() : original_->Params(); }
    auto const& actions() { return ct_ ? ct_->actions() : original_->actions(); }
    void Finalize() { if (ct_) ct_->Finalize(); else original_->Finalize(); }
};
} // namespace studio_ct_input
