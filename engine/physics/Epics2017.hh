#pragma once
// C++17 host-side construction only. The device executor and relaxation
// helper remain the ones supplied by Celeritas 0.7.1.
#include "corecel/sys/ActionRegistry.hh"
#include <cstddef>
#include <memory>

class G4LivermorePhotoElectricModel;
namespace celeritas {
class CoreParams;
class LivermorePEModel;
class MaterialParams;
class ParticleParams;
}

namespace studio::epics2017 {
struct Audit {
    std::size_t elements{}, shells{}, jumps{}, hydrogen_singletons{}, samples{};
    std::size_t shell_samples{};
    double max_relative_error{}, max_shell_relative_error{};
};

// Shared by the production adapter and the standalone CPU check.
std::shared_ptr<celeritas::LivermorePEModel const>
assemble(celeritas::LivermorePEModel const& previous,
         celeritas::ParticleParams const& particles,
         celeritas::MaterialParams const& materials,
         G4LivermorePhotoElectricModel& reference, Audit& audit);

// Called before creating the device action sequence or capturing a graph.
// Fail on incompatible data or model. Never silently return the old action.
celeritas::ActionRegistry::SPConstAction make_action(celeritas::CoreParams const& core);
}
