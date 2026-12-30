#pragma once
#include "GeneralGamma.hh"
#include "GroupedSchedule.hh"
#include "corecel/sys/ActionRegistry.hh"
#include "celeritas/Types.hh"
#include <memory>

namespace celeritas { class ActionSequence; }
namespace lattice_gamma {
// Build a separate, version-specific execution sequence. The action IDs and
// every mutable begin/end callback must remain those of the original core.
using Sequence=std::shared_ptr<celeritas::ActionSequence>;
Sequence dispatch(State const&,celeritas::CoreParams const&,Sequence const&,
                  celeritas::ActionRegistry::SPConstAction const& charged={});
celeritas::ActionRegistry::SPConstAction deferred_action(celeritas::ActionId,celeritas::ParticleId,GroupView);
}
