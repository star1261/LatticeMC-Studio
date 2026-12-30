#pragma once
#include "UrbanLoss.hh"
#include "celeritas/global/ActionInterface.hh"
#include "celeritas/Types.hh"
#include <memory>

namespace celeritas {
class UrbanMscParams;
class CoreParams;
}

namespace lattice_urban {
// One independent group of counters per medium, charge and track shard.
// The large material and normal-quantile tables stay behind device pointers.
inline constexpr unsigned counter_slots(unsigned n) {return n*2*shards;}
static_assert(shards && !(shards & (shards-1)));
using ActionPtr=std::shared_ptr<celeritas::CoreStepActionInterface const>;
ActionPtr make_action(celeritas::CoreParams const&,State&);
ActionPtr device_action(celeritas::ActionId,std::shared_ptr<celeritas::UrbanMscParams const>,
                       celeritas::ParticleId,celeritas::ParticleId,State&);
}
