// LatticeGPU optimization for Celeritas 0.7.1.
// Adapted from phys/detail/PreStepExecutor.hh, Copyright Celeritas contributors.
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
// The only new branch is a photon with a supported, positive kinetic energy.
// Its actual flight limit will be set by g4-gamma-flight, the first user_pre
// action. Keep the library's normal floating-point contraction for all other
// particles and for sampling the optical depth.
#include "PhotonDispatch.hh"
#include "GroupReserve.cuh"
#include "corecel/sys/Device.hh"
#include "corecel/sys/Stream.hh"
#include "celeritas/global/ActionLauncher.device.hh"
#include "celeritas/global/CoreParams.hh"
#include "celeritas/global/CoreState.hh"
#include "celeritas/global/TrackExecutor.hh"
#include "celeritas/phys/detail/PreStepExecutor.hh"
#include <cuda_runtime.h>
#include <stdexcept>

namespace lattice_gamma {
namespace {
using namespace celeritas;
struct Deferred {
  ParticleId gamma;
  CELER_FUNCTION void operator()(CoreTrackView const& track) const {
#if CELER_DEVICE_COMPILE
    auto sim=track.sim();
    auto st=sim.status();
    // The default executor handles inactive slots (including slot zero),
    // errors, tracks outside the table domain and every charged step.
    if ((st!=TrackStatus::initializing && st!=TrackStatus::alive) ||
        track.particle().particle_id()!=gamma ||
        !Tables::inside(track.particle().energy().value())) {
      celeritas::detail::PreStepExecutor{}(track);
      return;
    }
    auto step=track.physics_step();
    if (track.thread_id()==ThreadId{0}) step.make_secondary_allocator().clear();
    step.reset_energy_deposition();
    step.secondaries({});
    step.element({});
    sim.status(TrackStatus::alive);
    auto phys=track.physics();
    if (!phys.has_interaction_mfp()) {
      auto rng=track.rng();
      ExponentialDistribution<real_type> sample;
      phys.interaction_mfp(sample(rng));
    }
    sim.reset_step_limit();
    sim.along_step_action(track.core_scalars().along_step_neutral_action);
#endif
  }
};
// The inactive slots and neutral branch still run Deferred, including its
// slot-zero duties. A charged slot zero performs those duties in prepare_charged.
__global__ void preclassify(CoreParamsPtr<MemSpace::native> p,CoreStatePtr<MemSpace::native> q,
                            ParticleId gamma, GroupView g) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
  CoreTrackView tr(*p,*q,ThreadId{i});
  auto st=tr.sim().status();
  bool charged=(st==TrackStatus::initializing || st==TrackStatus::alive)
               && tr.particle().particle_id()!=gamma;
  unsigned active=__ballot_sync(0xffffffffu,charged);
  if (!charged) {
    Deferred{gamma}(tr);
    return;
  }
  auto& c=g.page->counts;
  unsigned key=unsigned(tr.particle().charge().value()>0);
  unsigned j=lattice_groups::reserve(c.used,active,key);
  if (j>=g.capacity || tr.track_slot_id().unchecked_get()!=i) {
    atomicOr(&c.fault,8u);
    return;
  }
  g.slots[key*g.capacity+j]=i;
}
__global__ void prepare_charged(CoreParamsPtr<MemSpace::native> p,CoreStatePtr<MemSpace::native> q,
                                GroupView g) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
  auto& c=g.page->counts;
  unsigned n=c.used[0], total=n+c.used[1];
  if (!i) {
    ++c.steps;
    c.charged+=total;
    if (total>g.capacity) atomicOr(&c.fault,16u);
  }
  if (i>=total || total>g.capacity) return;
  unsigned slot=g.slots[i<n?i:g.capacity+i-n];
  if (slot>=g.capacity) {atomicOr(&c.fault,32u);return;}
  CoreTrackView tr(*p,*q,ThreadId{slot});
  celeritas::detail::PreStepExecutor{}(tr);
}
class DeferredAction final : public CoreStepActionInterface {
  ActionId id_;
  ParticleId gamma_;
  GroupView group_;
 public:
  DeferredAction(ActionId id,ParticleId gamma,GroupView group) : id_(id),gamma_(gamma),group_(group) {}
  ActionId action_id() const final { return id_; }
  std::string_view label() const final { return "lattice-pre-step"; }
  std::string_view description() const final { return "defer in-range photon limits to the Geant4 table action"; }
  StepActionOrder order() const final { return StepActionOrder::pre; }
  void step(CoreParams const&,CoreStateHost&) const final {
    throw std::runtime_error("Deferred photon limits require a device");
  }
  void step(CoreParams const& p,CoreStateDevice& s) const final {
    if (group_.page) {
      if (s.warming_up()) return;
      if (s.stream_id().get()!=0 || s.size()!=group_.capacity ||
          s.has_action_range() || !s.ref().track_slots.empty())
        throw std::runtime_error("Grouped pre-step requires unmapped slots");
      auto stream=celeritas::device().stream(s.stream_id()).get();
      if (!stream) throw std::runtime_error("Grouped pre-step requires a device stream");
      auto& counts=group_.page->counts;
      auto status=cudaMemsetAsync(counts.used,0,sizeof(counts.used),stream);
      if (status!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
      auto params=p.ptr<MemSpace::native>();
      auto state=s.ptr();
      preclassify<<<group_.capacity/128,128,0,stream>>>(params,state,gamma_,group_);
      prepare_charged<<<group_.capacity/128,128,0,stream>>>(params,state,group_);
      status=cudaGetLastError();
      if (status!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
      return;
    }
    auto apply=TrackExecutor{p.ptr<MemSpace::native>(),s.ptr(),Deferred{gamma_}};
    static ActionLauncher<decltype(apply)> const launch(*this);
    launch(s,apply);
    auto e=cudaGetLastError();
    if(e!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(e));
  }
};
}
celeritas::ActionRegistry::SPConstAction deferred_action(celeritas::ActionId id,
                                                         celeritas::ParticleId gamma,GroupView group) {
  return std::make_shared<DeferredAction>(id,gamma,group);
}
}
