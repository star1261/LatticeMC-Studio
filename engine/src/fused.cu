// Optional fused device scoring for Celeritas 0.7.1. Store the starting
// material flag and position, consume the final state directly on the same
// stream, and use exactly the same chord/endpoint estimator as the collector.
#include "Score.hh"
#include "corecel/sys/ActionRegistry.hh"
#include "celeritas/Units.hh"
#include "celeritas/global/ActionLauncher.device.hh"
#include "celeritas/global/CoreParams.hh"
#include "celeritas/global/CoreState.hh"
#include "celeritas/global/CoreTrackView.hh"
#include "celeritas/global/TrackExecutor.hh"
#include <cuda_runtime.h>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>

celeritas::ParticleId gamma_id(celeritas::CoreParams const&);
celeritas::VolumeId water_volume(celeritas::CoreParams const&);

namespace lattice_fused {
using namespace celeritas;

struct Before {
  Real3 pos;
  bool water;
};

// A track can be sorted between callbacks. Only track_slot_id is stable.
// Killed tracks may still deposit energy on their final step.
template<bool Pre>
struct ScoreTrack {
  Before* before;
  VolumeId water;
  ParticleId gamma;
  Batch* batch;
  double* energy;
  unsigned char const* regions;
  int bins;
  unsigned mask;
  int const* event;
  unsigned* calls;

  CELER_FUNCTION void operator()(CoreTrackView const& track) const {
#if CELER_DEVICE_COMPILE
    auto slot=track.track_slot_id().unchecked_get();
    auto status=track.sim().status();
    bool valid=status!=TrackStatus::inactive && status!=TrackStatus::errored;
    if constexpr (Pre) {
      auto& s=before[slot];
      s.water=valid && track.geometry().volume_id()==water;
      if (s.water) s.pos=track.geometry().pos();
    } else {
      // Full-slot launch, once for each captured physical step. No advance
      // of the host counter is required between launches of the same graph.
      if(!slot && calls) ++*calls;
      if (!valid || !before[slot].water) return;
      double e=track.physics_step().energy_deposition().value();
      if (e<=0.) return;
      Batch* out=batch+(event ? (*event)*(mask+1) : 0)+(slot & mask);
      auto const& a=before[slot].pos;
      auto const& b=track.geometry().pos();
      double p[3], q[3];
      for (int j=0;j<3;++j) {
        p[j]=a[j]/units::millimeter.value();
        q[j]=b[j]/units::millimeter.value();
      }
      Chord chord(p,q,track.particle().particle_id()==gamma,bins);
      Voxel v;
      double fraction;
      while (chord.next(v,fraction,{},regions)) {
        if (v.index<0 || v.region>3 || !isfinite(e)) {
          atomicAdd(&out->outside,1ULL);
          return;
        }
        atomicAdd(energy+v.index,e*fraction);
        atomicAdd(&out->edep[v.region],e*fraction);
      }
      atomicAdd(&out->hits,1ULL);
    }
#endif
  }
};

template<bool Pre>
class FusedAction final : public CoreStepActionInterface {
  ActionId id_;
  Grid* grid_;
  VolumeId water_;
  ParticleId gamma_;
 public:
  FusedAction(ActionId id,Grid* grid,VolumeId water,ParticleId gamma)
    : id_(id),grid_(grid),water_(water),gamma_(gamma) {}
  ActionId action_id() const final {return id_;}
  std::string_view label() const final {return Pre ? "lattice-pre" : "lattice-score";}
  std::string_view description() const final {
    return Pre ? "store water step start by track slot" : "deposit into water volume and regions";
  }
  StepActionOrder order() const final {
    return Pre ? StepActionOrder::user_pre : StepActionOrder::user_post;
  }
  void step(CoreParams const&,CoreStateHost&) const final {
    throw std::runtime_error("Fused scoring requires CUDA");
  }
  void step(CoreParams const& params,CoreStateDevice& state) const final {
    if (state.warming_up()) return;
    Grid& g=*grid_;
    if (state.stream_id().get()!=0 || g.event<0 || g.event>=g.batch_count ||
        state.size()>params.tracks_per_stream() || !g.before || !g.regions)
      throw std::runtime_error("Invalid fused scoring state");
    auto execute=TrackExecutor{params.ptr<MemSpace::native>(),state.ptr(),
      ScoreTrack<Pre>{static_cast<Before*>(g.before),water_,gamma_,
                      g.batches+(g.device_event?0:g.event*g.shards),g.energy,g.regions,g.bins,
                      static_cast<unsigned>(g.shards-1),g.device_event,g.device_launches}};
    static ActionLauncher<decltype(execute)> const launcher(*this);
    launcher(state,execute);
    auto error=cudaGetLastError();
    if (error!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(error));
    if constexpr (!Pre) ++g.launches;
  }
};
}

void install_fused(celeritas::CoreParams const& core,Grid* grid) {
  using lattice_fused::Before;
  using lattice_fused::FusedAction;
  if (!grid || !grid->split || !grid->regions || grid->before || core.max_streams()!=1)
    throw std::runtime_error("Fused scoring requires split scoring with a single stream");
  auto error=cudaMalloc(&grid->before,core.tracks_per_stream()*sizeof(Before));
  if (error!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(error));
  auto const& registry=core.action_reg();
  auto water=water_volume(core);
  auto gamma=gamma_id(core);
  registry->insert(std::make_shared<FusedAction<true>>(registry->next_id(),grid,water,gamma));
  registry->insert(std::make_shared<FusedAction<false>>(registry->next_id(),grid,water,gamma));
}
