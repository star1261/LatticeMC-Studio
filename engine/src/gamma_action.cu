// The experimental G4 photon port is a pair of Celeritas actions. They
// run before propagation, and after propagation but before discrete selection.
// No Geant4 or Celeritas library files are changed by these actions.
#include "GeneralGamma.hh"
#include "HybridFlight.hh"
#include "../physics/Epics2017.hh"
#include "PhotonDispatch.hh"
#include "PostQueue.cuh"
#include "GroupReserve.cuh"
#include "corecel/sys/Device.hh"
#include "corecel/sys/Stream.hh"
#include <algorithm>
#include "celeritas/global/ActionSequence.hh"
#include "Compton.hh"
#include "Conversion.hh"
#include "celeritas/phys/InteractionApplier.hh"
#include "celeritas/phys/ParticleParams.hh"
#include "celeritas/phys/PDGNumber.hh"
#include "corecel/sys/ActionRegistry.hh"
#include "celeritas/Units.hh"
#include "celeritas/global/ActionLauncher.device.hh"
#include "celeritas/global/CoreParams.hh"
#include "celeritas/global/CoreState.hh"
#include "celeritas/global/CoreTrackView.hh"
#include "celeritas/global/TrackExecutor.hh"
#include "celeritas/phys/PhysicsStepUtils.hh"
#include <cuda_runtime.h>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string_view>
#include <vector>

celeritas::ParticleId gamma_id(celeritas::CoreParams const&);
namespace lattice_gamma {
GroupStorage::~GroupStorage() {
  if (view.page) cudaFree(view.page);
}
namespace gpu {
using namespace celeritas;

#include "Woodcock.cuh"
#include "SameMaterial.cuh"
#include "OpticalIntegral.cuh"

enum class Path { normal, packed, walk, walk_check, hybrid, hybrid_check };
template<bool Flight, bool Delta=false, FlightCache Cache=FlightCache::off,Path P=Path::normal>
struct PhotonStep {
  static constexpr bool hybrid=P==Path::hybrid || P==Path::hybrid_check;
  static_assert(!hybrid || (Flight && Delta));
  static_assert(Cache==FlightCache::off || (Flight && !Delta));
  Tables const* tables;
  Counts* bins;
  ParticleId gamma;
  ActionId kn;
  ActionId pair;
  unsigned options;
  Cached* cached;
  FlightExtra extra{};

  CELER_FUNCTION void operator()(CoreTrackView const& track) const {
    flight_step<0>(track,nullptr);
  }
  template<unsigned Band,bool Integral=false>
  CELER_FUNCTION void flight_step(CoreTrackView const& track,GroupPlanes const* grid_planes) const {
    static_assert(Band==0 || (hybrid && Band<=2));
    static_assert(!Integral || Band==1);
#if CELER_DEVICE_COMPILE
    auto sim=track.sim();
    if (sim.status()!=TrackStatus::alive) return;
    auto particle=track.particle();
    if (particle.particle_id()!=gamma) return;
    auto physics=track.physics();
    Counts& cnt=bins[track.track_slot_id().unchecked_get()&(shards-1)];
    double e=particle.energy().value();
    bool deferred=Flight && (options&defer_limit) && Tables::inside(e);
    if (deferred ? bool(sim.post_step_action()) :
        sim.post_step_action()!=physics.scalars().discrete_action()) {
      if constexpr (Flight) atomicAdd(&cnt.error,1ULL);
      return; // along step ended at a boundary or was terminated
    }
    auto material=track.material();
    auto index=material.material_id().unchecked_get();
    if (index>=tables->count) { atomicAdd(&cnt.error,1ULL); return; }
    unsigned m=tables->map[index];
    if (m>=tables->count) { atomicAdd(&cnt.error,1ULL); return; }
    if (!tables->inside(e)) {
      if constexpr (Flight) atomicAdd(&cnt.original[m],1ULL);
      return; // outside the tabulated range, retain Celeritas
    }
    auto step=track.physics_step();
    Prob p{};
    auto slot=track.track_slot_id().unchecked_get();
    if constexpr (Flight && Delta && !hybrid) {
      if (!woodcock::advance<P==Path::packed>(track,tables,e,slot,m,extra)) {
        atomicAdd(&cnt.error,1ULL);
        return;
      }
    }
    bool reused=false;
    if constexpr (hybrid) {
      if (Band==2 || (Band==0 && e>=delta_min_mev)) {
        if (!woodcock::advance<true,true,Band==2>(track,tables,e,slot,m,extra,&p)) {
          atomicAdd(&cnt.error,1ULL);
          return;
        }
      } else {
        // Low-energy atomic tables use their original splines. Only exact
        // (energy, material row) matches may reuse a previous calculation.
        constexpr auto policy=P==Path::hybrid_check ? FlightCache::verify : FlightCache::reuse;
        if (!flight_probability<policy>(*tables,m,e,cached[slot],p,reused)) {
          atomicAdd(&cnt.error,1ULL);
          return;
        }
      }
    } else if constexpr (P==Path::packed && !Delta) {
      reused=cached[slot].matches(m,e);
      p=reused ? cached[slot].value : extra.packed->lookup(*tables,m,e);
      if constexpr (Cache==FlightCache::verify) {
        if (!same_prob(p,tables->lookup(m,e))) {
          atomicAdd(&cnt.error,1ULL);
          return;
        }
      }
    } else if constexpr (Cache!=FlightCache::off) {
      if (!flight_probability<Cache>(*tables,m,e,cached[slot],p,reused)) {
        atomicAdd(&cnt.error,1ULL);
        return;
      }
    } else if (!Flight && cached) {
      // Only a true discrete collision can use the saved probabilities.
      // Check both invariants; stale data must cause the run to fail.
      auto const& reuse=cached[slot];
      if (reuse.mev!=e || reuse.medium!=m) { atomicAdd(&cnt.error,1ULL); return; }
      p=reuse.value;
    } else {
      p=tables->lookup(m,e);
    }
    if (!(p.mu>0 && p.cdf1>=0 && p.cdf1<=p.cdf2 && p.cdf2<=1)) {
      atomicAdd(&cnt.error,1ULL);
      return;
    }
    if constexpr (Flight) {
      if constexpr (P==Path::walk || P==Path::walk_check || hybrid) {
        if (!hybrid || Band==1 || (Band==0 && e<delta_min_mev)) {
          if constexpr (hybrid) {
            auto& tally=same_material::totals[slot%shards];
            atomicAdd(&tally.soft,1ULL);
            if (reused) atomicAdd(&tally.hits,1ULL);
          }
          if constexpr (Integral) {
            if (!optical::integrate<optical::verify>(
                  track,extra,grid_planes,tables,slot,e,m,p,reused)) {
              atomicAdd(&cnt.error,1ULL);
              return;
            }
          } else if (!same_material::advance<P==Path::walk_check || P==Path::hybrid_check,hybrid,Band==1>(
                  track,extra,slot,m,p,grid_planes)) {
            atomicAdd(&cnt.error,1ULL);
            return;
          }
        }
      }
      // Consume the optical depth maintained by the live transport engine,
      // including the remainder across the last boundary. No fresh draw here.
      double mm=units::millimeter.value();
      double length=p.length_mm(physics.interaction_mfp())*mm;
      if (!(length>0 && isfinite(length))) {
        atomicAdd(&cnt.error,1ULL);
        return;
      }
      double mu=p.mu/mm;
      step.macro_xs(mu);
      if (cached && !reused) {
        cached[slot]=Cached{e,m,p};
        if constexpr (Cache!=FlightCache::off) atomicAdd(&cnt.flight_refreshes,1ULL);
      }
      // The neutral updater needs the total cross section. Only the native
      // discrete selector reads the four partials, and it is bypassed for
      // all supported photons. Keep this an independently testable switch.
      if (!(options&omit_partial)) {
        double part[4]={};
        part[p.upper ? pair_production : photoelectric]=p.cdf1;
        part[p.is_soft() ? rayleigh : compton]=p.cdf2-p.cdf1;
        part[p.is_soft() ? compton : p.upper ? photoelectric : rayleigh]=1.-p.cdf2;
        for (unsigned j=0;j<4;++j)
          step.per_process_xs(id_cast<ParticleProcessId>(tables->proc[j]))=part[j]*mu;
      }
      StepLimit candidate;
      candidate.step=length;
      candidate.action=physics.scalars().discrete_action();
      sim.reset_step_limit(candidate);
      atomicAdd(&cnt.covered[m],1ULL);
    } else {
      // The geometry has accepted this step as a discrete interaction.
      // Apply G4GammaGeneralProcess's ordered probabilities before Celeritas
      // dispatches a model. When enabled, the two specialized models
      // sample their own secondaries and do not use the default selector.
      auto rng=track.rng();
      unsigned branch=p.sample(generate_canonical(rng));
      if ((kn && branch==compton) || (pair && branch==pair_production)) {
        step.element(ElementComponentId{});
        physics.reset_interaction_mfp();
        sim.post_step_action(branch==compton ? kn : pair);
        atomicAdd(&cnt.choice[m][branch],1ULL);
        return;
      }
      auto proc=id_cast<ParticleProcessId>(tables->proc[branch]);
      auto model=physics.make_model_finder(proc)(particle.energy());
      if (!model) {
        atomicAdd(&cnt.error,1ULL);
        return;
      }
      ElementComponentId element{};
      if (material.material_record().num_elements()==1) {
        element=ElementComponentId{0};
      } else if (auto grid=physics.cdf_table(model)) {
        element=physics.make_element_selector(grid,particle.energy())(rng);
      }
      auto action=physics.model_to_action(physics.model_id(model));
      if (!action) { atomicAdd(&cnt.error,1ULL); return; }
      step.element(element);
      physics.reset_interaction_mfp();
      sim.post_step_action(action);
      atomicAdd(&cnt.choice[m][branch],1ULL);
    }
#endif
  }
};

template<class Engine>
struct Next {
  Engine* rng;
  CELER_FUNCTION double operator()() { return generate_canonical(*rng); }
};
struct Scatter {
  static constexpr char const* label="g4-compton-scatter";
  static constexpr char const* description="sample Klein-Nishina photon and recoil in Geant4 draw order";
  lattice_kn::Params params;
  ParticleId electron;
  Counts* bins;
  CELER_FUNCTION Interaction operator()(CoreTrackView const& track) const {
#if CELER_DEVICE_COMPILE
    auto rng=track.rng();
    Next<decltype(rng)> random{&rng};
    auto d=track.geometry().dir();
    double e=track.particle().energy().value();
    lattice_kn::Input in{{d[0],d[1],d[2]},e};
    auto a=lattice_kn::sample(params,in,random);
    Counts& cnt=bins[track.track_slot_id().unchecked_get()&(shards-1)];
    atomicAdd(&cnt.kn_calls,1ULL);
    if (!a.attempts) {
      if (e>params.activation) atomicAdd(&cnt.error,1ULL);
      else atomicAdd(&cnt.kn_below,1ULL);
      return Interaction::from_unchanged();
    }
    double sum=a.photon_mev+a.electron_mev+a.local_mev;
    if (!isfinite(sum) || fabs(sum-e)>1.e-11 || a.photon_mev<0 ||
        a.electron_mev<0 || a.local_mev<0) {
      atomicAdd(&cnt.error,1ULL);
      return Interaction::from_failure();
    }
    Interaction out{};
    if (a.photon_mev>0) {
      out.energy=units::MevEnergy{a.photon_mev};
      out.direction={a.photon.x,a.photon.y,a.photon.z};
    } else {
      out=Interaction::from_absorption();
      atomicAdd(&cnt.kn_stopped,1ULL);
    }
    out.energy_deposition=units::MevEnergy{a.local_mev};
    if (a.electron_mev>0) {
      auto alloc=track.physics_step().make_secondary_allocator();
      auto* sec=alloc(1);
      if (!sec) {
        atomicAdd(&cnt.error,1ULL);
        return Interaction::from_failure();
      }
      sec->particle_id=electron;
      sec->energy=units::MevEnergy{a.electron_mev};
      sec->direction={a.electron.x,a.electron.y,a.electron.z};
      out.secondaries={sec,1};
      atomicAdd(&cnt.kn_electrons,1ULL);
    }
    return out;
#else
    return Interaction::from_failure();
#endif
  }
};
struct Conversion {
  static constexpr char const* label="g4-pair-conversion";
  static constexpr char const* description="sample the conversion atom and the outgoing lepton pair";
  Tables const* tables;
  lattice_conv::Data const* data;
  ParticleId electron,positron;
  Counts* bins;
  CELER_FUNCTION Interaction operator()(CoreTrackView const& track) const {
#if CELER_DEVICE_COMPILE
    auto rng=track.rng();
    Next<decltype(rng)> random{&rng};
    auto d=track.geometry().dir();
    double e=track.particle().energy().value();
    Counts& cnt=bins[track.track_slot_id().unchecked_get()&(shards-1)];
    auto index=track.material().material_id().unchecked_get();
    if (index>=tables->count) {
      atomicAdd(&cnt.error,1ULL);
      return Interaction::from_failure();
    }
    unsigned m=tables->map[index];
    lattice_conv::Source in{{d[0],d[1],d[2]},e,m};
    auto a=lattice_conv::convert(*data,in,random);
    double deficit=a.ekin+a.pkin+2.*data->mass-e;
    if (!a.valid || !a.z || a.z>studio::max_z || !isfinite(deficit) || fabs(deficit)>1.e-11 ||
        !(a.ekin>=0 && a.pkin>=0) ||
        !isfinite(a.electron.x+a.electron.y+a.electron.z+a.positron.x+a.positron.y+a.positron.z)) {
      atomicAdd(&cnt.error,1ULL);
      return Interaction::from_failure();
    }
    auto alloc=track.physics_step().make_secondary_allocator();
    auto* sec=alloc(2);
    if (!sec) {
      atomicAdd(&cnt.error,1ULL);
      return Interaction::from_failure();
    }
    sec[0].particle_id=electron;
    sec[0].energy=units::MevEnergy{a.ekin};
    sec[0].direction={a.electron.x,a.electron.y,a.electron.z};
    sec[1].particle_id=positron;
    sec[1].energy=units::MevEnergy{a.pkin};
    sec[1].direction={a.positron.x,a.positron.y,a.positron.z};
    atomicAdd(&cnt.converted[m][a.z],1ULL);
    Interaction out=Interaction::from_absorption();
    out.secondaries={sec,2};
    return out;
#else
    return Interaction::from_failure();
#endif
  }
};

template<class Model>
class FinalAction final : public CoreStepActionInterface {
  ActionId id_;
  Model model_;
 public:
  FinalAction(ActionId id,Model model) :id_(id),model_(model) {}
  ActionId action_id() const final {return id_;}
  std::string_view label() const final { return Model::label; }
  std::string_view description() const final { return Model::description; }
  StepActionOrder order() const final {return StepActionOrder::post;}
  void step(CoreParams const&,CoreStateHost&) const final {
    throw std::runtime_error("GPU required for photon final-state sampling");
  }
  void step(CoreParams const& core,CoreStateDevice& state) const final {
    if (state.warming_up()) return;
    auto apply=make_action_track_executor(core.ptr<MemSpace::native>(),state.ptr(),
        this->action_id(),InteractionApplier{Model{model_}});
    static ActionLauncher<decltype(apply)> const launch(*this);
    launch(state,apply);
    auto error=cudaGetLastError();
    if (error!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(error));
  }
  Model const& model() const {return model_;}
};
void check(cudaError_t s) {
  if (s!=cudaSuccess)
    throw std::runtime_error(std::string("Photon port: ")+cudaGetErrorString(s));
}
#include "GroupedFlight.cuh"

template<bool Flight, bool Delta=false, FlightCache Cache=FlightCache::off,Path P=Path::normal>
class Action final : public CoreStepActionInterface {
  GroupView grouped_;
  ActionId id_;
  PhotonStep<Flight,Delta,Cache,P> run_;
 public:
  Action(ActionId id, State const& s,ParticleId gamma,ActionId kn,ActionId pair)
      :grouped_(s.grouped?s.grouped->view:GroupView{}),id_(id),
       run_{s.gpu,s.counts,gamma,kn,pair,s.options,s.cached,s.extra} {}
  ActionId action_id() const final {return id_;}
  std::string_view label() const final {
    return Flight ? "g4-gamma-flight" : "g4-gamma-choice";
  }
  std::string_view description() const final {
    return Flight ? "limit photon travel from the Geant4 general-process tables" :
                    "select the electromagnetic photon process using Geant4 probabilities";
  }
  StepActionOrder order() const final {
    // No tracking reordering in this mode. The second callback must run after
    // boundary processing and before the ordinary discrete selection action.
    return Flight ? StepActionOrder::user_pre : StepActionOrder::sort_along;
  }
  void step(CoreParams const&,CoreStateHost&) const final {
    throw std::runtime_error("GPU required for the G4 photon port");
  }
  void step(CoreParams const& core,CoreStateDevice& state) const final {
    if (state.warming_up()) return;
    if (state.stream_id().get()!=0) throw std::runtime_error("Expected a single CUDA stream");
    if constexpr (Flight && P==Path::hybrid) {
      if (grouped_.page) {
        grouped::launch(core,state,run_,grouped_);
        return;
      }
    }
    // TrackExecutor deduces its functor type from a forwarding reference.
    // An lvalue would embed a host reference in the CUDA kernel argument.
    auto apply=TrackExecutor{core.ptr<MemSpace::native>(),state.ptr(),PhotonStep<Flight,Delta,Cache,P>{run_}};
    static ActionLauncher<decltype(apply)> const launch(*this);
    launch(state,apply);
    auto err=cudaGetLastError();
    if (err!=cudaSuccess)
      throw std::runtime_error(std::string(label())+": "+cudaGetErrorString(err));
  }
};
} // namespace gpu

#include "PhotonFactors.cuh"

// Separate from the desktop settings. The synthetic test launcher enables
// exactly one specialisation in an otherwise ordinary native CT session.
static void prepare_flight_test(State& s) {
  auto arg=std::getenv("LAB_CT_FLIGHT_TEST");
  if (!arg) return;
  std::string_view mode=arg;
  bool packed=mode=="packed" || mode=="packed_check";
  bool hybrid=mode=="hybrid" || mode=="hybrid_check";
  bool major=mode=="major" || mode=="major_check" || hybrid;
  bool walk=mode=="walk" || mode=="walk_check";
  bool verify=mode=="packed_check" || mode=="major_check" || mode=="walk_check" || mode=="hybrid_check";
  auto cache=packed ? (verify?FlightCache::verify:FlightCache::reuse) : FlightCache::off;
  auto session=std::getenv("LAB_CT_SESSION");
  if ((!packed && !major && !walk) || !studio::is_ct() || !session ||
      std::string_view(session)!="1" || !std::getenv("LAB_CT_GEOMETRY") ||
      s.options!=7 || s.factor_model || !s.cached || gpu::woodcock::enabled()!=major ||
      s.flight_cache!=cache || (std::getenv("LAB_CT_QUEUE") && !std::getenv("LAB_CT_LARGE")
                                && !std::getenv("LAB_CT_ACCEL")))
    throw std::runtime_error("Unsupported photon trial configuration");
  s.extra.verify=verify;
  if (walk || hybrid) {
    std::ifstream file("ct-material.u8",std::ios::binary|std::ios::ate);
    auto n=file.tellg();
    if (!file || n<=0 || n>2000000000)
      throw std::runtime_error("Invalid CT material grid");
    std::vector<unsigned char> labels(static_cast<std::size_t>(n));
    file.seekg(0);
    if (!file.read(reinterpret_cast<char*>(labels.data()),n))
      throw std::runtime_error("Incomplete CT material grid");
    for (auto m:labels) if (m>=s.tables->count)
      throw std::runtime_error("Invalid CT material row");
    unsigned char* data{};
    gpu::check(cudaMalloc(&data,labels.size()));
    gpu::check(cudaMemcpy(data,labels.data(),labels.size(),cudaMemcpyHostToDevice));
    s.extra.labels=data;
    s.extra.cells=labels.size();
    gpu::same_material::clear();
    // Reset before the first resident segment, even on a reused device.
    s.optical=OpticalPolicy::classify(s.native_grid,labels.data(),labels.size());
    if (s.optical.integral()) gpu::optical::reset();
  }
  if (!walk) {
    auto bands=std::make_unique<FlightBands>(*s.tables);
    FlightBands* data{};
    gpu::check(cudaMalloc(&data,sizeof(FlightBands)));
    gpu::check(cudaMemcpy(data,bands.get(),sizeof(FlightBands),cudaMemcpyHostToDevice));
    s.extra.packed=data;
    if (hybrid) {
      auto rows=std::make_unique<HybridBounds>(*bands,s.tables->count);
      HybridBounds* device{};
      gpu::check(cudaMalloc(&device,sizeof(HybridBounds)));
      gpu::check(cudaMemcpy(device,rows.get(),sizeof(HybridBounds),cudaMemcpyHostToDevice));
      s.extra.hybrid=device;
    }
  }
  std::cout<<"ct_flight_test="<<mode<<" bytes="
           <<s.extra.cells+(walk?0:sizeof(FlightBands))+(hybrid?sizeof(HybridBounds):0)<<std::endl;
}

void install(State& s,celeritas::CoreParams const& core) {
  if (!s.tables || s.tables->count!=studio::media_count() ||
      s.gpu || s.counts || core.max_streams()!=1)
    throw std::runtime_error("Unexpected photon action state");
  if (s.flight_cache!=FlightCache::off &&
      (!(s.options&cache_choice) || s.factor_model || !studio::is_ct() || gpu::woodcock::enabled()))
    throw std::runtime_error("Invalid CT flight cache configuration");
  // The legacy factorial diagnostic in PhotonFactors.cuh owns a two-medium
  // auxiliary array. It is deliberately excluded from the layered transport.
  if (s.factor_model && s.tables->count!=2)
    throw std::runtime_error("Photon factor diagnostics require the two-medium water geometry");
  gpu::check(cudaMalloc(&s.gpu,sizeof(Tables)));
  gpu::check(cudaMemcpy(s.gpu,s.tables.get(),sizeof(Tables),cudaMemcpyHostToDevice));
  gpu::check(cudaMalloc(&s.counts,sizeof(Counts)*shards));
  gpu::check(cudaMemset(s.counts,0,sizeof(Counts)*shards));
  if (s.options&cache_choice) {
    auto bytes=core.tracks_per_stream()*sizeof(Cached);
    gpu::check(cudaMalloc(&s.cached,bytes));
    gpu::check(cudaMemset(s.cached,0,bytes));
  }
  auto const& reg=core.action_reg();
  auto id=gamma_id(core);
  prepare_flight_test(s);
  if (auto mode=std::getenv("LAB_CT_ACCEL"); mode && std::string_view(mode)=="fast-grouped") {
    if (!s.extra.hybrid || s.extra.verify || s.grouped)
      throw std::runtime_error("Invalid grouped CT setup");
    gpu::grouped::initialize(s,core);
  }
  if (s.factor_model) {
    gpu::install_factors(s,core,id);
    return;
  }
  celeritas::ActionId kn,pair;
  if (s.use_kn) {
    auto electron=core.particle()->find(celeritas::pdg::electron());
    if (!electron) throw std::runtime_error("Cannot find a recoil electron species");
    if (s.options&reuse_model) {
      kn=reg->find_action("scat-klein-nishina");
      if (!kn) throw std::runtime_error("Cannot identify native Compton action");
    } else {
      kn=reg->next_id();
      reg->insert(std::make_shared<gpu::FinalAction<gpu::Scatter>>(kn,
                  gpu::Scatter{lattice_kn::parameters(),electron,s.counts}));
    }
    if (s.use_pair) {
      auto positron=core.particle()->find(celeritas::pdg::positron());
      if (!positron) throw std::runtime_error("Missing positron");
      auto conversion=lattice_conv::parameters();
      auto const& data=*conversion;
      if (data.count!=s.tables->count)
        throw std::runtime_error("Inconsistent photon and pair conversion table sizes");
      for (unsigned m=0;m<data.count;++m) {
        auto const& soft=s.tables->medium[m].soft;
        if (data.mat[m].count!=soft.n)
          throw std::runtime_error("Inconsistent number of conversion elements");
        for (unsigned j=0;j<soft.n;++j)
          if (data.mat[m].atom[j].z!=static_cast<unsigned>(soft.atoms[j].z))
            throw std::runtime_error("Inconsistent conversion element order");
      }
      gpu::check(cudaMalloc(&s.conversion,sizeof(data)));
      gpu::check(cudaMemcpy(s.conversion,&data,sizeof(data),cudaMemcpyHostToDevice));
      if (s.options&reuse_model) {
        pair=reg->find_action("conv-bethe-heitler");
        if (!pair) throw std::runtime_error("Cannot identify native pair conversion action");
      } else {
        pair=reg->next_id();
        reg->insert(std::make_shared<gpu::FinalAction<gpu::Conversion>>(pair,
                    gpu::Conversion{s.gpu,s.conversion,electron,positron,s.counts}));
      }
    }
  }
  if (gpu::woodcock::enabled()) {
    if (!studio::is_ct()) throw std::runtime_error("Woodcock requires Studio CT");
    gpu::woodcock::reset();
    if (s.extra.hybrid) {
      if (s.extra.verify)
        reg->insert(std::make_shared<gpu::Action<true,true,FlightCache::off,gpu::Path::hybrid_check>>(reg->next_id(),s,id,kn,pair));
      else
        reg->insert(std::make_shared<gpu::Action<true,true,FlightCache::off,gpu::Path::hybrid>>(reg->next_id(),s,id,kn,pair));
    } else if (s.extra.packed)
      reg->insert(std::make_shared<gpu::Action<true,true,FlightCache::off,gpu::Path::packed>>(reg->next_id(),s,id,kn,pair));
    else
      reg->insert(std::make_shared<gpu::Action<true,true>>(reg->next_id(),s,id,kn,pair));
  } else if (s.extra.labels) {
    if (s.extra.verify)
      reg->insert(std::make_shared<gpu::Action<true,false,FlightCache::off,gpu::Path::walk_check>>(reg->next_id(),s,id,kn,pair));
    else
      reg->insert(std::make_shared<gpu::Action<true,false,FlightCache::off,gpu::Path::walk>>(reg->next_id(),s,id,kn,pair));
  } else if (s.extra.packed) {
    if (s.extra.verify)
      reg->insert(std::make_shared<gpu::Action<true,false,FlightCache::verify,gpu::Path::packed>>(reg->next_id(),s,id,kn,pair));
    else
      reg->insert(std::make_shared<gpu::Action<true,false,FlightCache::reuse,gpu::Path::packed>>(reg->next_id(),s,id,kn,pair));
  } else if (s.flight_cache==FlightCache::verify) {
    reg->insert(std::make_shared<gpu::Action<true,false,FlightCache::verify>>(reg->next_id(),s,id,kn,pair));
  } else if (s.flight_cache==FlightCache::reuse) {
    reg->insert(std::make_shared<gpu::Action<true,false,FlightCache::reuse>>(reg->next_id(),s,id,kn,pair));
  } else {
    reg->insert(std::make_shared<gpu::Action<true>>(reg->next_id(),s,id,kn,pair));
  }
  reg->insert(std::make_shared<gpu::Action<false>>(reg->next_id(),s,id,kn,pair));
}

Sequence dispatch(State const& s,celeritas::CoreParams const& core,Sequence const& original,
                  celeritas::ActionRegistry::SPConstAction const& charged) {
  using namespace celeritas;
  if (!s.gpu || !s.counts || (!s.options && !charged) || !s.use_kn || !original)
    throw std::runtime_error("Expected installed photon actions");
  auto const& source=*core.action_reg();
  auto pre=source.find_action("pre-step");
  auto kn=source.find_action("scat-klein-nishina");
  auto pair=source.find_action("conv-bethe-heitler");
  auto flight=source.find_action("g4-gamma-flight");
  auto choice=source.find_action("g4-gamma-choice");
  auto linear=source.find_action("along-step-general-linear");
  if (charged && (!linear || charged->action_id()!=linear || charged->label()!="lattice-urban-step"))
    throw std::runtime_error("Unexpected charged step override");
  if (!pre || !flight || !choice || !kn || !pair)
    throw std::runtime_error("Expected the Celeritas 0.7.1 action layout");
  auto gamma=gamma_id(core);
  auto electron=core.particle()->find(pdg::electron());
  auto positron=core.particle()->find(pdg::positron());
  if (!gamma || !electron || !positron) throw std::runtime_error("Missing species");

  // The core registry is left untouched. Create an ordered projection for
  // this stepper with identical action IDs and identical begin/end callbacks.
  auto epics=studio::epics2017::make_action(core);
  bool epics_seen=false;
  ActionRegistry execution;
  while(execution.num_actions()<source.num_actions()) {
    auto id=execution.next_id();
    if (id==epics->action_id()) {
      execution.insert(epics);
    } else if (charged && id==linear) {
      execution.insert(charged);
    } else if (id==pre && (s.options&defer_limit)) {
      execution.insert(deferred_action(id,gamma,s.grouped?s.grouped->view:GroupView{}));
    } else if (id==kn && (s.options&reuse_model)) {
      execution.insert(std::make_shared<gpu::FinalAction<gpu::Scatter>>(id,
              gpu::Scatter{lattice_kn::parameters(),electron,s.counts}));
    } else if (id==pair && s.use_pair && (s.options&reuse_model)) {
      execution.insert(std::make_shared<gpu::FinalAction<gpu::Conversion>>(id,
              gpu::Conversion{s.gpu,s.conversion,electron,positron,s.counts}));
    } else {
      bool inserted=false;
      for (auto const& a:source.mutable_actions()) {
        if (a->action_id()==id) {
          execution.insert(a);
          inserted=true;
          break;
        }
      }
      if (!inserted) execution.insert(source.action(id));
    }
  }
  auto candidate=std::make_shared<ActionSequence>(execution,ActionSequence::Options{});
  auto const& current=candidate->actions();
  auto const& previous=original->actions();
  if (current.begin_run()!=previous.begin_run() || current.end_transport()!=previous.end_transport()
      || current.step().size()!=previous.step().size())
    throw std::runtime_error("Action callbacks lost in photon specialization");

  std::ofstream audit("photon-sequence.csv");
  audit<<"id,original,active\n";
  bool seen_pre=false,seen_flight=false,seen_along=false,seen_choice=false;
  for (std::size_t i=0;i<current.step().size();++i) {
    auto const& old=*previous.step()[i];
    auto const& act=*current.step()[i];
    if (old.action_id()!=act.action_id() || old.order()!=act.order())
      throw std::runtime_error("Changed transport action order");
    audit<<act.action_id().get()<<','<<old.label()<<','<<act.label()<<'\n';
    if (act.action_id()==epics->action_id()) {
      if (epics_seen || &act!=dynamic_cast<CoreStepActionInterface const*>(epics.get()))
        throw std::runtime_error("Wrong EPICS2017 action in step sequence");
      epics_seen=true;
    }
    if (act.action_id()==pre) seen_pre=true;
    if (act.action_id()==flight) {
      if (!seen_pre || seen_along) throw std::runtime_error("Incorrect photon limit order");
      seen_flight=true;
    }
    if ((s.options&defer_limit) && seen_pre && !seen_flight && act.action_id()!=pre)
      throw std::runtime_error("An intervening action could read incomplete photon limits");
    if (act.order()==StepActionOrder::along) {
      if (!seen_flight || seen_choice) throw std::runtime_error("Unexpected transport order");
      seen_along=true;
    }
    if (act.action_id()==choice) seen_choice=true;
    if (act.order()==StepActionOrder::pre_post && !seen_choice)
      throw std::runtime_error("Unexpected selector before photon choice");
  }
  audit.close();
  if (!audit || !seen_along || !seen_choice)
    throw std::runtime_error("Invalid optimized sequence");
  std::cout<<"photon_speed="<<s.options<<" verified_actions="<<current.step().size()<<'\n';
  if (!epics_seen) throw std::runtime_error("Missing EPICS2017 action");
  std::cout<<"pe_final_dispatch=epics2017"<<std::endl;
  return candidate;
}

void finish(State& s,bool keep) {
  if (!s.tables || s.tables->count!=studio::media_count())
    throw std::runtime_error("Missing photon audit material map");
  unsigned const count=s.tables->count;
  std::vector<Counts> rows(shards);
  gpu::check(cudaDeviceSynchronize());
  gpu::check(cudaMemcpy(rows.data(),s.counts,sizeof(Counts)*shards,cudaMemcpyDeviceToHost));
  if (keep) {
    gpu::check(cudaMemset(s.counts,0,sizeof(Counts)*shards));
  } else {
    gpu::check(cudaFree(s.gpu));
    gpu::check(cudaFree(s.counts));
    if (s.cached) gpu::check(cudaFree(s.cached));
    s.cached=nullptr;
    if (s.conversion) gpu::check(cudaFree(s.conversion));
    s.conversion=nullptr;
    s.gpu=nullptr;
    s.counts=nullptr;
  }
  gpu::woodcock::report(s.extra.hybrid!=nullptr);
  if (keep) gpu::woodcock::reset();
  if (s.extra.labels) {
    gpu::same_material::report(s.extra.hybrid!=nullptr);
    if (s.grouped) {
      if (s.grouped->view.integral!=s.optical.integral())
        throw std::runtime_error("Inconsistent optical integration schedule");
      std::cout<<"optical_policy=2 max_pitch_um=3000 native="<<int(s.native_grid.nx>0)
               <<" adjacent="<<s.optical.adjacent<<" mixed="<<s.optical.mixed<<'\n';
      if (s.optical.integral()) gpu::optical::report();
    }
    if (keep) {
      gpu::same_material::clear();
      if (s.optical.integral()) gpu::optical::reset();
    }
  }
  if (!keep) {
    if (s.extra.labels) gpu::check(cudaFree(const_cast<unsigned char*>(s.extra.labels)));
    if (s.extra.packed) gpu::check(cudaFree(const_cast<FlightBands*>(s.extra.packed)));
    if (s.extra.hybrid) gpu::check(cudaFree(const_cast<HybridBounds*>(s.extra.hybrid)));
    s.extra={};
  }
  Counts sum{};
  for (auto const& r:rows) {
    sum.error+=r.error;
    sum.flight_refreshes+=r.flight_refreshes;
    sum.kn_calls+=r.kn_calls;
    sum.kn_electrons+=r.kn_electrons;
    sum.kn_stopped+=r.kn_stopped;
    sum.kn_below+=r.kn_below;
    for (unsigned m=0;m<count;++m) {
      sum.covered[m]+=r.covered[m];
      sum.original[m]+=r.original[m];
      for (unsigned z=0;z<=studio::max_z;++z) sum.converted[m][z]+=r.converted[m][z];
      for (unsigned j=0;j<4;++j) sum.choice[m][j]+=r.choice[m][j];
    }
  }
  if (s.factor_model) gpu::finish_factors(s,sum);
  std::ofstream f("gamma-actions.csv");
  f<<"medium,ported_steps,native_steps,phot,compt,conv,rayl\n";
  unsigned long long selected=0, covered=0, scattered=0, native=0;
  for (unsigned m=0;m<count;++m) {
    f<<m<<','<<sum.covered[m]<<','<<sum.original[m];
    unsigned long long n=0;
    for (unsigned j=0;j<4;++j) {
      n+=sum.choice[m][j];
      f<<','<<sum.choice[m][j];
    }
    f<<'\n';
    if (n>sum.covered[m]) ++sum.error;
    selected+=n;
    covered+=sum.covered[m];
    native+=sum.original[m];
    scattered+=sum.choice[m][compton];
  }
  f.close();
  if (s.use_kn) {
    std::ofstream kn("compton-actions.csv");
    kn<<"calls,electrons,absorbed,below\n"<<sum.kn_calls<<','<<sum.kn_electrons<<','
      <<sum.kn_stopped<<','<<sum.kn_below<<'\n';
    kn.close();
    if (!kn || sum.kn_calls!=scattered ||
        !sum.kn_calls || sum.kn_electrons>sum.kn_calls || sum.kn_stopped>sum.kn_calls)
      ++sum.error;
  }
  if (s.use_pair) {
    std::ofstream pairs("conversion-actions.csv");
    pairs<<"medium";
    for (unsigned z=1;z<=studio::max_z;++z)
      if (lattice_conv::report_z(count,z)) pairs<<",z"<<z;
    pairs<<",calls\n";
    for (unsigned m=0;m<count;++m) {
      auto const& soft=s.tables->medium[m].soft;
      bool present[studio::max_z+1]{};
      for (unsigned i=0;i<soft.n;++i) present[soft.atoms[i].z]=true;
      if (sum.converted[m][0]) ++sum.error;
      unsigned long long calls=0;
      pairs<<m;
      for (unsigned z=1;z<=studio::max_z;++z) {
        if (sum.converted[m][z] && !present[z]) ++sum.error;
        if (lattice_conv::report_z(count,z)) pairs<<','<<sum.converted[m][z];
        calls+=sum.converted[m][z];
      }
      pairs<<','<<calls<<'\n';
      if (calls!=sum.choice[m][pair_production]) ++sum.error;
    }
    pairs.close();
    if (!pairs) ++sum.error;
  }
  if (s.flight_cache!=FlightCache::off) {
    if (sum.flight_refreshes>covered) throw std::runtime_error("Invalid CT flight cache counts");
    std::cout<<"ct_flight_cache="<<static_cast<unsigned>(s.flight_cache)
             <<" cache_hits="<<covered-sum.flight_refreshes
             <<" cache_refreshes="<<sum.flight_refreshes<<'\n';
  }
  if (s.grouped) gpu::grouped::report(*s.grouped,covered+native);
  std::cout<<"gamma_port_steps="<<covered
           <<" gamma_port_choices="<<selected<<" invalid="<<sum.error<<std::endl;
  // CT can have zero voxels in the nominal water slot. All channels
  // still require real actions, valid process counts and a complete log.
  if (!f || !covered || (!studio::is_ct() && !sum.covered[1]) || !selected || sum.error)
    throw std::runtime_error("Missing or invalid GPU photon actions");
}
}

namespace lattice_queue {
void photon(Action const& a,celeritas::CoreParams const& core,DeviceState& state,View q,cudaStream_t stream) {
  using namespace lattice_gamma::gpu;
  if(q.group==4) {
    auto const& m=dynamic_cast<FinalAction<Scatter> const&>(a);
    kern::submit(core,state,q,m.model(),stream);
  } else if(q.group==5) {
    auto const& m=dynamic_cast<FinalAction<Conversion> const&>(a);
    kern::submit(core,state,q,m.model(),stream);
  } else throw std::runtime_error("Unknown queued photon model");
}
} // namespace lattice_queue
