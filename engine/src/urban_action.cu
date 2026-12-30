// Separate charged energy-loss kernel for the standard EM electron/positron
// fixture. Keep Celeritas 0.7.1 spatial transport, multiple scattering,
// tracking cuts, time update, boundary policy and secondary production.
// The execution order follows AlongStepGeneralLinearAction.cu, Copyright
// Celeritas contributors. The fluctuation law is described in UrbanLoss.hh.
#include "UrbanAction.hh"
#include "ChargedLanes.cuh"
#include "celeritas/alongstep/detail/AlongStepKernels.hh"
#include "celeritas/alongstep/detail/ElossApplier.hh"
#include "celeritas/alongstep/detail/TimeUpdater.hh"
#include "celeritas/alongstep/detail/TrackUpdater.hh"
#include "celeritas/em/params/UrbanMscParams.hh"
#include "celeritas/global/ActionLauncher.device.hh"
#include "celeritas/global/CoreParams.hh"
#include "celeritas/global/CoreState.hh"
#include "celeritas/global/TrackExecutor.hh"
#include "celeritas/phys/PhysicsStepUtils.hh"
#include "corecel/random/distribution/GenerateCanonical.hh"
#include <cuda_runtime.h>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "PoissonInverse.cuh"
namespace lattice_urban {
namespace {
using namespace celeritas;
void cuda_check(cudaError_t status) {
  if(status!=cudaSuccess) throw std::runtime_error(std::string("Urban loss: ")+cudaGetErrorString(status));
}
template<class Engine>
struct Draw {
  Engine* engine;
  CELER_FUNCTION double operator()() { return generate_canonical(*engine); }
  __device__ __forceinline__ int direct_count(double mu,double u,double base) const {
    int got=inverse_count::certified(mu,u,base);
    return got;
  }
};
struct Fluctuate {
  Params const* data;
  Count* hits;
  ParticleId electron,positron;

  CELER_FUNCTION units::MevEnergy operator()(CoreTrackView const& t) const {
    return evaluate<false>(t);
  }

  template<bool Paired,bool Direct=false>
  CELER_FUNCTION units::MevEnergy evaluate(CoreTrackView const& t) const {
#if CELER_DEVICE_COMPILE
    auto part=t.particle();
    auto phys=t.physics();
    auto mean=calc_mean_energy_loss(part,phys,t.sim().step_length());
    double e=part.energy().value();
    if(mean.value()==0.) return mean;
    unsigned id=t.material().material_id().unchecked_get();
    unsigned plus=part.particle_id()==positron;
    if(data->num_media>studio::media || id>=data->num_media ||
       (!plus && part.particle_id()!=electron) || !(mean.value()>0.) ||
       !isfinite(mean.value()) || !(e>0.) || !isfinite(e)) {
      atomicAdd(&hits->error,1ULL);
      return units::MevEnergy{0.};
    }
    unsigned m=data->map[id];
    if(m>=data->num_media) {
      atomicAdd(&hits->error,1ULL);
      return units::MevEnergy{0.};
    }
    auto slot=t.track_slot_id().unchecked_get();
    auto& counter=hits[(2*m+plus)*shards+(slot&(shards-1))];
    atomicAdd(&counter.calls,1ULL);
    auto rng=t.rng();
    Draw<decltype(rng)> draw{&rng};
    // If a non-boundary step already removes all kinetic energy there is
    // no residual energy to fluctuate in the Geant4 along-step process.
    Result result=mean.value()>=e ? Result{e,0} :
                  sample<Paired,Direct>(*data,{e,mean.value(),m,plus},draw);
    if ((result.flags&invalid) || !(result.loss>=0 && isfinite(result.loss))) {
      atomicAdd(&counter.error,1ULL);
      return units::MevEnergy{0.};
    }
    if(result.flags&sampled) atomicAdd(&counter.active,1ULL);
    if(result.flags&continuous_exc) atomicAdd(&counter.exc,1ULL);
    if(result.flags&continuous_ion) atomicAdd(&counter.ion,1ULL);
    if(result.flags&rare_normal) atomicAdd(&counter.tail,1ULL);
    if (result.loss>=e) {
      if(t.geometry().is_on_boundary()) {
        atomicAdd(&counter.boundary,1ULL);
        if(!(mean.value()<e)) atomicAdd(&counter.error,1ULL);
        // Record what remains for the next step without altering the sampled
        // path, the boundary transition, or the RNG state. Not an energy loss.
        else atomicAdd(&counter.boundary_carry_mev,e-mean.value());
        return mean;
      }
      atomicAdd(&counter.clamped,1ULL);
      return part.energy();
    }
    if (e-result.loss<=phys.particle_scalars().lowest_energy.value()
        && t.geometry().is_on_boundary()) {
      // The Celeritas cut exemption is distinct from the overshoot above.
      atomicAdd(&counter.subcut,1ULL);
      atomicAdd(&counter.subcut_carry_mev,e-result.loss);
    }
    return units::MevEnergy{result.loss};
#else
    return units::MevEnergy{0.};
#endif
  }
};

// Same parameters, counters, cuts and RNG. For non-native scoring keep
// the previous grouped recurrence and its integer division specialization.
struct GroupedFluctuate {
  Fluctuate input;
  CELER_FUNCTION units::MevEnergy operator()(CoreTrackView const& t) const {
    return input.evaluate<true>(t);
  }
};

struct InverseFluctuate {
  Fluctuate input;
  CELER_FUNCTION units::MevEnergy operator()(CoreTrackView const& t) const {
    return input.evaluate<true,true>(t);
  }
};

// Preserve Celeritas action order. The local energy loss law is unchanged.
// Only enabled in a dedicated equivalence and throughput experiment.
template<bool Update>
struct ChargedFinish {
  Fluctuate calc;
  CELER_FUNCTION void operator()(CoreTrackView& track) {
    celeritas::detail::TimeUpdater{}(track);
    celeritas::detail::ElossApplier{calc}(track);
    if constexpr (Update) {
#if CELER_DEVICE_COMPILE
      // Adapted from celeritas/alongstep/detail/TrackUpdater.hh v0.7.1,
      // Copyright Celeritas contributors, Apache-2.0 OR MIT. The native
      // action contracts this product and difference. Keep that rounding
      // even though the independent Urban loss sampler uses --fmad=false.
      auto sim=track.sim();
      if(sim.status()!=TrackStatus::errored && celeritas::detail::StepCounter{}(track)) {
        auto physics=track.physics();
        if(sim.post_step_action()!=physics.scalars().discrete_action()
            && (!CELERITAS_DEBUG || sim.post_step_action()!=track.tracking_cut_action())) {
          auto mfp=__fma_rn(-sim.step_length(),track.physics_step().macro_xs(),physics.interaction_mfp());
          if(!(mfp>0.) || !isfinite(mfp)) {
            atomicAdd(&calc.hits->error,1ULL);
            return;
          }
          physics.interaction_mfp(mfp);
        }
      }
#else
      celeritas::detail::TrackUpdater{}(track);
#endif
    }
  }
};

class ChargedAction final : public CoreStepActionInterface {
  ActionId id_;
  std::shared_ptr<UrbanMscParams const> msc_;
  Fluctuate calc_;
  int finish_;
  lattice_lanes::Index* lanes_;
  bool direct_;
  template<bool Update>
  void finish_step(CoreParams const& core,CoreStateDevice& state) const {
    auto apply=make_along_step_track_executor(core.ptr<MemSpace::native>(),state.ptr(),id_,
                                              ChargedFinish<Update>{calc_});
    static ActionLauncher<decltype(apply)> const launcher(*this,Update?"finish-three":"finish-two");
    launcher(*this,core,state,apply);
    if constexpr (!Update) celeritas::detail::launch_update_track(*this,core,state);
    cuda_check(cudaGetLastError());
  }
 public:
  ChargedAction(ActionId id,std::shared_ptr<UrbanMscParams const> const& msc,Fluctuate f,int finish,
                lattice_lanes::Index* lanes,bool direct)
       :id_(id),msc_(msc),calc_(f),finish_(finish),lanes_(lanes),direct_(direct) {}
  ActionId action_id() const final { return id_; }
  std::string_view label() const final { return "lattice-urban-step"; }
  std::string_view description() const final { return "apply Geant4 Urban loss fluctuations to standard linear transport"; }
  StepActionOrder order() const final { return StepActionOrder::along; }
  void step(CoreParams const&,CoreStateHost&) const final {
    throw std::runtime_error("Urban action requires CUDA");
  }
  void step(CoreParams const& core,CoreStateDevice& state) const final {
    if (state.stream_id().get()!=0) throw std::runtime_error("Unexpected CUDA stream");
    auto const& msc=msc_->device_ref();
    if(lanes_) {
      lattice_lanes::begin(core,state,msc,id_,*lanes_);
      auto launch_loss=[&](auto fluctuate) {
        // CTAD from an lvalue would store a host reference in the CUDA
        // kernel arguments. Own the functor, including its device pointers.
        using Loss=celeritas::detail::ElossApplier<decltype(fluctuate)>;
        static_assert(!std::is_reference_v<decltype(Loss::calc_eloss)>);
        auto loss=make_along_step_track_executor(core.ptr<MemSpace::native>(),state.ptr(),id_,
                                                Loss{fluctuate});
        lattice_lanes::submit(*lanes_,lattice_lanes::stream(state),loss);
      };
      if(direct_) launch_loss(InverseFluctuate{calc_});
      else if(lanes_->grouped) launch_loss(GroupedFluctuate{calc_});
      else launch_loss(calc_);
      lattice_lanes::end(core,state,id_,*lanes_);
      cuda_check(cudaGetLastError());
      return;
    }
    celeritas::detail::launch_limit_msc_step(*this,msc,core,state);
    celeritas::detail::launch_propagate(*this,core,state);
    celeritas::detail::launch_apply_msc(*this,msc,core,state);
    if(finish_==1) return finish_step<false>(core,state);
    if(finish_==2) return finish_step<true>(core,state);
    celeritas::detail::launch_update_time(*this,core,state);
    auto apply=make_along_step_track_executor(core.ptr<MemSpace::native>(),state.ptr(),id_,
                    celeritas::detail::ElossApplier{Fluctuate{calc_}});
    static ActionLauncher<decltype(apply)> const launch(*this,"apply-eloss-g4-urban");
    launch(*this,core,state,apply);
    celeritas::detail::launch_update_track(*this,core,state);
    cuda_check(cudaGetLastError());
  }
};

template<class T>
struct UrbanBuffer {
  T* data=nullptr;
  explicit UrbanBuffer(unsigned n) { cuda_check(cudaMalloc(&data,n*sizeof(T))); }
  ~UrbanBuffer() { cudaFree(data); }
  UrbanBuffer(UrbanBuffer const&)=delete;
  UrbanBuffer& operator=(UrbanBuffer const&)=delete;
};
struct Tape {
  double const* u;
  unsigned used=0;
  __host__ __device__ double operator()() {
    auto j=used++;
    return j<words ? u[j] : .5;
  }
};
__global__ void run_cases(Params const* p,Case const* in,Answer* out,unsigned n) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=n) return;
  Tape gen{in[i].tape};
  auto x=sample(*p,in[i].in,gen);
  out[i]={x,gen.used};
}
__global__ void run_normals(Params const* p,double const* in,double* out,unsigned n) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
  if (i>=n) return;
  unsigned flags=0;
  double x=normal(*p,in[i],flags);
  out[i]=flags&invalid ? 1.e30 : x;
}
}

ActionPtr device_action(celeritas::ActionId id,std::shared_ptr<celeritas::UrbanMscParams const> msc,
                        celeritas::ParticleId electron,celeritas::ParticleId positron,State& s) {
  if(!msc || !electron || !positron || s.data || s.hits || !s.params.num_media ||
     s.params.num_media>studio::media || s.params.num_media!=studio::media_count())
    throw std::runtime_error("Invalid charged action setup");
  auto const bytes=counter_slots(s.params.num_media)*sizeof(Count);
  cuda_check(cudaMalloc(&s.data,sizeof(Params)));
  cuda_check(cudaMemcpy(s.data,&s.params,sizeof(Params),cudaMemcpyHostToDevice));
  cuda_check(cudaMalloc(&s.hits,bytes));
  cuda_check(cudaMemset(s.hits,0,bytes));
  if(s.direct) {
    if(!s.grouped || s.lane_mode!=6)
      throw std::runtime_error("Direct inverse requires grouped native transport");
    inverse_count::upload();
  }
  if(s.lane_mode)s.lanes=lattice_lanes::create(s.lane_mode,s.lane_slots,s.grouped);
  return std::make_shared<ChargedAction>(id,msc,Fluctuate{s.data,s.hits,electron,positron},s.finish_mode,s.lanes,s.direct);
}

void finish(State& s,bool keep) {
  unsigned const n=s.params.num_media;
  if(!n || n>studio::media || !s.data || !s.hits)
    throw std::runtime_error("Missing charged action counters");
  std::vector<Count> v(counter_slots(n));
  cuda_check(cudaDeviceSynchronize());
  if(s.grouped) std::cout<<"inverse_poisson="<<int(s.direct)<<'\n';
  lattice_lanes::finish(s.lanes,keep);
  cuda_check(cudaMemcpy(v.data(),s.hits,v.size()*sizeof(Count),cudaMemcpyDeviceToHost));
  if (keep) cuda_check(cudaMemset(s.hits,0,v.size()*sizeof(Count)));
  else {
    cuda_check(cudaFree(s.data));
    cuda_check(cudaFree(s.hits));
    s.data=nullptr;
    s.hits=nullptr;
  }
  std::ofstream out("urban-actions.csv");
  out<<"medium,positive,calls,sampled,cont_exc,cont_ion,tail,clamped,boundary,error,"
       "subcut,boundary_carry_MeV,subcut_carry_MeV\n"<<std::setprecision(17);
  unsigned long long active=0,failed=0;
  for(unsigned j=0;j<2*n;++j) {
    Count c{};
    for(unsigned i=0;i<shards;++i) {
      auto const& a=v[j*shards+i];
      c.calls+=a.calls;
      c.active+=a.active;
      c.exc+=a.exc;
      c.ion+=a.ion;
      c.tail+=a.tail;
      c.clamped+=a.clamped;
      c.boundary+=a.boundary;
      c.subcut+=a.subcut;
      c.boundary_carry_mev+=a.boundary_carry_mev;
      c.subcut_carry_mev+=a.subcut_carry_mev;
      c.error+=a.error;
    }
    out<<j/2<<','<<j%2<<','<<c.calls<<','<<c.active<<','<<c.exc<<','<<c.ion<<','<<c.tail
       <<','<<c.clamped<<','<<c.boundary<<','<<c.error<<','<<c.subcut
       <<','<<c.boundary_carry_mev<<','<<c.subcut_carry_mev<<'\n';
    failed+=c.error;
    active+=c.active;
    if (c.active>c.calls || c.exc>c.active || c.ion>c.active || c.tail>c.active ||
        c.boundary+c.clamped+c.subcut>c.calls || (n==2 && j==2 && !c.active) ||
        !(c.boundary_carry_mev>=0 && c.subcut_carry_mev>=0) ||
        !std::isfinite(c.boundary_carry_mev+c.subcut_carry_mev) ||
        (c.boundary>0)!=(c.boundary_carry_mev>0) ||
        (c.subcut>0)!=(c.subcut_carry_mev>0)) ++failed;
  }
  out.close();
  std::cout<<"urban_samples="<<active<<" invalid="<<failed<<std::endl;
  if(!out || !active || failed) throw std::runtime_error("Charged fluctuation audit failed");
}
void replay(Params const& p,Case const* in,Answer* out,unsigned n) {
  UrbanBuffer<Params> d(1); UrbanBuffer<Case> x(n); UrbanBuffer<Answer> y(n);
  cuda_check(cudaMemcpy(d.data,&p,sizeof(Params),cudaMemcpyHostToDevice));
  cuda_check(cudaMemcpy(x.data,in,sizeof(Case)*n,cudaMemcpyHostToDevice));
  run_cases<<<(n+127)/128,128>>>(d.data,x.data,y.data,n);
  cuda_check(cudaGetLastError());
  cuda_check(cudaMemcpy(out,y.data,sizeof(Answer)*n,cudaMemcpyDeviceToHost));
}
void check_quantiles(Params const& p,double const* in,double* out,unsigned n) {
  UrbanBuffer<Params> d(1);UrbanBuffer<double> x(n),y(n);
  cuda_check(cudaMemcpy(d.data,&p,sizeof(Params),cudaMemcpyHostToDevice));
  cuda_check(cudaMemcpy(x.data,in,sizeof(double)*n,cudaMemcpyHostToDevice));
  run_normals<<<(n+127)/128,128>>>(d.data,x.data,y.data,n);
  cuda_check(cudaGetLastError());
  cuda_check(cudaMemcpy(out,y.data,sizeof(double)*n,cudaMemcpyDeviceToHost));
}
}
