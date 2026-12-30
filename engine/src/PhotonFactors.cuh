// This file is included once, inside namespace lattice_gamma in gamma_action.cu.
// The factorial path never runs for a normal user request. Keep the unchanged
// native selector for the native condition and use PhotonStep for the port.
struct FactorSlot {
  double energy,native_xs;
  unsigned medium,waiting;
};
struct FactorAudit {
  unsigned long long pre,overridden,collisions,restored,ported,observed,actual[4];
};

namespace gpu {
struct FactorIds { ActionId model[4]; };

template<int Stage>
struct FactorStep {
  ParticleId gamma;
  Counts* bins;
  FactorAudit* checks;
  FactorSlot* slots;
  Tables const* tables;
  FactorIds ids;
  unsigned mask;

  CELER_FUNCTION void operator()(CoreTrackView const& t) const {
#if CELER_DEVICE_COMPILE
    auto slot=t.track_slot_id().unchecked_get();
    auto& saved=slots[slot];
    auto sim=t.sim();
    if constexpr(Stage==0) {
      saved.waiting=0;
    }
    if (sim.status()!=TrackStatus::alive || t.particle().particle_id()!=gamma) return;
    auto phys=t.physics();
    auto step=t.physics_step();
    auto action=sim.post_step_action();
    auto discrete=phys.scalars().discrete_action();
    if constexpr(Stage==1) {
      if (action!=discrete) return;
    }
    if constexpr(Stage==2) {
      if (!saved.waiting) return;
    }
    unsigned bin=slot&(shards-1);
    auto& cnt=bins[bin];
    unsigned mat=t.material().material_id().unchecked_get();
    double e=t.particle().energy().value();
    if (mat>=2 || !Tables::inside(e)) {
      atomicAdd(&cnt.error,1ULL);
      return;
    }
    unsigned m=tables->map[mat];
    auto& audit=checks[m*shards+bin];
    if constexpr(Stage==0) {
      double xs=step.macro_xs();
      if (action!=discrete || !(xs>0 && isfinite(xs))) {
        atomicAdd(&cnt.error,1ULL); return;
      }
      saved={e,xs,m,0};
      atomicAdd(&audit.pre,1ULL);
      if (mask&1u) {
        // Neither the native nor the overridden selector needs rewritten
        // partials. The native selector only sees its own total and partials.
        PhotonStep<true> apply{tables,bins,gamma,ActionId{},ActionId{},omit_partial,nullptr};
        apply(t);
        atomicAdd(&audit.overridden,1ULL);
      } else {
        atomicAdd(&cnt.covered[m],1ULL);
      }
      return;
    }
    if (saved.energy!=e || saved.medium!=m) {atomicAdd(&cnt.error,1ULL);return;}
    if constexpr(Stage==1) {
      // Only a true discrete collision reaches this point. Boundary steps
      // retain the optical depth calculated with the actual flight total.
      atomicAdd(&audit.collisions,1ULL);
      saved.waiting=1;
      if (mask&2u) {
        PhotonStep<false> apply{tables,bins,gamma,ActionId{},ActionId{},0,nullptr};
        apply(t);
        atomicAdd(&audit.ported,1ULL);
      } else if (mask&1u) {
        step.macro_xs(saved.native_xs);
        atomicAdd(&audit.restored,1ULL);
      }
    } else if constexpr(Stage==2) {
      unsigned k=0;
      while(k<4 && action!=ids.model[k]) ++k;
      if (k==4 || phys.has_interaction_mfp()) {atomicAdd(&cnt.error,1ULL);return;}
      atomicAdd(&audit.observed,1ULL);
      atomicAdd(&audit.actual[k],1ULL);
      if (!(mask&2u)) atomicAdd(&cnt.choice[m][k],1ULL);
      saved.waiting=0;
    }
#endif
  }
};

template<int Stage>
class FactorAction final : public CoreStepActionInterface {
  ActionId id_;
  FactorStep<Stage> run_;
 public:
  FactorAction(ActionId id,State const& s,ParticleId gamma,FactorIds ids)
    : id_(id),run_{gamma,s.counts,s.factor_audit,s.factor_slots,s.gpu,ids,s.factor_model-1} {}
  ActionId action_id() const final {return id_;}
  std::string_view label() const final {
    return Stage==0?"g4-gamma-flight":Stage==1?"g4-gamma-choice":"g4-gamma-audit";
  }
  std::string_view description() const final {return "audit separate photon flight and reaction choices";}
  StepActionOrder order() const final {
    return Stage==0 ? StepActionOrder::user_pre :
           Stage==1 ? StepActionOrder::sort_along : StepActionOrder::sort_pre_post;
  }
  void step(CoreParams const&,CoreStateHost&) const final {
    throw std::runtime_error("Photon factors require one CUDA stream");
  }
  void step(CoreParams const& core,CoreStateDevice& state) const final {
    if (state.warming_up()) return;
    if (state.stream_id().get()!=0) throw std::runtime_error("Unexpected CUDA stream");
    auto apply=TrackExecutor{core.ptr<MemSpace::native>(),state.ptr(),FactorStep<Stage>{run_}};
    static ActionLauncher<decltype(apply)> const launch(*this);
    launch(state,apply);
    check(cudaGetLastError());
  }
};

void install_factors(State& s,CoreParams const& core,ParticleId gamma) {
  if (!s.factor_model || s.factor_model>4 || s.use_kn || s.use_pair || s.options)
    throw std::runtime_error("Unsupported photon factor setup");
  auto const& reg=core.action_reg();
  FactorIds ids{};
  char const* labels[]={"photoel-livermore","scat-klein-nishina","conv-bethe-heitler","scat-rayleigh"};
  for (unsigned k=0;k<4;++k) {
    ids.model[k]=reg->find_action(labels[k]);
    if (!ids.model[k]) throw std::runtime_error("Missing native photon model");
  }
  auto size=core.tracks_per_stream()*sizeof(FactorSlot);
  check(cudaMalloc(&s.factor_slots,size));
  check(cudaMemset(s.factor_slots,0,size));
  check(cudaMalloc(&s.factor_audit,2*shards*sizeof(FactorAudit)));
  check(cudaMemset(s.factor_audit,0,2*shards*sizeof(FactorAudit)));
  reg->insert(std::make_shared<FactorAction<0>>(reg->next_id(),s,gamma,ids));
  reg->insert(std::make_shared<FactorAction<1>>(reg->next_id(),s,gamma,ids));
  reg->insert(std::make_shared<FactorAction<2>>(reg->next_id(),s,gamma,ids));
}

void finish_factors(State& s,Counts const& sum) {
  std::vector<FactorAudit> rows(2*shards);
  check(cudaMemcpy(rows.data(),s.factor_audit,rows.size()*sizeof(FactorAudit),cudaMemcpyDeviceToHost));
  check(cudaFree(s.factor_slots));
  check(cudaFree(s.factor_audit));
  s.factor_slots=nullptr;
  s.factor_audit=nullptr;
  unsigned mask=s.factor_model-1;
  std::ofstream f("factors.csv");
  f<<"medium,mask,pre,overridden,collisions,restored,ported,observed,phot,compt,conv,rayl\n";
  for (unsigned m=0;m<2;++m) {
    FactorAudit a{};
    for (unsigned j=0;j<shards;++j) {
      auto const& q=rows[m*shards+j];
      a.pre+=q.pre;
      a.overridden+=q.overridden;
      a.collisions+=q.collisions;
      a.restored+=q.restored;
      a.ported+=q.ported;
      a.observed+=q.observed;
      for (unsigned k=0;k<4;++k) a.actual[k]+=q.actual[k];
    }
    if (!a.pre || a.pre!=sum.covered[m] || sum.original[m] ||
        a.overridden!=((mask&1)?a.pre:0) || a.collisions!=a.observed ||
        a.restored!=(mask==1?a.collisions:0) || a.ported!=((mask&2)?a.collisions:0))
      throw std::runtime_error("Invalid photon factor counters");
    f<<m<<','<<mask<<','<<a.pre<<','<<a.overridden<<','<<a.collisions<<','<<a.restored
     <<','<<a.ported<<','<<a.observed;
    unsigned long long total=0;
    for (unsigned k=0;k<4;++k) {
      if (a.actual[k]!=sum.choice[m][k]) throw std::runtime_error("Wrong discrete action selected");
      total+=a.actual[k];
      f<<','<<a.actual[k];
    }
    if (total!=a.observed) throw std::runtime_error("Wrong collision count");
    f<<'\n';
  }
  f.close();
  if (!f) throw std::runtime_error("Cannot write photon classification");
}
} // namespace gpu
