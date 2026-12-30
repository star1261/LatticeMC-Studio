// Included inside lattice_gamma::gpu. Low-energy grouped flight on the native CT grid.
// Consume a *single* optical depth across heterogeneous media. No RNG calls,
// density scaling, energy binning or step across a possible interaction.
// Small integration tiles bound divergence; a tile hand-off is a real native
// face or collision, not a redraw. The native navigator owns degeneracies.
namespace optical {
// Verification builds replay every accepted face through the native navigator.
// The desktop archive accepts only telemetry from the normal instantiation.
inline constexpr bool verify=false;
inline constexpr unsigned MaxFaces=48, MaxChanges=8;
static_assert(MaxChanges>0 && MaxChanges<=MaxFaces);
struct Counts {
  unsigned long long faces,changes,paths,changed_paths,audited,tiles,failures;
};
__device__ Counts sum[shards];
inline void reset() {
  Counts blank[shards]{};
  if (cudaMemcpyToSymbol(sum,blank,sizeof(blank))!=cudaSuccess)
    throw std::runtime_error("optical flight reset failed");
}
inline void report() {
  Counts all[shards],c{};
  if (cudaMemcpyFromSymbol(all,sum,sizeof(all))!=cudaSuccess)
    throw std::runtime_error("optical flight tally failed");
  for(auto const& s:all) {
    c.faces+=s.faces; c.changes+=s.changes; c.paths+=s.paths;
    c.changed_paths+=s.changed_paths; c.audited+=s.audited;
    c.tiles+=s.tiles; c.failures+=s.failures;
  }
  std::cout<<"optical_integral=1 faces="<<c.faces<<" changes="<<c.changes
           <<" paths="<<c.paths<<" changed_paths="<<c.changed_paths
           <<" audited="<<c.audited<<" full_tiles="<<c.tiles
           <<" errors="<<c.failures<<std::endl;
  if (c.failures || c.changes>c.faces || c.changed_paths>c.paths ||
      c.changed_paths>c.changes || c.paths>c.faces || c.tiles>c.paths ||
      c.faces<c.paths+(MaxFaces-1)*c.tiles ||
      c.faces>(MaxFaces-1)*c.paths+c.tiles || c.changes>MaxChanges*c.changed_paths ||
      c.audited!=(verify ? c.faces:0))
    throw std::runtime_error("optical flight integrity error");
}

#if CELER_DEVICE_COMPILE
__device__ inline bool fault(Counts& counts,unsigned category) {
  atomicOr(&counts.failures,1ULL<<category);
  return false;
}

template<bool Check>
__device__ inline bool integrate(CoreTrackView const& track,FlightExtra const& extra,
                                GroupPlanes const* planes,Tables const* tables,
                                unsigned slot,double energy,unsigned& m,Prob& p,bool& reused) {
  using Nav=celeritas::detail::StudioCtNav;
  auto geo=track.geometry();
  auto& work=sum[slot%shards];
  if (!geo.studio_ct_exact() || !planes || !extra.labels || !(energy<delta_min_mev))
    return fault(work,0);
  Nav nav{geo};
  Real3 x=geo.pos(),d=geo.dir();
  auto start=nav.locate(x,d);
  if (start.root!=Nav::Local{1}) return true;
  if (!nav.generic || static_cast<unsigned long long>(nav.dim(0))*nav.dim(1)*nav.dim(2)!=extra.cells)
    return fault(work,1);
  unsigned cell=start.cell.unchecked_get();
  if (cell>=extra.cells || m>=tables->count) return fault(work,2);
  // Re-entrant and tangent states use the native pre-volume convention.
  if (extra.labels[cell]!=m) return true;
  int ijk[3]={nav.index_new(0),nav.index_new(1),nav.index_new(2)};
  int stride[3]={nav.dim(1)*nav.dim(2),nav.dim(2),1};
  if (unsigned(ijk[0]*stride[0]+ijk[1]*stride[1]+ijk[2])!=cell) return true;
  auto sim=track.sim();
  auto phys=track.physics();
  double tau=phys.interaction_mfp();
  double const mm=units::millimeter.value();
  // Directions and energy don't change until a real interaction.
  // Pin the first attenuation coefficient and remember a second row.
  // Only the terminal material requires a complete scattering CDF.
  unsigned origin=m, alternate=tables->count;
  double other=0.,attenuation=p.mu;
  double mu=attenuation/mm;
  unsigned faces=0,changes=0;
  same_material::FaceSeparation bounds;
  for (int a=0;a<3;++a)
    bounds.initial(nav.world_[a],nav.edge(a,ijk[a]+int(d[a]<0.)),x[a],d[a]);
  // The native track step counter also includes transparent cell crossings.
  // Reserve the last step, the external surface and the interaction itself.
  while (faces<MaxFaces && sim.num_steps()+1<sim.max_steps()) {
    double first=tau*(1./attenuation)*mm;
    double second=first,plane=0.;
    int axis=-1;
    for (int a=0;a<3;++a) {
      if (d[a]==0.) continue;
      int k=ijk[a]+int(d[a]>0.);
      double edge=nav.dim(a)<=GroupPlanes::limit ? planes->edge[a][k] : nav.edge(a,k);
      double s=(edge-x[a])/d[a];
      bounds.forward(s);
      if (s>0. && s<first) {
        second=first;
        first=s; axis=a; plane=edge;
      } else if (s>0. && s<second) second=s;
    }
    // Reject ties, including incident corners and near-coincident energy limits.
    if (axis<0 || first<=1.e-10 || second-first<=1.e-10 ||
        !bounds.separated(first,Nav::roundoff)) break;
    int sign=d[axis]>0. ? 1 : -1;
    int new_index=ijk[axis]+sign;
    if (new_index<0 || new_index>=nav.dim(axis)) break;
    unsigned next=cell+static_cast<unsigned>(sign*stride[axis]);
    if (next>=extra.cells) return fault(work,3);
    unsigned label=extra.labels[next];
    if (label>=tables->count) return fault(work,4);
    if (label!=m && changes>=MaxChanges) break;
    // Match the neutral Celeritas primitive (its TU allows contraction).
    double remaining=__fma_rn(-first,mu,tau);
    if (!(remaining>0. && remaining<tau)) break;
    Real3 q;
    for (int a=0;a<3;++a) q[a]=a==axis?plane:__fma_rn(first,d[a],x[a]);
    if constexpr (Check) {
      auto ref=tables->lookup(m,energy);
      if (!same_bits(ref.mu,attenuation) || !same_bits(remaining,__fma_rn(-first,ref.mu/mm,tau)))
        return fault(work,5);
      auto step=nav.next(ref.length_mm(tau)*mm);
      if (!step.boundary || step.distance!=first) return fault(work,6);
      // Native navigator here was built with contraction off. Replay the
      // non-contracted move, then restore the contracted live neutral result.
      nav.move_to_boundary();
      geo.cross_boundary();
      if (geo.failed() || geo.is_outside()) return fault(work,7);
      for (int a=0;a<3;++a) {
        double split=a==axis ? plane : __dadd_rn(x[a],__dmul_rn(step.distance,d[a]));
        if (geo.pos()[a]!=split) return fault(work,8);
      }
      auto moved=nav.locate(geo.pos(),d);
      if (moved.root!=Nav::Local{1} || moved.cell.unchecked_get()!=next) return fault(work,9);
      auto mid=track.geo_material().material_id(geo.impl_volume_id());
      if (!mid || mid.unchecked_get()>=tables->count || tables->map[mid.unchecked_get()]!=label)
        return fault(work,10);
      nav.place(q,d);
      auto contracted=nav.locate(q,d);
      if (contracted.root!=Nav::Local{1} || contracted.cell.unchecked_get()!=next ||
          track.geo_material().material_id(geo.impl_volume_id())!=mid) return fault(work,11);
    }
    // Material transitions are virtual in the global step schedule only.
    // The next segment always starts with the true attenuation for its row.
    if (label!=m) {
      ++changes;
      m=label;
      if (m==origin) attenuation=p.mu;
      else if (m==alternate) attenuation=other;
      else {
        // Exact Geant4 atom sum in the original order. The compiler
        // eliminates the unused Rayleigh and interaction probabilities.
        other=tables->medium[m].soft.compute(energy).mu;
        if (!(other>0. && isfinite(other))) return fault(work,12);
        alternate=m;
        attenuation=other;
      }
      mu=attenuation/mm;
    }
    ++faces;
    sim.add_time(first/native_value_from(track.particle().speed()));
    sim.increment_num_steps();
    tau=remaining;
    x=q;
    cell=next;
    ijk[axis]=new_index;
  }
  if (faces) {
    auto dest=nav.locate(x,d);
    if (dest.root!=Nav::Local{1} || dest.cell.unchecked_get()!=cell) return fault(work,13);
    nav.place(x,d);
    auto mid=track.geo_material().material_id(geo.impl_volume_id());
    if (!mid || mid.unchecked_get()>=tables->count || tables->map[mid.unchecked_get()]!=m)
      return fault(work,14);
    if (m!=origin) {
      p=tables->medium[m].soft.compute(energy);
      if (!same_bits(attenuation,p.mu) || !(p.is_soft() && p.cdf1>=0. &&
           p.cdf1<=p.cdf2 && p.cdf2<=1.)) return fault(work,17);
      track.material()={mid};
      reused=false;
    }
    else if (mid!=track.material().material_id()) return fault(work,15);
    phys.interaction_mfp(tau);
    atomicAdd(&work.faces,static_cast<unsigned long long>(faces));
    atomicAdd(&work.paths,1ULL);
    if (changes) {
      atomicAdd(&work.changes,static_cast<unsigned long long>(changes));
      atomicAdd(&work.changed_paths,1ULL);
    }
    if (faces==MaxFaces) atomicAdd(&work.tiles,1ULL);
    if constexpr (Check) {
      if (!same_prob(p,tables->lookup(m,energy))) return fault(work,16);
      atomicAdd(&work.audited,static_cast<unsigned long long>(faces));
    }
  }
  return true;
}
#endif
} // namespace optical
