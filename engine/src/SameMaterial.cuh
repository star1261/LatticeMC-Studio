#pragma once
// Included in lattice_gamma::gpu. Native CT and the historical walk path.
// A material byte identifies the exact material/cuts row, including density.
// Only uncollided, uncharged travel within that row can be collapsed.
namespace same_material {
#include "FaceSeparation.hh"
struct Tally { unsigned long long steps,runs,interfaces,checked,soft,hits; };
__device__ Tally totals[shards];
__device__ unsigned long long errors[6];
inline void clear() {
  Tally zero[shards]={};
  unsigned long long none[6]={};
  if (cudaMemcpyToSymbol(totals,zero,sizeof(zero))!=cudaSuccess ||
      cudaMemcpyToSymbol(errors,none,sizeof(none))!=cudaSuccess)
    throw std::runtime_error("Cannot reset homogeneous travel counters");
}
inline void report(bool hybrid=false) {
  Tally data[shards],sum{};
  unsigned long long failures[6]={};
  if (cudaMemcpyFromSymbol(data,totals,sizeof(data))!=cudaSuccess ||
      cudaMemcpyFromSymbol(failures,errors,sizeof(failures))!=cudaSuccess)
    throw std::runtime_error("Cannot read homogeneous travel counters");
  for (auto const& x:data) {
    sum.steps+=x.steps;
    sum.runs+=x.runs;
    sum.interfaces+=x.interfaces;
    sum.checked+=x.checked;
    sum.soft+=x.soft;
    sum.hits+=x.hits;
  }
  std::cout<<"same_medium_steps="<<sum.steps<<" runs="<<sum.runs
           <<" interfaces="<<sum.interfaces<<" checked="<<sum.checked<<std::endl;
  if (hybrid) {
    std::cout<<"hybrid_soft="<<sum.soft<<" soft_hits="<<sum.hits<<std::endl;
    if (sum.hits>sum.soft || sum.runs>sum.soft)
      throw std::runtime_error("Invalid hybrid step counts");
  }
  for (unsigned i=0;i<6;++i) if (failures[i])
    std::cout<<"walk_error="<<i<<" count="<<failures[i]<<std::endl;
  // A valid CT can have no consecutive voxels in the same material.
  if ((!hybrid && !sum.runs && !std::getenv("LAB_CT_ACCEL")) || sum.runs>sum.steps)
    throw std::runtime_error("Missing homogeneous travel evidence");
}
#if CELER_DEVICE_COMPILE
__device__ inline bool reject(unsigned category) {
  atomicAdd(&errors[category],1ULL);
  return false;
}
template<bool Verify,bool NeutralArithmetic=false,bool ReusePlanes=false>
__device__ inline bool advance(CoreTrackView const& track,FlightExtra extra,
                               unsigned slot,unsigned m,Prob const& p,GroupPlanes const* planes=nullptr) {
  using Nav=celeritas::detail::StudioCtNav;
  auto geo=track.geometry();
  if (!geo.studio_ct_exact()) return reject(0);
  Nav nav{geo};
  if (!nav.generic) return reject(0);
  Real3 x=geo.pos(),d=geo.dir();
  auto loc=nav.locate(x,d);
  if (loc.root!=Nav::Local{1}) return true;
  if (static_cast<unsigned long long>(nav.dim(0))*nav.dim(1)*nav.dim(2)!=extra.cells)
    return reject(0);
  unsigned cell=loc.cell.unchecked_get();
  // Coordinates exactly on an ambiguous face stay on the normal path.
  if (extra.labels[cell]!=m) return true;
  int ijk[3]={nav.index_new(0),nav.index_new(1),nav.index_new(2)};
  int stride[3]={nav.dim(1)*nav.dim(2),nav.dim(2),1};
  if (unsigned(ijk[0]*stride[0]+ijk[1]*stride[1]+ijk[2])!=cell) return true;
  auto sim=track.sim();
  auto physics=track.physics();
  const double mm=units::millimeter.value();
  const double mu=p.mu/mm;
  double tau=physics.interaction_mfp();
  auto& cnt=totals[slot%shards];
  unsigned n=0;
  // In the grouped low-energy path the forward distances were computed
  // from the unmodified navigator planes. A nonwinning forward plane is
  // at least as far as second. All previous planes are behind us as long
  // as we started on the correct side and kept moving monotonically.
  // The old ambiguity check remains in force if either condition fails.
  // Other scheduling modes and validation replays keep their old code.
  constexpr bool certify=ReusePlanes && NeutralArithmetic && !Verify;
  FaceSeparation faces;
  if constexpr (certify) {
    for (int a=0;a<3;++a) {
      double prev=nav.edge(a,ijk[a]+int(d[a]<0.));
      faces.initial(nav.world_[a],prev,x[a],d[a]);
    }
  }
  // Leave the actual collision, interfaces, exterior, ties and step limit
  // to the standard navigator. Never sample another random number here.
  while (n<24 && sim.num_steps()+1<sim.max_steps()) {
    double limit=p.length_mm(tau)*mm;
    int axis=-1;
    double dist=limit,second=limit,plane=0.;
    for (int a=0;a<3;++a) {
      if (d[a]==0.) continue;
      int k=ijk[a]+int(d[a]>0.);
      double edge=(ReusePlanes && nav.dim(a)<=GroupPlanes::limit && k>=0 && k<=nav.dim(a))
                     ? planes->edge[a][k] : nav.edge(a,k);
      double s=(edge-x[a])/d[a];
      if constexpr (certify) faces.forward(s);
      if (s>0. && s<dist) {
        second=dist;
        dist=s;
        axis=a;
        plane=edge;
      } else if (s>0. && s<second) second=s;
    }
    if (axis<0 || second-dist<=1.e-10 || dist<=1.e-10) break;
    int sign=d[axis]>0. ? 1 : -1;
    int index=ijk[axis]+sign;
    if (index<0 || index>=nav.dim(axis)) break;
    unsigned next=unsigned(int(cell)+sign*stride[axis]);
    if (extra.labels[next]!=m) {
      if constexpr (Verify) atomicAdd(&cnt.interfaces,1ULL);
      break;
    }
    double remaining=__fma_rn(-dist,mu,tau);
    if (!(remaining>0. && remaining<tau)) break;
    Real3 q;
    bool near=false;
    for (int a=0;a<3;++a) {
      // Neutral propagation executes in Celeritas with contraction on.
      // Match that update without changing the photon table arithmetic.
      // Historical walk runs retain the original separate multiply/add.
      q[a]=a==axis ? plane : NeutralArithmetic ? __fma_rn(dist,d[a],x[a])
                                               : x[a]+dist*d[a];
      if (a!=axis && d[a]!=0. &&
          (!certify || !faces.separated(dist,Nav::roundoff))) {
        int k=nav.nearby_plane(a,q[a]);
        double u=(ReusePlanes && nav.dim(a)<=GroupPlanes::limit && k>=0 && k<=nav.dim(a))
                   ? planes->edge[a][k] : nav.edge(a,k);
        if (fabs((u-x[a])/d[a]-dist)<=Nav::roundoff*(2*nav.world_[a]+dist)) near=true;
      }
    }
    if (near) break;
    if constexpr (Verify) {
      // Replay the unshortened geometry one face at a time. Compare the
      // cell, full physics material, and the implied collision coordinates.
      auto step=nav.next(limit);
      if (!step.boundary || step.distance!=dist) return reject(1);
      nav.move_to_boundary();
      geo.cross_boundary();
      if (geo.failed() || geo.is_outside() ||
          track.geo_material().material_id(geo.impl_volume_id())!=track.material().material_id())
        return reject(2);
      auto actual=nav.locate(geo.pos(),d);
      if (actual.root!=Nav::Local{1} || actual.cell.unchecked_get()!=next) return reject(2);
      for (int a=0;a<3;++a) {
        // This inline navigator is compiled with --fmad=false. Check
        // its split update independently, then replay the neutral kernel
        // coordinates from its measured step for the next crossing.
        double split=a==axis ? plane : __dadd_rn(x[a],__dmul_rn(step.distance,d[a]));
        double expected=NeutralArithmetic && a!=axis
                         ? __fma_rn(step.distance,d[a],x[a]) : split;
        if (geo.pos()[a]!=split || q[a]!=expected) return reject(3);
        double before=x[a]+limit*d[a];
        double after=q[a]+p.length_mm(remaining)*mm*d[a];
        if (!(fabs(before-after)<=1.e-10+1.e-13*limit)) return reject(4);
      }
      if constexpr (NeutralArithmetic) {
        nav.place(q,d);
        auto moved=nav.locate(geo.pos(),d);
        if (moved.root!=Nav::Local{1} || moved.cell.unchecked_get()!=next ||
            track.geo_material().material_id(geo.impl_volume_id())!=track.material().material_id())
          return reject(2);
      }
    }
    tau=remaining;
    cell=next;
    ijk[axis]=index;
    x=q;
    sim.increment_num_steps();
    sim.add_time(dist/native_value_from(track.particle().speed()));
    ++n;
  }
  if (n) {
    auto dest=nav.locate(x,d);
    if (dest.root!=Nav::Local{1} || dest.cell.unchecked_get()!=cell) return reject(5);
    nav.place(x,d);
    if (track.geo_material().material_id(geo.impl_volume_id())!=track.material().material_id())
      return reject(5);
    physics.interaction_mfp(tau);
    atomicAdd(&cnt.steps,static_cast<unsigned long long>(n));
    atomicAdd(&cnt.runs,1ULL);
    if constexpr (Verify) atomicAdd(&cnt.checked,static_cast<unsigned long long>(n));
  }
  return true;
}
#endif
} // namespace same_material
