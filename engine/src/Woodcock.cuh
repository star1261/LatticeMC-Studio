#pragma once
// Included by gamma_action.cu inside lattice_gamma::gpu. Distances use cm.
// The standard flight specialization contains no call to the delta tracker.
namespace woodcock {
inline bool enabled() {
  auto p=std::getenv("LAB_WOODCOCK");
  if (!p || std::string_view(p)=="0") return false;
  if (std::string_view(p)=="1") return true;
  throw std::runtime_error("Unknown photon flight mode");
}

__device__ unsigned long long counts[shards][3];
inline void reset() {
  unsigned long long zero[shards][3]={};
  if (cudaMemcpyToSymbol(counts,zero,sizeof(zero))!=cudaSuccess)
    throw std::runtime_error("Woodcock counter reset failed");
}
inline void report(bool hybrid=false) {
  if (!enabled()) {
    std::cout<<"flight_mode=standard"<<std::endl;
    return;
  }
  unsigned long long rows[shards][3],total[3]={};
  if (cudaMemcpyFromSymbol(rows,counts,sizeof(rows))!=cudaSuccess)
    throw std::runtime_error("Woodcock counter readback failed");
  for(auto& row:rows) for(int i=0;i<3;++i) total[i]+=row[i];
  std::cout<<"flight_mode="<<(hybrid?"hybrid":"woodcock")<<" wood_real="<<total[0]<<" wood_exit="<<total[1]
           <<" wood_null="<<total[2]<<std::endl;
  if (!hybrid && !total[0]) throw std::runtime_error("No Woodcock collisions observed");
}

#if CELER_DEVICE_COMPILE
// Same exact energy and interpolation for every active material. Share the
// interval search, then scan contiguous rows of the original coefficients.
template<unsigned N>
__device__ inline double bound(FlightBand<N> const& band,Segment at,
                               Tables const* t,double e,double mm,bool verify) {
  double result=0.;
  for (unsigned j=0;j<t->count;++j) {
    double value=band.value(band.mu,at,j);
    if (!(value>0. && isfinite(value)) ||
        (verify && !same_bits(value,t->lookup(j,e).mu))) return -1.;
    result=fmax(result,value/mm);
  }
  return result;
}
// Carry the original optical depth into the first flight. Virtual events
// consume the same random numbers in the packed and hybrid implementations.
template<bool Packed,bool Hybrid=false,bool Gather=false>
__device__ inline bool advance(CoreTrackView const& track, Tables const* tables,
                               double e, unsigned slot, unsigned& m,FlightExtra extra,
                               Prob* selected=nullptr) {
  static_assert(!Hybrid || Packed);
  auto sim=track.sim();
  auto particle=track.particle();
  auto physics=track.physics();
  auto geo=track.geometry();
  if (!geo.studio_ct_exact()) return false;
  if (e>=delta_min_mev) {
    using Nav=celeritas::detail::StudioCtNav;
    Nav nav{geo};
    Real3 x=geo.pos(), d=geo.dir();
    auto initial=nav.locate(x,d);
    if (initial.root==Nav::Local{1}) {
      if constexpr (Hybrid) {
        if (!nav.generic || !extra.labels || !extra.hybrid || !selected ||
            static_cast<unsigned long long>(nav.dim(0))*nav.dim(1)*nav.dim(2)!=extra.cells)
          return false;
      }
      double end=1.e30;
      for(int a=0;a<3;++a)
        if(d[a]!=0.) end=fmin(end,((d[a]>0.?nav.half(a):-nav.half(a))-x[a])/d[a]);
      const double mm=units::millimeter.value();
      double major=0.;
      Segment at{};
      bool upper=e>=tables->pair_threshold;
      if constexpr (Packed) {
        auto const& band=*extra.packed;
        at=upper ? band.high.locate(e) : band.low.locate(e);
        if constexpr (Hybrid) {
          auto const& rows=*extra.hybrid;
          major=(upper ? rows.high.maximum(band.high,at,tables->count)
                       : rows.low.maximum(band.low,at,tables->count))/mm;
        }
        if (!Hybrid || extra.verify) {
          double full=upper ? bound(band.high,at,tables,e,mm,extra.verify)
                            : bound(band.low,at,tables,e,mm,extra.verify);
          if constexpr (Hybrid) { if (!same_bits(major,full)) return false; }
          else major=full;
        }
        if (!(major>0. && isfinite(major))) return false;
      } else {
        for(unsigned j=0;j<tables->count;++j) {
          double v=tables->lookup(j,e).mu/mm;
          if (!(v>0. && isfinite(v))) return false;
          major=fmax(major,v);
        }
      }
      auto rng=track.rng();
      double tau=physics.interaction_mfp(), t=0.;
      unsigned nulls=0;
      unsigned last=tables->count;
      double last_mu=0.;
      // Grouped hybrid only. Finish each lane's null proposals before
      // entering the much larger chord / placement / material block.
      unsigned flight_mask=0;
      if constexpr (Gather) {
        static_assert(Hybrid);
        if (extra.verify) return false; // grouped setup already rejects this
        flight_mask=__activemask();
      }
      for(;;) {
        double left,target;
        bool escape,accept;
        Real3 q;
        unsigned cell;
        bool valid=true;
        do {
          left=(end-t)*major;
          escape=tau>=left;
          target=escape?end:t+tau/major;
          if (!(target>t && isfinite(target)) || nulls>100000) { valid=false; break; }
          for(int a=0;a<3;++a) q[a]=x[a]+target*d[a];
          accept=true;
          cell=0;
          if constexpr (Hybrid) {
            // Only read the verified native material byte for a proposal.
            // No ORANGE track writes for a null collision. The energy is
            // constant throughout this loop, so repeated rows reuse mu.
            if (!escape) {
              auto loc=nav.locate(q,d);
              if (loc.root!=Nav::Local{1}) { valid=false; break; }
              cell=loc.cell.unchecked_get();
              if (cell>=extra.cells) { valid=false; break; }
              unsigned label=extra.labels[cell];
              if (label>=tables->count) { valid=false; break; }
              if (last!=label) {
                auto const& b=*extra.packed;
                last_mu=(upper ? b.high.value(b.high.mu,at,label)
                               : b.low.value(b.low.mu,at,label))/mm;
                if (!(last_mu>0. && last_mu<=major)) { valid=false; break; }
                last=label;
              }
              accept=last_mu==major || generate_canonical(rng)*major<last_mu;
            }
          }
          if constexpr (Gather) {
            if (accept) break;
            ++nulls;
            t=target;
            do {tau=-log(generate_canonical(rng));} while(!(tau>0. && isfinite(tau)));
          }
        } while (Gather);
        // No participating lane returns early on a bad proposal.
        if constexpr (Gather) __syncwarp(flight_mask);
        if (!valid) return false;
        if (accept || extra.verify) {
          // Let the standard linear step cover the last half voxel chord.
          // Verification deliberately replays even rejected proposals.
          double chord=target;
          for(int a=0;a<3;++a) {
            if (d[a]==0.) continue;
            int k=nav.nearby_plane(a,q[a]);
            if(d[a]>0. ? q[a]<=nav.edge(a,k) : q[a]>=nav.edge(a,k))
              k+=d[a]>0.?-1:1;
            if(escape && (k>=nav.dim(a) || k<=0) && fabs(q[a])>=nav.half(a)-1.e-12)
              k=q[a]>0.?nav.dim(a)-1:1;
            chord=fmin(chord,(q[a]-nav.edge(a,k))/d[a]);
          }
          double skip=target-.5*chord;
          Real3 anchor;
          for(int a=0;a<3;++a) anchor[a]=x[a]+skip*d[a];
          auto loc=nav.locate(anchor,d);
          if (!(chord>0. && skip<target) || loc.root!=Nav::Local{1}) return false;
          if constexpr (Hybrid) {
            if (!escape && loc.cell.unchecked_get()!=cell) return false;
          } else if (!escape && loc.cell!=nav.locate(q,d).cell) return false;
          nav.place(anchor,d);
          auto mid=track.geo_material().material_id(geo.impl_volume_id());
          auto mi=mid.unchecked_get();
          if(mi>=tables->count || tables->map[mi]>=tables->count) return false;
          m=tables->map[mi];
          double mu;
          if constexpr (Hybrid) {
            auto const& b=*extra.packed;
            auto id=loc.cell.unchecked_get();
            if (id>=extra.cells || m!=extra.labels[id]) return false;
            *selected=upper ? b.high.lookup(at,m,true) : b.low.lookup(at,m,false);
            mu=selected->mu/mm;
            if ((!escape && !same_bits(mu,last_mu)) ||
                (extra.verify && !same_prob(*selected,tables->lookup(m,e)))) return false;
          } else if constexpr (Packed) {
            auto const& band=*extra.packed;
            mu=(upper ? band.high.value(band.high.mu,at,m)
                      : band.low.value(band.low.mu,at,m))/mm;
            if (extra.verify && !same_bits(mu,tables->lookup(m,e).mu/mm)) return false;
          } else {
            mu=tables->lookup(m,e).mu/mm;
          }
          if (!(mu>0. && mu<=major)) return false;
          if constexpr (!Hybrid)
            accept=escape || mu==major || generate_canonical(rng)*major<mu;
          if (accept) {
            track.material()={mid};
            sim.add_time(skip/native_value_from(particle.speed()));
            // At exit the overshoot is an independent unit exponential.
            physics.interaction_mfp((target-skip)*mu+(escape?tau-left:0.));
            atomicAdd(&counts[slot%shards][escape?1:0],1ULL);
            if(nulls) atomicAdd(&counts[slot%shards][2],(unsigned long long)nulls);
            return true;
          }
        }
        if constexpr (Gather) return false; // every valid proposal completed
        ++nulls;
        t=target;
        do {tau=-log(generate_canonical(rng));} while(!(tau>0. && isfinite(tau)));
      }
    }
  }
  // Outside the CT the normal stepper still needs its original probabilities.
  if constexpr (Hybrid) *selected=tables->lookup(m,e);
  return true;
}
#endif
} // namespace woodcock
