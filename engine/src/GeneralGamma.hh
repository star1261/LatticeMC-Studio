#pragma once
// Import only the EM general-process bands used for MeV photon transport.
// Material slots follow StudioMedia, independent of Geant4 cuts-table order
// and Celeritas PhysMatId. Values use MeV, mm and inverse mm throughout.
#include "StudioMedia.hh"
#include "OpticalPolicy.hh"
#include <cmath>
#include <cstdint>
#include <cstring>
#include <memory>
#ifdef __CUDACC__
#  define LG_BOTH __host__ __device__
#else
#  define LG_BOTH
#endif

namespace celeritas { class CoreParams; }
namespace lattice_conv { struct Data; }
namespace lattice_gamma {
enum Process : unsigned { photoelectric, compton, pair_production, rayleigh };
struct Node {
  double mev, mu, cdf1, cdf2;
};
struct Prob {
  double mu,cdf1,cdf2;
  bool upper;
  double local_photo=-1.,ray=0.;
  LG_BOTH bool is_soft() const { return local_photo>=0; }
  LG_BOTH unsigned sample(double q) const {
    if (is_soft()) {
      double x=mu*q;
      if (x<=local_photo) return photoelectric;
      return x<(mu-local_photo)*ray+local_photo ? rayleigh : compton;
    }
    if (q<=cdf1) return upper ? pair_production : photoelectric;
    if (q<=cdf2) return compton;
    return upper ? photoelectric : rayleigh;
  }
  LG_BOTH double length_mm(double mfp) const { return mfp*(1./mu); }
};
template<int N>
struct Band {
  Node grid[N];
  double log_min, inv_width;
  LG_BOTH Prob lookup(double e,bool high) const {
    int j=int((log(e)-log_min)*inv_width);
    if (j<0) j=0;
    if (j>N-2) j=N-2;
    // Retain the original double-precision nodes including the two endpoints.
    if (j>0 && e<grid[j].mev) --j;
    if (j<N-2 && e>grid[j+1].mev) ++j;
    Node const& a=grid[j];
    Node const& b=grid[j+1];
    double f=(e-a.mev)/(b.mev-a.mev);
    return {a.mu+f*(b.mu-a.mu),a.cdf1+f*(b.cdf1-a.cdf1),
            a.cdf2+f*(b.cdf2-a.cdf2),high};
  }
};
// Low band. The two general-process vectors come from Geant4, including
// their spline curvature. The Livermore photoelectric term is evaluated per
// constituent with the actual Geant4 material number densities.
struct Point { double energy, value, second; };
template<unsigned Max>
struct Vector {
  unsigned n;
  Point data[Max];
  LG_BOTH double find(double e) const {
    if (e<=data[0].energy) return data[0].value;
    if (e>=data[n-1].energy) return data[n-1].value;
    unsigned i=0, j=n-1;
    while (j-i>1) {
      unsigned m=(i+j)>>1;
      if (data[m].energy<e) i=m;
      else j=m;
    }
    auto const& a=data[i];
    auto const& b=data[j];
    double width=b.energy-a.energy;
    double f=(e-a.energy)/width;
    double y=a.value+f*(b.value-a.value);
    if (a.second!=0 || b.second!=0) {
      double z=(2.-f)*a.second+(1.+f)*b.second;
      y+=f*(f-1.)*z*(width*width*(1./6.));
    }
    return y;
  }
};
struct Fit {
  double threshold;
  double c[6];
  LG_BOTH double evaluate(double x,double square,double cube) const {
    double fourth=square*square;
    return x*(c[0]+x*c[1]+square*c[2]+cube*c[3]+fourth*c[4]+(fourth*x)*c[5]);
  }
};
struct Atom {
  int z;
  double density, k_edge, binding;
  Fit low, high;
  // G4EMLOW 8.8 EPICS contains 1375 points below the potassium K edge.
  // Enforce capacities at import. Never truncate or rebin an element table.
  Vector<2048> below;
  Vector<1024> above;
  LG_BOTH double xs(double energy) const {
    double e=energy<binding ? binding : energy;
    double x=1./e, x2=x*x, x3=x2*x;
    if (e>=high.threshold) return high.evaluate(x,x2,x3);
    if (e>=low.threshold) return low.evaluate(x,x2,x3);
    return x3*(e>=k_edge ? above.find(e) : below.find(e));
  }
};
struct Soft {
  Vector<192> other,rayleigh_fraction;
  Atom atoms[studio::elements];
  unsigned n;
  LG_BOTH Prob compute(double e) const {
    double photo=0;
    for (unsigned j=0;j<n;++j) photo+=atoms[j].density*atoms[j].xs(e);
    double mu=other.find(e)+photo;
    double ray=rayleigh_fraction.find(e);
    return {mu,photo/mu,((mu-photo)*ray+photo)/mu,false,photo,ray};
  }
};
struct Material {
  Soft soft;
  Band<41> low;
  Band<51> high;
};
struct Tables {
  Material medium[studio::media];
  double pair_threshold;
  unsigned count; // number in this geometry, independent of static capacity
  unsigned map[studio::media]; // Celeritas PhysMatId -> Studio medium
  unsigned proc[4];  // Process -> Celeritas ParticleProcessId
  LG_BOTH static bool inside(double e) { return e>=0.0001 && e<=10.000000001; }
  LG_BOTH Prob lookup(unsigned m,double e) const {
    if (e<.15) return medium[m].soft.compute(e);
    return e<pair_threshold ? medium[m].low.lookup(e,false) : medium[m].high.lookup(e,true);
  }
};
struct Counts {
  unsigned long long covered[studio::media],original[studio::media],choice[studio::media][4],error;
  unsigned long long kn_calls,kn_electrons,kn_stopped,kn_below;
  unsigned long long converted[studio::media][studio::max_z+1];
  unsigned long long flight_refreshes;
};
constexpr unsigned shards=256;
struct Cached {
  double mev;
  unsigned medium;
  Prob value;
  LG_BOTH bool matches(unsigned m,double e) const {
    // Cleared device slots have mev=0. Only positive in-table energies
    // are eligible, and the medium is the mapped physics-table row.
    return medium==m && mev==e && Tables::inside(e);
  }
};
enum class FlightCache : unsigned { off, reuse, verify };

// The same table is immutable throughout a native session. Cache only its
// pure (medium, energy) result, never a path length, optical depth or draw.
// Compare fields individually in the audit build: Prob has padding bytes.
LG_BOTH inline bool same_bits(double a,double b) {
#if defined(__CUDA_ARCH__)
  return __double_as_longlong(a)==__double_as_longlong(b);
#else
  return std::memcmp(&a,&b,sizeof(double))==0;
#endif
}
LG_BOTH inline bool same_prob(Prob const& a,Prob const& b) {
  return same_bits(a.mu,b.mu) && same_bits(a.cdf1,b.cdf1) &&
         same_bits(a.cdf2,b.cdf2) && a.upper==b.upper &&
         same_bits(a.local_photo,b.local_photo) && same_bits(a.ray,b.ray);
}
template<FlightCache Mode>
LG_BOTH inline bool flight_probability(Tables const& tables,unsigned m,double e,
                                       Cached const& last,Prob& result,bool& reused) {
  static_assert(Mode==FlightCache::reuse || Mode==FlightCache::verify);
  reused=last.matches(m,e);
  if (!reused) {
    result=tables.lookup(m,e);
    return true;
  }
  result=last.value;
  if constexpr (Mode==FlightCache::verify)
    return same_prob(result,tables.lookup(m,e));
  return true;
}
enum Options : unsigned { cache_choice=1, defer_limit=2, reuse_model=4, omit_partial=8 };
struct FactorSlot;
struct FactorAudit;
struct GroupStorage;
struct FlightBands;
struct HybridBounds;
struct FlightExtra {
  FlightBands const* packed=nullptr;
  HybridBounds const* hybrid=nullptr;
  unsigned char const* labels=nullptr;
  unsigned long long cells=0;
  bool verify=false;
};
struct State {
  // Keep multi-MB elemental grids off the host thread stack. GPU kernels
  // receive only the pointer to their separate contiguous device copy.
  std::unique_ptr<Tables> tables;
  Tables* gpu=nullptr;
  Counts* counts=nullptr;
  unsigned options=0;
  Cached* cached=nullptr;
  FlightCache flight_cache=FlightCache::off;
  FlightExtra extra;
  std::shared_ptr<GroupStorage> grouped;
  studio::GridShape native_grid{0,0,0};
  OpticalPolicy optical{};
  bool use_kn=false;
  bool use_pair=false;
  lattice_conv::Data* conversion=nullptr;
  unsigned factor_model=0;
  FactorSlot* factor_slots=nullptr;
  FactorAudit* factor_audit=nullptr;
};
struct Trial {
  double mev,mfp,q;
  unsigned medium;
};
struct Value {
  double mu,length_mm,cdf1,cdf2;
  unsigned process;
};
LG_BOTH inline Value evaluate(Tables const& tables, Trial t) {
  Prob p=tables.lookup(t.medium,t.mev);
  return {p.mu,p.length_mm(t.mfp),p.cdf1,p.cdf2,p.sample(t.q)};
}
void export_reference();
void load(State&,celeritas::CoreParams const*);
void install(State&,celeritas::CoreParams const&);
void finish(State&,bool keep=false);
void verify(State const&);
void check_cuda(Tables const&,Trial const*,unsigned,Value*);
}
#undef LG_BOTH
