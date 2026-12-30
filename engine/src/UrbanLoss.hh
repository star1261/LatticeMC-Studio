#pragma once
// Urban fluctuations for electrons and positrons in the active phantom.
// The stochastic prescription is based on G4UrbanFluctuation and
// G4UniversalFluctuation in Geant4 11.4.3. See licenses/Geant4.txt.
// The Gaussian knot values are queried at run time from the linked CLHEP.
#include "StudioMedia.hh"
#include <cmath>
#include <type_traits>
#ifdef __CUDACC__
#  define LATTICE_URBAN_FN __host__ __device__
#else
#  define LATTICE_URBAN_FN
#endif

namespace lattice_lanes {struct Index;}
namespace lattice_urban {
struct Material {
  double threshold,excitation,log_excitation,cut;
  double fraction[2],binding[2],log_binding[2];
};
struct Params {
  // Only the first num_media entries are populated. Indexed by stable medium
  // number for replay. Live Celeritas PhysMatIds pass through map first.
  Material mat[studio::media];
  unsigned map[studio::media];
  unsigned num_media;
  double mass,minimum,correction;
  float normal[1250];
};
static_assert(std::is_trivially_copyable_v<Params>);
struct Input {
  double kinetic,mean;
  unsigned medium,positive;
};
enum Flag : unsigned {
  sampled=1, continuous_exc=2, continuous_ion=4, rare_normal=8, invalid=16
};
struct Result { double loss; unsigned flags; };

// Normal inverse on the two CLHEP grids. Keep the final float rounding.
// For a probability in the extreme tail, solve via the asymptotic series
// of the normal survival function. The branch is explicitly replayed.
LATTICE_URBAN_FN inline double normal(Params const& p,double u,unsigned& flags) {
  double r=u<=.5 ? u : 1.-u;
  double s=u<=.5 ? 1. : -1.;
  if (r>=.5) return 0.;
  if (r<=.000002) {
    flags|=rare_normal;
    if (r<=0) r=0x1p-54;
    double x=7.5;
    for(int j=0;j<49;++j) {
      double inv=1./(x*x);
      double series=1.;
      for(int i=13;i>=1;i-=2)
        series=1.-i*inv*series;
      double next=sqrt(2.*log(series/(r*x*2.5066282746310005024)));
      if (!(next>0.)) {flags|=invalid; return 0.;}
      if (fabs(next-x)<1.e-7) return -s*next;
      x=next;
    }
    flags|=invalid;
    return 0.;
  }
  bool fine=r<.0005;
  double a=fine ? 250.*(2000.*r) : 2000.*r;
  unsigned i=static_cast<unsigned>(a);
  double f=a-i;
  i=i-1+(fine?0:250);
  if (i>=1249) {flags|=invalid; return 0.;}
  return static_cast<float>(s*(p.normal[i+1]*f+p.normal[i]*(1.-f)));
}


#if defined(__CUDACC__)
// hi=RN(1/d), lo=RN(1/d-hi) with subtraction of exact rationals at generation.
// For d=1..96 and normal inputs here, a non-midpoint x/d is at least
// 1/(2*d) ulp from a midpoint; this final FMA input is within 3*2^-53 ulp.
// A dyadic x/d is already representable, so no exact midpoint can occur.
struct alignas(16) UrbanInvPair { double hi,lo; };
static __device__ __constant__ UrbanInvPair const urban_inv_pair[96]={
  {0x1.0000000000000p+0, 0x0.0p+0}, {0x1.0000000000000p-1, 0x0.0p+0},
  {0x1.5555555555555p-2, 0x1.5555555555555p-56}, {0x1.0000000000000p-2, 0x0.0p+0},
  {0x1.999999999999ap-3, -0x1.999999999999ap-57}, {0x1.5555555555555p-3, 0x1.5555555555555p-57},
  {0x1.2492492492492p-3, 0x1.2492492492492p-57}, {0x1.0000000000000p-3, 0x0.0p+0},
  {0x1.c71c71c71c71cp-4, 0x1.c71c71c71c71cp-58}, {0x1.999999999999ap-4, -0x1.999999999999ap-58},
  {0x1.745d1745d1746p-4, -0x1.745d1745d1746p-59}, {0x1.5555555555555p-4, 0x1.5555555555555p-58},
  {0x1.3b13b13b13b14p-4, -0x1.3b13b13b13b14p-58}, {0x1.2492492492492p-4, 0x1.2492492492492p-58},
  {0x1.1111111111111p-4, 0x1.1111111111111p-60}, {0x1.0000000000000p-4, 0x0.0p+0},
  {0x1.e1e1e1e1e1e1ep-5, 0x1.e1e1e1e1e1e1ep-61}, {0x1.c71c71c71c71cp-5, 0x1.c71c71c71c71cp-59},
  {0x1.af286bca1af28p-5, 0x1.af286bca1af28p-59}, {0x1.999999999999ap-5, -0x1.999999999999ap-59},
  {0x1.8618618618618p-5, 0x1.8618618618618p-59}, {0x1.745d1745d1746p-5, -0x1.745d1745d1746p-60},
  {0x1.642c8590b2164p-5, 0x1.642c8590b2164p-60}, {0x1.5555555555555p-5, 0x1.5555555555555p-59},
  {0x1.47ae147ae147bp-5, -0x1.eb851eb851eb8p-61}, {0x1.3b13b13b13b14p-5, -0x1.3b13b13b13b14p-59},
  {0x1.2f684bda12f68p-5, 0x1.2f684bda12f68p-59}, {0x1.2492492492492p-5, 0x1.2492492492492p-59},
  {0x1.1a7b9611a7b96p-5, 0x1.1a7b9611a7b96p-61}, {0x1.1111111111111p-5, 0x1.1111111111111p-61},
  {0x1.0842108421084p-5, 0x1.0842108421084p-60}, {0x1.0000000000000p-5, 0x0.0p+0},
  {0x1.f07c1f07c1f08p-6, -0x1.f07c1f07c1f08p-61}, {0x1.e1e1e1e1e1e1ep-6, 0x1.e1e1e1e1e1e1ep-62},
  {0x1.d41d41d41d41dp-6, 0x1.0750750750750p-60}, {0x1.c71c71c71c71cp-6, 0x1.c71c71c71c71cp-60},
  {0x1.bacf914c1bad0p-6, -0x1.bacf914c1bad0p-60}, {0x1.af286bca1af28p-6, 0x1.af286bca1af28p-60},
  {0x1.a41a41a41a41ap-6, 0x1.0690690690690p-60}, {0x1.999999999999ap-6, -0x1.999999999999ap-60},
  {0x1.8f9c18f9c18fap-6, -0x1.f3831f3831f38p-61}, {0x1.8618618618618p-6, 0x1.8618618618618p-60},
  {0x1.7d05f417d05f4p-6, 0x1.7d05f417d05f4p-62}, {0x1.745d1745d1746p-6, -0x1.745d1745d1746p-61},
  {0x1.6c16c16c16c17p-6, -0x1.f49f49f49f49fp-61}, {0x1.642c8590b2164p-6, 0x1.642c8590b2164p-61},
  {0x1.5c9882b931057p-6, 0x1.310572620ae4cp-61}, {0x1.5555555555555p-6, 0x1.5555555555555p-60},
  {0x1.4e5e0a72f0539p-6, 0x1.e0a72f0539783p-60}, {0x1.47ae147ae147bp-6, -0x1.eb851eb851eb8p-62},
  {0x1.4141414141414p-6, 0x1.4141414141414p-62}, {0x1.3b13b13b13b14p-6, -0x1.3b13b13b13b14p-60},
  {0x1.3521cfb2b78c1p-6, 0x1.a90e7d95bc60ap-61}, {0x1.2f684bda12f68p-6, 0x1.2f684bda12f68p-60},
  {0x1.29e4129e4129ep-6, 0x1.04a7904a7904ap-60}, {0x1.2492492492492p-6, 0x1.2492492492492p-60},
  {0x1.1f7047dc11f70p-6, 0x1.1f7047dc11f70p-60}, {0x1.1a7b9611a7b96p-6, 0x1.1a7b9611a7b96p-62},
  {0x1.15b1e5f75270dp-6, 0x1.15b1e5f75270dp-64}, {0x1.1111111111111p-6, 0x1.1111111111111p-62},
  {0x1.0c9714fbcda3bp-6, -0x1.f79b47582192ep-61}, {0x1.0842108421084p-6, 0x1.0842108421084p-61},
  {0x1.0410410410410p-6, 0x1.0410410410410p-60}, {0x1.0000000000000p-6, 0x0.0p+0},
  {0x1.f81f81f81f820p-7, -0x1.f81f81f81f820p-61}, {0x1.f07c1f07c1f08p-7, -0x1.f07c1f07c1f08p-62},
  {0x1.e9131abf0b767p-7, 0x1.503d226357e17p-62}, {0x1.e1e1e1e1e1e1ep-7, 0x1.e1e1e1e1e1e1ep-63},
  {0x1.dae6076b981dbp-7, -0x1.9f89467e251a0p-63}, {0x1.d41d41d41d41dp-7, 0x1.0750750750750p-61},
  {0x1.cd85689039b0bp-7, -0x1.76fc64f52edf9p-62}, {0x1.c71c71c71c71cp-7, 0x1.c71c71c71c71cp-61},
  {0x1.c0e070381c0e0p-7, 0x1.c0e070381c0e0p-61}, {0x1.bacf914c1bad0p-7, -0x1.bacf914c1bad0p-61},
  {0x1.b4e81b4e81b4fp-7, -0x1.f92c5f92c5f93p-61}, {0x1.af286bca1af28p-7, 0x1.af286bca1af28p-61},
  {0x1.a98ef606a63bep-7, -0x1.f959c427e5671p-61}, {0x1.a41a41a41a41ap-7, 0x1.0690690690690p-61},
  {0x1.9ec8e951033d9p-7, 0x1.d2a2067b23a54p-63}, {0x1.999999999999ap-7, -0x1.999999999999ap-61},
  {0x1.948b0fcd6e9e0p-7, 0x1.948b0fcd6e9e0p-61}, {0x1.8f9c18f9c18fap-7, -0x1.f3831f3831f38p-62},
  {0x1.8acb90f6bf3aap-7, -0x1.721ed7e75346fp-61}, {0x1.8618618618618p-7, 0x1.8618618618618p-61},
  {0x1.8181818181818p-7, 0x1.8181818181818p-63}, {0x1.7d05f417d05f4p-7, 0x1.7d05f417d05f4p-63},
  {0x1.78a4c8178a4c8p-7, 0x1.78a4c8178a4c8p-63}, {0x1.745d1745d1746p-7, -0x1.745d1745d1746p-62},
  {0x1.702e05c0b8170p-7, 0x1.702e05c0b8170p-62}, {0x1.6c16c16c16c17p-7, -0x1.f49f49f49f49fp-62},
  {0x1.6816816816817p-7, -0x1.fa5fa5fa5fa60p-61}, {0x1.642c8590b2164p-7, 0x1.642c8590b2164p-62},
  {0x1.6058160581606p-7, -0x1.fa7e9fa7e9fa8p-61}, {0x1.5c9882b931057p-7, 0x1.310572620ae4cp-62},
  {0x1.58ed2308158edp-7, 0x1.1840ac7691841p-62}, {0x1.5555555555555p-7, 0x1.5555555555555p-61}
};
__device__ __forceinline__ double urban_div_pair_rn(double mu,int j) {
  if (!(mu>=0x1p-500 && mu<16.)) return mu/(j+1.);
  UrbanInvPair const inv=urban_inv_pair[j];
  return __fma_rn(mu,inv.hi,__dmul_rn(mu,inv.lo));
}
#endif

// The discrete excitation count is at most 8 in expectation. For ionization
// after the continuous part is removed it is 8a/(8+a), also <= 8.
// A single uniform draw therefore suffices for the G4Poisson inversion path.
template<bool Paired=false,bool Direct=false,class Uniform>
LATTICE_URBAN_FN inline int poisson(double mu,Uniform& draw,unsigned& flags) {
  if (!(mu>=0 && mu<16.)) {flags|=invalid; return 0;}
  const double u=draw();
  double prob=exp(-mu);
#if defined(__CUDA_ARCH__)
  if constexpr (Direct) {
    static_assert(Paired);
    int n=draw.direct_count(mu,u,prob);
    if (n>=0) return n;
  }
#endif
  double cdf=prob;
  for(int j=0;j<96;++j) {
    if(cdf>u) return j;
#if defined(__CUDA_ARCH__)
    if constexpr (Paired) prob*=urban_div_pair_rn(mu,j);
    else prob*=mu/(j+1.);
#else
    prob*=mu/(j+1.);
#endif
    cdf+=prob;
  }
  flags|=invalid;
  return 0;
}

template<class Uniform>
LATTICE_URBAN_FN inline double bounded_normal(Params const& p,double mean,double variance,
                                             Uniform& draw,unsigned& flags) {
  const double sigma=sqrt(variance);
  if (mean<.25*sigma) return mean+(2.*draw()-1.)*mean;
  for(int j=0;j<256;++j) {
    double x=mean+sigma*normal(p,draw(),flags);
    if (x>=0 && x<=mean+mean) return x;
  }
  flags|=invalid;
  return 0.;
}

template<bool Paired=false,bool Direct=false,class Uniform>
LATTICE_URBAN_FN inline Result sample(Params const& p,Input const& in,Uniform& draw,
                                     bool all_collisions=false) {
  if (p.num_media>studio::media || in.medium>=p.num_media || in.positive>1 || !(in.kinetic>0) ||
      !(in.mean>=0) || in.kinetic>10.00000001) return {0.,invalid};
  auto const& m=p.mat[in.medium];
  const double k=in.kinetic;
  const double max_transfer=in.positive ? k : .5*k;
  const double limit=max_transfer<m.cut ? max_transfer : m.cut;
  if (in.mean<p.minimum || limit<=m.threshold) return {in.mean,0};
  unsigned status=sampled;
  const double ratio=limit/m.threshold;
  const double width=1.+p.correction/limit;
  const double scale=width<1.5 ? width : 1.5;
  const double loss=in.mean/scale;
  constexpr double ion_frac=.56;
  double e[2]={m.binding[0],m.binding[1]},a[2]={};
  if (limit>m.excitation) {
    double tau=k/p.mass;
    double beta=sqrt(tau*(tau+2.))/(tau+1.);
    double beta2=beta*beta;
    double gamma=k*(1./p.mass)+1.;
    double w=log(2.*p.mass*beta2*(gamma*gamma))-beta2;
    if (w>m.log_excitation) {
      double avail=loss*(1.-ion_frac);
      if (w>m.log_binding[1]) {
        double norm=avail/(w-m.log_excitation);
        for(unsigned i=0;i<2;++i)
          a[i]=norm*m.fraction[i]*(w-m.log_binding[i])/e[i];
      } else {
        a[0]=avail/e[0];
      }
      double factor=a[0]<42. ? .5+3.5*sqrt(a[0]/42.) : 4.;
      e[0]*=factor;
      a[0]/=factor;
    }
  }
  double ion=ion_frac*loss*(limit-m.threshold)/(m.threshold*limit*log(ratio));
  if(a[0]+a[1]<=0) ion/=ion_frac;

  double energy=0.,mean=0.,variance=0.;
  for(unsigned i=0;i<2;++i) {
    if (a[i]>8.) {
      mean+=a[i]*e[i];
      variance+=a[i]*e[i]*e[i];
    } else if (a[i]>0.) {
      int count=poisson<Paired,Direct>(a[i],draw,status);
      if (count) energy+=((count+1)-2.*draw())*e[i];
    }
  }
  if (variance>0.) {
    status|=continuous_exc;
    energy+=bounded_normal(p,mean,variance,draw,status);
  }

  if (ion>0.) {
    double alpha=1.,discrete=ion;
    mean=variance=0.;
    if (ion>8.) {
      status|=continuous_ion;
      alpha=ratio*(8.+ion)/(8.*ratio+ion);
      const double moment=alpha*log(alpha)/(alpha-1.);
      const double continuous=ion*ratio*(alpha-1.)/((ratio-1.)*alpha);
      mean=continuous*m.threshold*moment;
      // The alternative coefficient is allowed only in isolated sensitivity
      // tests. The live port uses the count in the continuous interval.
      variance=m.threshold*m.threshold*(all_collisions?ion:continuous)*(alpha-moment*moment);
      discrete-=continuous;
    }
    double low=alpha*m.threshold;
    if(limit>low) {
      double slope=(limit-low)/limit;
      int count=poisson<Paired,Direct>(discrete,draw,status);
      for(int j=0;j<count;++j) energy+=low/(1.-slope*draw());
    }
    if(variance>0) energy+=bounded_normal(p,mean,variance,draw,status);
  }
  return {energy*scale,status};
}

constexpr unsigned words=96;
struct Case { Input in; double tape[words]; };
struct Answer { Result value; unsigned used; };
struct Count {
  unsigned long long calls,active,exc,ion,tail,clamped,boundary,error;
  // Diagnostic only, for steps with positive calculated mean loss.
  unsigned long long subcut;
  double boundary_carry_mev,subcut_carry_mev;
};
constexpr unsigned shards=256;
struct State {
  Params params{};
  Params* data=nullptr;
  Count* hits=nullptr;
  int finish_mode{};
  int lane_mode{};
  unsigned lane_slots{};
  bool grouped{};
  bool direct{};
  lattice_lanes::Index* lanes=nullptr;
};
void verify();
void replay(Params const&,Case const*,Answer*,unsigned);
void check_quantiles(Params const&,double const*,double*,unsigned);
Params parameters();
void finish(State&,bool keep=false);
}
#undef LATTICE_URBAN_FN
