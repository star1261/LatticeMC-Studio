#pragma once
#include "Hcp.hh"
#include "PointSet.hh"
// Independent implementation of Philox4x32-10 (Salmon et al., SC11).
// Stream identity is the global ray ordinal. There is no dependence on
// transport RNGs, slot count, block scheduling or the host packet size.
#include <cmath>
#include <cstdint>
#include <cstring>
#include <algorithm>
#include <stdexcept>

#ifdef __CUDACC__
# define LAT_RAY __host__ __device__ inline
#else
# define LAT_RAY inline
#endif
namespace lattice_source {
using u32=std::uint32_t;
using u64=std::uint64_t;
struct Quad {u32 a,b,c,d;};

LAT_RAY Quad philox(Quad x,u32 k0,u32 k1) {
  for(int i=0;i<10;++i) {
    const u64 p=u64(0xd2511f53u)*x.a,q=u64(0xcd9e8d57u)*x.c;
    x={u32(q>>32)^x.b^k0,u32(q),u32(p>>32)^x.d^k1,u32(p)};
    k0+=0x9e3779b9u;
    k1+=0xbb67ae85u;
  }
  return x;
}

// Rejection on a 26-bit midpoint lattice. The decision is made on integers.
// Thus neither a transcendental function nor a boundary rounding difference
// can desynchronize the CPU and GPU. The fixed tag is separate from energy.
struct Offset { double x,y; };
LAT_RAY Offset aperture(u32 seed,u32 ray) {
  constexpr long long scale=1LL<<26;
  for(u32 trial=0;;++trial) {
    auto v=philox({ray,trial,0,0},seed,0x72617931u);
    for(int i=0;i<2;++i) {
      long long x=2LL*((i?v.c:v.a)>>6)+1-scale;
      long long y=2LL*((i?v.d:v.b)>>6)+1-scale;
      if(x*x+y*y<scale*scale) return {double(x)/scale,double(y)/scale};
    }
  }
}

struct Frame {double x,z,dx,dz,dist;};
struct Parameters {
  u32 seed{};
  int side{},rays{},photons{},energy{},nbins{};
  double pitch{},radius{};
  Frame frame[24]{};
  u32 kev[128]{},cdf[128]{};
};
inline Parameters setup(u32 seed,int side,double pitch,double diameter,int energy,
                        u32 const* energies=nullptr,u32 const* cdf=nullptr,int bins=0) {
  if (!seed || (side!=2 && side!=3 && side!=19) || !std::isfinite(pitch) || !std::isfinite(diameter)
      || (side==19 && pitch>50)
      || pitch<20 || pitch>60 || diameter<6 || diameter>20
      || (energy ? (bins!=0 || energy<500 || energy>10000) :
                 (bins<2 || bins>128 || !energies || !cdf)))
    throw std::runtime_error("Counter source configuration");
  Parameters p{};
  p.seed=seed;
  p.side=side;
  p.rays=side==19?21:(side==2?50:15);
  p.photons=24*(side==19 ? 19 : side*side*side)*p.rays;
  p.pitch=pitch;
  p.radius=.5*diameter;
  p.energy=energy;
  p.nbins=bins;
  for(int j=0;j<bins;++j) {
    if(energies[j]<25 || energies[j]>10000 || !cdf[j] || cdf[j]>1000000000u ||
       (j && (energies[j]<=energies[j-1] || cdf[j]<=cdf[j-1])))
      throw std::runtime_error("Counter source spectrum");
    p.kev[j]=energies[j];
    p.cdf[j]=cdf[j];
  }
  const double extent=side==19 ? 1.16*pitch+.5*diameter : ((side-1)*pitch+diameter)*.5;
  for(int a=0;a<24;++a) {
    double angle=(a+.5)*360.*(3.14159265358979323846/180.)/24.;
    double x=std::sin(angle),z=std::cos(angle),u=1./std::sqrt(x*x+z*z);
    p.frame[a]={x,z,x*u,z*u,extent<=33.?260.:225./std::max(std::abs(x),std::abs(z))};
  }
  return p;
}

// Same integer probabilities and independent SplitMix64 energy stream as
// Spectrum::sample. The returned bin is also used to form an incident ledger.
LAT_RAY int bin_index(Parameters const& p,u32 ray) {
  u32 total=p.cdf[p.nbins-1];
  u32 reject=(0u-total)%total;
  u64 key=(u64(p.seed)<<32)|ray;
  u64 v;
  do {
    u64 z=(key+=0x9e3779b97f4a7c15ULL);
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
    z=(z^(z>>27))*0x94d049bb133111ebULL;
    v=((z^(z>>31))>>32)*total;
  } while(u32(v)<reject);
  int lo=0,hi=p.nbins;
  while(lo<hi) {
    int mid=(lo+hi)/2;
    if(u32(v>>32)<p.cdf[mid]) hi=mid;
    else lo=mid+1;
  }
  return lo;
}

struct Ray {double x,y,z,dx,dz; int kev,bin; double dy{};};
inline Parameters irregular(u32 seed,lattice_points::Set const& pattern,
                            u32 const* energies=nullptr,u32 const* cdf=nullptr,int bins=0) {
  lattice_points::validate(pattern);
  // The ray calculation below computes an individual distance per spot.
  auto p=setup(seed,2,26,10,bins ? 0 : 6000,energies,cdf,bins);
  p.side=0;
  p.rays=(400+pattern.size-1)/pattern.size;
  p.photons=24*pattern.size*p.rays;
  return p;
}
// Weighted fluence draws use streams independent of the aperture and energy.
// Integer rejection avoids probability drift and CPU/GPU branching differences.
LAT_RAY int weighted_bin(u32 const* cdf,int size,u32 seed,u32 ray,u32 domain) {
  u32 total=cdf[size-1];
  u32 threshold=(0u-total)%total;
  u64 product;
  u32 trial=0;
  do {
    auto bits=philox({ray,trial++,0,0},seed,domain);
    product=u64(bits.a)*total;
  } while(u32(product)<threshold);
  u32 q=u32(product>>32);
  int lo=0,hi=size;
  while (lo<hi) {
    int mid=(lo+hi)/2;
    if (q<cdf[mid]) hi=mid;
    else lo=mid+1;
  }
  return lo;
}

LAT_RAY double plane_distance(double half,double center,double direction) {
  if (direction>0.) return (half+center)/direction;
  if (direction<0.) return (center-half)/direction;
  return 1.e300;
}

// Reduce to the nearest quadrant. The host and device must emit identical
// primary records, including their low bits. libm and CUDA sincos differ.
// On [-pi/4,pi/4] the omitted Taylor terms are below 1e-18. The source
// translation units are built without floating-point contraction.
LAT_RAY Offset azimuth(double turns) {
  double quarters=4.*turns;
  int q=int(::floor(quarters+.5));
  double x=(quarters-q)*1.57079632679489661923;
  double t=-x*x;
  double s=1./355687428096000.; // 1/17!
  double c=1./20922789888000.;  // 1/16!
  s=1./1307674368000.+t*s; c=1./87178291200.+t*c;
  s=1./6227020800.+t*s;    c=1./479001600.+t*c;
  s=1./39916800.+t*s;      c=1./3628800.+t*c;
  s=1./362880.+t*s;        c=1./40320.+t*c;
  s=1./5040.+t*s;          c=1./720.+t*c;
  s=1./120.+t*s;           c=1./24.+t*c;
  s=1./6.+t*s;             c=.5+t*c;
  s=x*(1.+t*s);            c=1.+t*c;
  switch (unsigned(q)&3u) {
    case 0:return {s,c};
    case 1:return {c,-s};
    case 2:return {-s,-c};
    default:return {-c,s};
  }
}

// Count the draws made by the source itself. No extra random stream and
// no inverse trigonometry on the reconstructed direction. Each arc has
// 12 azimuth intervals in travel order x 6 equal sin(elevation) bins.
// Fixed elevation uses only the first column. See beam_model.sampling_bins.
constexpr int arc_az_bins=12,arc_el_bins=6,arc_bins=arc_az_bins*arc_el_bins;
constexpr int max_angle_bins=lattice_points::max_arcs*arc_bins;
static_assert(max_angle_bins>=lattice_points::max_directions);
inline int angle_bins(lattice_points::Set const& s) {
  return !s.planned ? 0 : s.n_arcs ? s.n_arcs*arc_bins : s.n_directions ? s.n_directions : 24;
}
LAT_RAY void tilt_frame(lattice_points::Arc const& arc,double& a,double& b,double& c) {
  double along=a*arc.rise_a+b*arc.rise_b;
  double change=(arc.cosine-1.)*along-arc.sine*c;
  a+=change*arc.rise_a;
  b+=change*arc.rise_b;
  c=arc.sine*along+arc.cosine*c;
}
LAT_RAY lattice_points::Direction arc_direction(lattice_points::Arc const& arc,u32 seed,u32 ray,
                                                int* bin=nullptr) {
  // Independent from the arc selector, spot, aperture and energy streams.
  auto rnd=philox({ray,0,0,0},seed,0x61726331u);
  double u=(double(rnd.a)+.5)*0x1p-32,v=(double(rnd.b)+.5)*0x1p-32;
  if(bin) *bin=int(arc_az_bins*u)*arc_el_bins+(arc.low_sin==arc.high_sin ? 0 : int(arc_el_bins*v));
  auto sc=azimuth(arc.start_turn+arc.span_turn*u);
  double y=arc.low_sin+(arc.high_sin-arc.low_sin)*v;
  double h=::sqrt((1.-y)*(1.+y));
  double a=sc.x,b=sc.y;
  // Permute the direction and both disk basis vectors together. The
  // frame remains defined even at +/-90 degrees of elevation.
  double da=h*a,db=h*b,dc=y,ua=b,ub=-a,uc=0.,va=-y*a,vb=-y*b,vc=h;
  if(arc.sine!=0.) {
    tilt_frame(arc,da,db,dc);
    tilt_frame(arc,ua,ub,uc);
    tilt_frame(arc,va,vb,vc);
  }
  if (arc.plane==1) return {da,db,dc,ua,ub,uc,va,vb,vc}; // XY
  if (arc.plane==2) return {dc,da,db,uc,ua,ub,vc,va,vb}; // YZ
  return {da,dc,db,ua,uc,ub,va,vc,vb};                   // XZ
}

LAT_RAY Ray oriented(Parameters const& p,u32 ray,lattice_points::Set const& pattern,int target,
                     int* bin=nullptr) {
  int count=pattern.n_arcs?pattern.n_arcs:pattern.n_directions;
  int index=weighted_bin(pattern.dir_cdf,count,p.seed,ray,0x64697231u);
  auto d=pattern.n_arcs?arc_direction(pattern.arcs[index],p.seed,ray,bin):pattern.directions[index];
  if(bin) *bin=pattern.n_arcs ? index*arc_bins+*bin : index;
  auto const& c=pattern.p[target];
  double tx=plane_distance(pattern.sx,c.x,d.x);
  double ty=plane_distance(pattern.sy,c.y,d.y);
  double tz=plane_distance(pattern.sz,c.z,d.z);
  double t=tx<ty?tx:ty;
  t=t<tz?t:tz;
  auto uv=aperture(p.seed,ray);
  double u=uv.x*pattern.beam_radius[target],v=uv.y*pattern.beam_radius[target];
  int i=p.nbins ? bin_index(p,ray) : -1;
  return {(c.x-d.x*t)+d.ux*u+d.vx*v,(c.y-d.y*t)+d.uy*u+d.vy*v,
          (c.z-d.z*t)+d.uz*u+d.vz*v,d.x,d.z,i<0?p.energy:int(p.kev[i]),i,d.y};
}
LAT_RAY Ray generate(Parameters const& p,u32 ray,lattice_points::Set const* pattern=nullptr,
                     int* bin=nullptr) {
  const int spot=(ray%p.photons)/p.rays;
  const int s=p.side;
  const double h=(s-1)*.5;
  int hit=s==0 ? spot%pattern->size : 0;
  if (s==0 && pattern->planned) {
    if(pattern->variable_spots)
      hit=weighted_bin(pattern->spot_cdf,pattern->size,p.seed,ray,0x73706f31u);
    if(pattern->n_directions || pattern->n_arcs) return oriented(p,ray,*pattern,hit,bin);
    if(bin) *bin=spot/pattern->size;
  }
  auto center=s==0 ? pattern->p[hit] : s==19 ? hcp::center(spot%19,p.pitch) :
    hcp::Point{(spot%s-h)*p.pitch,(spot/s%s-h)*p.pitch,(spot/(s*s)%s-h)*p.pitch};
  double cx=center.x,cy=center.y,cz=center.z;
  auto const& f=p.frame[spot/(s==0 ? pattern->size : s==19 ? 19 : s*s*s)];
  // Irregular spots launch from the inside of the configured source square
  // (225 mm for the historical 600 mm world; geometry.source_square_half_mm).
  auto dist=s==0 ? lattice_points::flight(center,f.x,f.z,pattern->sx,pattern->sz) : f.dist;
  auto uv=aperture(p.seed,ray);
  double radius=s==0 && pattern->planned ? pattern->beam_radius[hit] : p.radius;
  double t=uv.x*radius;
  int i=p.nbins ? bin_index(p,ray) : -1;
  return {(cx-f.x*dist)+f.z*t,cy+uv.y*radius,(cz-f.z*dist)-f.x*t,
          f.dx,f.dz,i<0?p.energy:int(p.kev[i]),i};
}

LAT_RAY u64 bits(double d) {
#ifdef __CUDA_ARCH__
  return static_cast<u64>(__double_as_longlong(d));
#else
  u64 x;
  std::memcpy(&x,&d,8);
  return x;
#endif
}
// An order-independent reduction keyed by ray index, followed by the usual
// sequential packet hash. A diagnostic signature, not a cryptographic proof.
LAT_RAY u64 fingerprint(Ray const& r,u32 ray) {
  u64 x=(u64(ray)<<32)|u32(r.kev);
  constexpr u64 c=0x9e3779b97f4a7c15ULL;
  x=(x^bits(r.x))*c;
  x=(x^bits(r.y))*c;
  x=(x^bits(r.z))*c;
  x=(x^bits(r.dx))*c;
  if (r.dy!=0.) x=(x^bits(r.dy))*c;
  x=(x^bits(r.dz))*c;
  x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
  x=(x^(x>>27))*0x94d049bb133111ebULL;
  return x^(x>>31);
}
} // namespace lattice_source
#undef LAT_RAY
