#pragma once
// Optional relative point source for a water phantom. There is no CT
// transport, patient registration, organ model or treatment calibration.
#include "Hcp.hh"
#include "GridShape.hh"
#include <fstream>
#include <stdexcept>
#include <algorithm>
#include <cmath>
#ifdef __CUDACC__
# define POINT_BOTH __host__ __device__ inline
#else
# define POINT_BOTH inline
#endif

namespace lattice_points {
using hcp::Point;
// Point list plus the world geometry used to launch the irregular source.
//   sx, sz        X/Z half extents of the focal launch square (225 for the
//                 historical 600 mm air box; geometry.source_square_half_mm).
//   limit[a]      bound on |coordinate| of every point.  130 is the historical
//                 fixed-grid support; native CT uses half[a]-12.5.
// The extra fields are plain POD so device_source.cu can copy the whole Set.
constexpr int max_directions=720;
constexpr int max_arcs=32;
// Continuous circular pencil-beam source. Elevations are stored as
// sin(elevation) so equal-area sampling does not bias the poles.
struct Arc {
  int plane{};
  double start_turn{},span_turn{},low_sin{},high_sin{};
  // Tilt an arbitrary in-plane heading towards the remaining positive
  // coordinate. Prepare once on the host for identical CPU and CUDA frames.
  double rise_a{},rise_b{},sine{},cosine{1.};
};
struct Direction {
  double x{},y{},z{};
  double ux{},uy{},uz{};
  double vx{},vy{},vz{};
};

struct Set {
  Point p[64]{};
  int size{};
  double sx{225.}, sz{225.};
  double limit[3]{130., 130., 130.};
  bool planned{};
  double beam_radius[64]{};
  double ball_radius[64]{};
  double sy{225.};
  unsigned spot_cdf[64]{};
  bool variable_spots{};
  int n_directions{};
  unsigned dir_cdf[max_directions]{};
  Direction directions[max_directions]{};
  int n_arcs{};
  Arc arcs[max_arcs]{};
};

inline Direction frame(double x,double y,double z) {
  auto norm=std::hypot(x,y,z);
  if (!std::isfinite(norm) || norm<=1.e-12) throw std::runtime_error("Invalid beam direction");
  x/=norm;y/=norm;z/=norm;
  double h=std::hypot(x,z);
  if (h==0.) return {0.,y,0.,1.,0.,0.,0.,0.,-y};
  return {x,y,z,z/h,0.,-x/h,-y*(x/h),h,-y*(z/h)};
}

// Only the independent block grid can handle arbitrary/overlapping shells.
inline void load_apertures(Set& s, char const* path) {
  std::ifstream stream(path);
  auto add=[](unsigned total,int weight) {
    if(weight<=0 || static_cast<unsigned>(weight)>1000000000u-total)
      throw std::runtime_error("Invalid source weight");
    return total+static_cast<unsigned>(weight);
  };
  unsigned total=0;
  s.variable_spots=false;
  if (s.size<1 || s.size>64) throw std::runtime_error("Invalid point count");
  for (int i=0;i<s.size;++i) {
    double ball{},beam{};
    int weight{};
    if (!(stream>>ball>>beam>>weight) || !(ball>0 && beam>0 && beam<150)
        || !std::isfinite(ball) || !std::isfinite(beam))
        throw std::runtime_error("Invalid planned diameter");
    s.ball_radius[i]=.5*ball;
    s.beam_radius[i]=.5*beam;
    total=add(total,weight);
    if (i && static_cast<unsigned>(weight)!=s.spot_cdf[0]) s.variable_spots=true;
    s.spot_cdf[i]=total;
  }
  int mode{},count{};
  double start{};
  if (!(stream>>mode>>count>>start) || mode<0 || mode>4 || count<0 ||
      count>max_directions || ((mode==0)!=(count==0)) ||
      (mode>=3 && (count>max_arcs || start!=0.)) ||
      !std::isfinite(start) || std::abs(start)>360.)
    throw std::runtime_error("Invalid source program");
  total=0;
  s.n_arcs=mode>=3?count:0;
  s.n_directions=mode>=3?0:count;
  for (int i=0;i<count;++i) {
    int weight=1;
    if (mode>=3) {
      int plane;
      double az,sweep,lo,hi;
      if (!(stream>>plane>>az>>sweep>>lo>>hi>>weight) || plane<0 || plane>2
          || !(std::abs(az)<=360.) || !(std::abs(sweep)>0. && std::abs(sweep)<=360.)
          || !(-90.<=lo && lo<=hi && hi<=90.))
        throw std::runtime_error("Invalid continuous source arc");
      constexpr double rad=3.14159265358979323846/180.;
      s.arcs[i]={plane,az/360.,sweep/360.,std::sin(lo*rad),std::sin(hi*rad)};
      if(mode==4) {
        double tilt,heading;
        if(!(stream>>tilt>>heading) || !(std::abs(tilt)<=90.) || !(std::abs(heading)<=360.))
          throw std::runtime_error("Invalid sweep plane tilt");
        auto& a=s.arcs[i];
        a.rise_a=std::sin(heading*rad);a.rise_b=std::cos(heading*rad);
        a.sine=std::sin(tilt*rad);a.cosine=std::cos(tilt*rad);
      }
    } else if (mode==1) {
      double angle=(start+i*360./count)*(3.14159265358979323846/180.);
      s.directions[i]=frame(std::sin(angle),0.,std::cos(angle));
    } else {
      double x{},y{},z{};
      if (!(stream>>x>>y>>z>>weight)) throw std::runtime_error("Missing beam vector");
      s.directions[i]=frame(x,y,z);
    }
    total=add(total,weight);
    s.dir_cdf[i]=total;
  }
  stream>>std::ws;
  if (!stream.eof()) throw std::runtime_error("Trailing planned beam data");
  s.planned=true;
}
inline void validate(Set const& s) {
  if(s.size<1 || s.size>64) throw std::runtime_error("Point set size out of range");
  for(int i=0;i<s.size;++i) {
    auto p=s.p[i];
    double const c[3]={p.x,p.y,p.z};
    for(int a=0;a<3;++a)
      if(!std::isfinite(c[a]) || std::abs(c[a])>s.limit[a])
        throw std::runtime_error("Point outside scoring support");
    if(s.planned && (!(s.beam_radius[i]>0 && s.beam_radius[i]<75) ||
                     !(s.ball_radius[i]>0) || !std::isfinite(s.ball_radius[i])))
      throw std::runtime_error("Invalid planned aperture");
    for(int j=0;j<i;++j) {
      double min_distance=s.planned?s.ball_radius[i]+s.ball_radius[j]:25.9;
      if(s.planned ? std::sqrt(hcp::distance2(p,s.p[j]))+1.e-9<min_distance
                   : hcp::distance2(p,s.p[j])<25.9*25.9-1.e-10)
        throw std::runtime_error("Spheres violate spacing limit");
    }
  }
}
// Parse only (count, missing values, trailing data).  Callers that derive
// sx/sz/limit from the geometry call configure()/validate() afterwards.
inline Set parse(char const* file,int n) {
  Set s{};
  s.size=n;
  if(n<1 || n>64) throw std::runtime_error("Invalid point count");
  std::ifstream stream(file);
  for(int i=0;i<n;++i) {
    auto& v=s.p[i];
    if(!(stream>>v.x>>v.y>>v.z)) throw std::runtime_error("Missing center");
  }
  stream>>std::ws;
  if(!stream.eof()) throw std::runtime_error("Trailing point data");
  return s;
}
// Set the launch square and point bounds, then validate the complete set.
inline void configure(Set& s,double sx,double sz,double const* limit) {
  if(!limit || !(sx>0.) || !(sz>0.) || !std::isfinite(sx) || !std::isfinite(sz))
    throw std::runtime_error("Invalid point source geometry");
  s.sx=sx; s.sz=sz;
  for(int a=0;a<3;++a) s.limit[a]=limit[a];
  validate(s);
}
inline Set read(char const* file,int n) {
  auto s=parse(file,n);
  validate(s);
  return s;
}
inline Set read(char const* file,int n,double sx,double sz,double const* limit) {
  auto s=parse(file,n);
  configure(s,sx,sz,limit);
  return s;
}
// X-Z coplanar source. Step back along the central axis to the first
// intersection with the inside of the source square. The disk offsets
// cannot move a launch into the phantom or outside the air box.
POINT_BOTH double flight(Point p,double x,double z,double sx=225.,double sz=225.) {
  double tx=x>0 ? (sx+p.x)/x : (p.x-sx)/x;
  double tz=z>0 ? (sz+p.z)/z : (p.z-sz)/z;
  return tx<tz ? tx : tz;
}
// Host-side spherical shell labels in physical millimetres for any dose grid.
// Storage is (x*ny+y)*nz+z and the caller zeroes the buffer first.  Label
// 1 = core (d<=5 mm), 2 = inner shell (5<d<=10), 3 = outer shell
// (10<d<=12.5), 0 = other; a voxel takes the label of the nearest point's
// shell.  validate() keeps all shells disjoint (centres >= 25.9 mm apart).
// For the historical 300 mm, 1 mm grid the arithmetic is identical to the
// retired fixed 27^3 kernels (same physical centres, thresholds and order).
// Clamp a continuous voxel bound to [0, dim] (an exclusive upper bound)
// before narrowing to int; pathological tiny spacing stays well-defined.
inline int grid_bound(double v,int dim) {
  if(!(v>0.)) return 0;
  if(v>=double(dim)) return dim;
  return int(v);
}
inline void assign_regions(unsigned char* labels,studio::GridShape const& shape,
                           Set const& points) {
  validate(points);
  if(!labels) throw std::runtime_error("Missing region label buffer");
  const int ny=shape.ny,nz=shape.nz;
  const int dim[3]={shape.nx,shape.ny,shape.nz};
  const double half[3]={shape.half(0),shape.half(1),shape.half(2)};
  const double step[3]={shape.dx,shape.dy,shape.dz};
  for(int k=0;k<points.size;++k) {
    auto p=points.p[k];
    double const c[3]={p.x,p.y,p.z};
    int lo[3],hi[3];
    for(int a=0;a<3;++a) {
      // One-voxel safety margin around the 12.5 mm ball; the exact spherical
      // test in physical mm decides membership.
      lo[a]=grid_bound(std::floor((c[a]-12.5+half[a])/step[a])-1.,dim[a]);
      hi[a]=grid_bound(std::floor((c[a]+12.5+half[a])/step[a])+2.,dim[a]);
    }
    for(int x=lo[0];x<hi[0];++x)
      for(int y=lo[1];y<hi[1];++y)
        for(int z=lo[2];z<hi[2];++z) {
          double d=hcp::distance2(Point{shape.center(0,x),shape.center(1,y),shape.center(2,z)},p);
          // No write races: adjacent centers are separated by at least 25.9 mm.
          if(d<=156.25) labels[(x*ny+y)*nz+z]=d<=25. ? 1 : (d<=100. ? 2 : 3);
        }
  }
}
}
#undef POINT_BOTH
