#pragma once
#include "Attenuation.hh"
#include "GridShape.hh"
#include "DoseGrid.hh"
#include <cmath>
#include <cstddef>
#ifdef __CUDACC__
#define SCORE_BOTH __host__ __device__
#else
#define SCORE_BOTH
#endif

namespace studio {
// Historical fixed 300 mm cube (n=120 or 300, spacing 300/n).  Keep the exact
// original floating-point expressions for these grids so old water/layers/CT
// results stay bit-identical.  Every other grid (native CT, arbitrary shape or
// anisotropic spacing) maps through the physical voxel-centre convention
//   centre(i) = -half + (i + 0.5) * spacing,
// which also matches geometry.py index_of()/center_of().
SCORE_BOTH inline bool legacy_cube(GridShape const& s) {
  if (s.nx != s.ny || s.ny != s.nz) return false;
  const int n = s.nx;
  if (n != 120 && n != 300) return false;
  const double w = 300.0 / n;
  return s.dx == w && s.dy == w && s.dz == w;
}
// The specialised scorer assumes exactly one millimetre per voxel.
SCORE_BOTH inline bool unit_score_grid(GridShape const& s) {
  return s.nx == 300 && legacy_cube(s);
}
// Continuous voxel coordinate along axis a: index = floor(u), valid 0<=u<dim.
SCORE_BOTH inline double voxel_coordinate(double p, GridShape const& s, int a) {
  if (legacy_cube(s)) return p / s.spacing(a) + s.dim(a) / 2;
  return (p + s.half(a)) / s.spacing(a);
}
} // namespace studio

// All positions here are in mm. Group 0 = remaining water, 1 = targets,
// 2 = within-layer edge midpoints, 3 = between-layer edge midpoints.
// Select voxel centers in spherical regions. Defaults preserve the benchmark.
struct Lattice {
  int side=2;
  double spacing=40.;
  double beam_diameter=15.;
  double roi_diameter=15.;
  int pencil=0;
};
struct Voxel {
  int index;
  int region;
};
SCORE_BOTH inline Voxel locate(double x, double y, double z,
                               studio::GridShape const& shape,
                               Lattice lattice = {}) {
  const int ny = shape.ny, nz = shape.nz;
  const int dim[3] = {shape.nx, shape.ny, shape.nz};
  double const p[3] = {x, y, z};
  if (lattice.pencil) {
    // Diagnostic only: z in [-50,50) mm, i.e. 10-20 cm below the entrance.
    int index=0;
    double rho2=0;
    for (int a=0; a<3; ++a) {
      double u=studio::voxel_coordinate(p[a],shape,a);
      if (!(u>=0 && u<dim[a])) return {-1,0};
      int k=static_cast<int>(u);
      index = a==0 ? k : (a==1 ? index*ny+k : index*nz+k);
      double c=shape.center(a,k);
      if (a<2) rho2+=c*c;
      else if (lattice.pencil==2 ? (c<0. || c>=30.) :
                                  (c < -50. || c >= 50.)) return {index,0};
    }
    if (lattice.pencil==2)
      return {index,rho2<9 ? 1 : (rho2<64 ? 2 : (rho2<400 ? 3 : 0))};
    return {index, rho2<56.25 ? 1 : (rho2>=100 && rho2<225 ? 2 :
                                     (rho2>=225 && rho2<625 ? 3 : 0))};
  }
  int idx = 0, zero_mask = 0;
  double r2 = 0;
  for (int i=0; i<3; ++i) {
    double q = studio::voxel_coordinate(p[i],shape,i);
    if (!(q >= 0 && q < dim[i])) return {-1,0};
    int k = static_cast<int>(q);
    idx = i==0 ? k : (i==1 ? idx*ny+k : idx*nz+k);
    double v = fabs(shape.center(i,k));
    const double d=lattice.spacing;
    // A grid of two vertices has centers +/-d/2 and a midpoint at zero.
    // A grid of three has centers -d, 0, +d and midpoints +/-d/2.
    if (lattice.side==2) {
      if (v<d*.25) zero_mask |= 1<<i;
      else v-=d*.5;
    } else {
      if (v>=d*.75) v-=d;
      else if (v>=d*.25) {zero_mask |= 1<<i; v-=d*.5;}
    }
    r2 += v*v;
  }
  int group = 0;
  if (r2 <= .25*lattice.roi_diameter*lattice.roi_diameter) {
    if (!zero_mask) group = 1;
    if (zero_mask == 1 || zero_mask == 4) group = 2;
    if (zero_mask == 2) group = 3;
  }
  return {idx,group};
}
// Source compatibility for water/layers diagnostics that only know n.
SCORE_BOTH inline Voxel locate(double x, double y, double z, int n, Lattice lattice = {}) {
  return locate(x, y, z, studio::GridShape::cubic(n), lattice);
}

// The lookup path preserves the same voxel arithmetic as locate(). Only
// center-based region classification is memoized, independent of transport.
SCORE_BOTH inline Voxel locate_cached(double x,double y,double z,
                                      studio::GridShape const& shape,
                                      unsigned char const* region) {
  double coord[3]={x,y,z};
  int idx=0;
  const int dim[3]={shape.nx,shape.ny,shape.nz};
  for(int a=0;a<3;++a) {
    double u=studio::voxel_coordinate(coord[a],shape,a);
    if (!(u>=0. && u<dim[a])) return {-1,0};
    int k=int(u);
    idx=a==0 ? k : (a==1 ? idx*shape.ny+k : idx*shape.nz+k);
  }
  return {idx,int(region[idx])};
}
SCORE_BOTH inline Voxel locate_cached(double x,double y,double z,int n,
                                      unsigned char const* region) {
  return locate_cached(x,y,z,studio::GridShape::cubic(n),region);
}

// Deterministic quadrature for constant loss along a straight chord.
// A neutral particle deposits locally at the post-point. Neither convention
// resolves the unknown physical sub-step path; both are research estimators.
struct Chord {
  double from[3], delta[3], edge[3], increment[3];
  double t;
  studio::GridShape shape;
  int remaining;
  SCORE_BOTH Chord(double const* a, double const* b, bool neutral,
                   studio::GridShape const& grid, bool skip_terminal=false)
      : t(0), shape(grid), remaining(grid.nx+grid.ny+grid.nz+4) {
    for(int j=0;j<3;++j) {
      from[j]=neutral ? b[j] : a[j];
      delta[j]=b[j]-from[j];
      const double u=studio::voxel_coordinate(from[j],shape,j);
      if(delta[j]==0) {edge[j]=2; increment[j]=2;}
      else {
        double boundary=(delta[j]>0 ? floor(u)+1 : ceil(u)-1);
        const double w=shape.spacing(j);
        const double gap=(boundary-u)*w;
        // With a nonzero displacement the next face is in the direction
        // of travel. A quotient >= 1 cannot shorten a step on [0,1].
        // Compare the same rounded numerator before paying for division.
        if(skip_terminal && (delta[j]>0 ? gap>=delta[j] : gap<=delta[j])) {
          edge[j]=increment[j]=2.;
          continue;
        }
        edge[j]=gap/delta[j];
        increment[j]=w/fabs(delta[j]);
      }
    }
  }
  // Source compatibility for legacy callers that only know n.
  SCORE_BOTH Chord(double const* a, double const* b, bool neutral, int n)
      : Chord(a, b, neutral, studio::GridShape::cubic(n)) {}
  SCORE_BOTH bool next(Voxel& v,double& fraction,Lattice lattice = {},
                       unsigned char const* region=nullptr) {
    while(t<1.) {
      if (--remaining<0) { v={-1,0}; fraction=0; t=1.; return true; }
      double end=1.;
      for(int j=0;j<3;++j) if(edge[j]<end) end=edge[j];
      // Merge roundoff at the terminal surface (300 increments can drift).
      if (1.0-end<1e-13) end=1.;
      for(int j=0;j<3;++j) if(edge[j]<=end) edge[j]+=increment[j];
      if (end<=t) continue;
      double q[3];
      for(int j=0;j<3;++j) {
        q[j]=from[j]+0.5*(end+t)*delta[j];
        const double h=shape.half(j);
        // Assign exact outer-surface endpoints to the adjacent water voxel.
        if (q[j]>=h-1e-10 && q[j]<=h+1e-8) q[j]=h-1e-9;
        if (q[j]<-h && q[j]>=-h-1e-8) q[j]=-h;
      }
      v=region ? locate_cached(q[0],q[1],q[2],shape,region)
               : locate(q[0],q[1],q[2],shape,lattice);
      fraction=end-t;
      t=end;
      return true;
    }
    return false;
  }
};
// Exact precondition for skipping slab intersection. No epsilon or rounding.
inline bool full_centered_box(studio::GridShape const& ct,studio::DoseGrid const& mesh) {
  for(int i=0;i<3;++i) {
    double half=ct.half(i);
    if(mesh.lo[i]!=-half || mesh.hi[i]!=half || mesh.center[i]!=0.
       || std::signbit(mesh.center[i])) return false;
  }
  return true;
}

// Traverse the scored part of the actual step, independently of the native
// material boundaries. The extra cell records only the out-of-box fraction.
struct DoseChord {
  double a[3]{}, b[3]{};
  double inside;
  int outside;
  Chord segment;
  SCORE_BOTH DoseChord(double const* p, double const* q, bool neutral,
                       studio::GridShape const& ct, studio::DoseGrid const& mesh)
    : inside(mesh.clip(p,q,neutral,ct,a,b)),
      outside(inside < 1. ? int(mesh.shape.count()) : -1),
      segment(a,b,false,mesh.shape) {}
  SCORE_BOTH bool next(int& index, double& fraction) {
    if (outside >= 0) {
      index = outside;
      outside = -1;
      fraction = 1.-inside;
      return true;
    }
    Voxel item;
    if (inside <= 0. || !segment.next(item,fraction)) return false;
    index = item.index;
    fraction *= inside;
    return true;
  }
};
#undef SCORE_BOTH

struct Batch {
  double edep[4]; // MeV, unweighted unit-weight source
  unsigned long long hits, outside;
};
namespace lattice_points {struct Set;}
struct Grid {
  double* energy;
  Batch* batches;
  int bins;
  int batch_count;
  int event;
  int launches;
  bool split;
  Lattice lattice;
  bool host_only=false;
  int shards=1;
  bool cache_regions=false;
  unsigned char* regions=nullptr;
  bool fused=false;
  void* before=nullptr;
  Attenuation* transmission=nullptr;
  Attenuation* gpu_transmission=nullptr;
  int const* device_event=nullptr;
  unsigned* device_launches=nullptr;
  lattice_points::Set const* point_set=nullptr;
  // -1 off, 0 record only, positive enables the joint site stopping rule.
  int site_bp=-1;
  int mid_bp=-1;
  bool voxel_rse=false;
  int orbit_bp=-1;
  unsigned reaction_mask=0;
  bool slot_audit=false;
  unsigned pool_primaries=0; // original primaries per independent dose block
  bool history_rng=false;
  unsigned score_path=0;
  // 1 = compact dose, 2 = dose plus raw energy. 0 leaves the legacy path intact.
  int ct_mode=0,ct_primaries=0;
  double ct_mev=0.;
  // Generalised grid contract.  shape is the dose grid (voxel storage order
  // [x][y][z], z fastest); material is the material grid (old CT repeats it).
  // bins stays as the historical sentinel for the water fast paths.
  studio::GridShape shape{};
  studio::GridShape material{};
  double voxel_volume_mm3{1.0};
  bool ct_native{false};
  studio::DoseGrid independent{};
  double* independent_host{};
  int ct_capacity{};
  double* ct_spare{};
  void* ct_clear_stream{};
  bool ct_probed{};
};
namespace celeritas {class CoreParams;}
void install_fused(celeritas::CoreParams const&, Grid*);
void install_score(celeritas::CoreParams const&, Grid*);
void download_score(Grid*, double*, Batch*);
std::size_t snapshot_ct_grid(Grid&,std::size_t);
void release_ct_grid(Grid&);
void prepare_ct_grid(Grid&, int, double*);
void copy_repeated_score(Grid*,double*,bool);
void read_batches(Grid const&, Batch*, int);
