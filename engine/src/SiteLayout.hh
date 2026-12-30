#pragma once
// One read-only list of existing dose voxels per lattice sphere.
// Cubic order: vertices, x edges, y edges, z edges. HCP order: vertices,
// same-layer nearest-neighbour edges, cross-layer edges. Match sites.py.
#include "Hcp.hh"
#include "PointSet.hh"
#include "Score.hh"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace lattice_sites {
struct Range {
  int begin,end,region;
};
struct Layout {
  std::vector<Range> ranges;
  std::vector<int> indices;
};

inline std::vector<hcp::Sphere> centers(Lattice const& c) {
  std::vector<hcp::Sphere> sites;
  int side=c.side;
  double d=c.spacing;
  if(side==19) {
    for(int i=0;i<19;++i) sites.push_back({hcp::center(i,d),1});
    for(int r:{2,3}) for(int i=0;i<19;++i) for(int j=i+1;j<19;++j) {
      auto a=hcp::center(i,d),b=hcp::center(j,d);
      if(std::abs(hcp::distance2(a,b)-d*d)>1.e-8 || (a.y==b.y ? 2 : 3)!=r) continue;
      sites.push_back({{.5*(a.x+b.x),.5*(a.y+b.y),.5*(a.z+b.z)},r});
    }
  } else if(side==2 || side==3) {
    for(int axis=-1;axis<3;++axis) {
      int nx=side-(axis==0),ny=side-(axis==1),nz=side-(axis==2);
      for(int i=0;i<nx;++i) for(int j=0;j<ny;++j) for(int k=0;k<nz;++k)
        sites.push_back({{(i-.5*(nx-1))*d,(j-.5*(ny-1))*d,(k-.5*(nz-1))*d},
                         axis<0 ? 1 : (axis==1 ? 3 : 2)});
    }
  }
  if(sites.size()!=(side==19 ? 79u : (side==2 ? 20u : 81u)))
    throw std::runtime_error("Unsupported site geometry");
  return sites;
}

// Irregular layouts have no preferred layer or neighbor relation. For each
// center record three disjoint volumes, in increasing radius order. Keep the
// common storage labels 1/2/3 only for compatibility with the transport code.
// All radii are physical millimetres, so arbitrary shapes and anisotropic
// spacing work; a voxel belongs to the same band as in assign_regions().
constexpr int max_local_scores=3*64;
static_assert(max_local_scores<=255,"An unsigned voxel label must fit");
inline Layout shells(studio::GridShape const& shape,Lattice const& c,
                     lattice_points::Set const& points) {
  if(c.side!=0 || c.pencil || c.spacing!=26 ||
     c.beam_diameter!=10 || c.roi_diameter!=10)
    throw std::runtime_error("Wrong irregular scoring parameters");
  lattice_points::validate(points);
  Layout result;
  // A separate, host-side enumeration of voxel centers. The cached mask
  // used during transport is checked against this list at every device read.
  const int ny=shape.ny,nz=shape.nz;
  const int dim[3]={shape.nx,shape.ny,shape.nz};
  const double half[3]={shape.half(0),shape.half(1),shape.half(2)};
  const double step[3]={shape.dx,shape.dy,shape.dz};
  const std::size_t cells=shape.count();
  std::vector<std::vector<int>> spans(3*points.size);
  for(int k=0;k<points.size;++k) {
    auto p=points.p[k];
    double const ctr[3]={p.x,p.y,p.z};
    int lo[3],hi[3];
    for(int a=0;a<3;++a) {
      lo[a]=lattice_points::grid_bound(std::floor((ctr[a]-12.5+half[a])/step[a])-1.,dim[a]);
      hi[a]=lattice_points::grid_bound(std::floor((ctr[a]+12.5+half[a])/step[a])+2.,dim[a]);
    }
    for(int i=lo[0];i<hi[0];++i) for(int j=lo[1];j<hi[1];++j) for(int l=lo[2];l<hi[2];++l) {
      const double d=hcp::distance2(
          {shape.center(0,i),shape.center(1,j),shape.center(2,l)},p);
      if(d<=156.25) {
        int band=d<=25. ? 0 : (d<=100. ? 1 : 2);
        spans[band*points.size+k].push_back((i*ny+j)*nz+l);
      }
    }
  }
  for(int j=0;j<int(spans.size());++j) {
    auto const& ids=spans[j];
    if(ids.empty()) throw std::runtime_error("Empty radial mask");
    int start=int(result.indices.size());
    result.indices.insert(result.indices.end(),ids.begin(),ids.end());
    result.ranges.push_back({start,int(result.indices.size()),1+j/points.size});
  }
  auto order=result.indices;
  std::sort(order.begin(),order.end());
  if(order.front()<0 || std::size_t(order.back())>=cells ||
     std::adjacent_find(order.begin(),order.end())!=order.end())
    throw std::runtime_error("Invalid or overlapping radial masks");
  return result;
}
inline Layout shells(int n,Lattice const& c,lattice_points::Set const& points) {
  return shells(studio::GridShape::cubic(n),c,points);
}

inline Layout make(studio::GridShape const& shape,Lattice const& c,
                   lattice_points::Set const* points=nullptr) {
  if(points) return shells(shape,c,*points);
  if(!c.side) throw std::runtime_error("Missing irregular scoring centers");
  if((shape.nx!=120 && shape.nx!=300) || !shape.cubic() ||
     shape.dx!=300.0/shape.nx || c.pencil ||
     !(c.spacing>=20 && c.spacing<=(c.side==19 ? 50 : 60) &&
       c.roi_diameter>=6 && c.roi_diameter<=20 && 2*c.roi_diameter<=c.spacing &&
       int(c.roi_diameter)==c.roi_diameter && int(c.spacing)==c.spacing))
    throw std::runtime_error("Unsupported site grid");
  double r=.5*c.roi_diameter;
  const int dim[3]={shape.nx,shape.ny,shape.nz};
  const double half[3]={shape.half(0),shape.half(1),shape.half(2)};
  const double width[3]={shape.dx,shape.dy,shape.dz};
  const int ny=shape.ny,nz=shape.nz;
  Layout result;
  for(auto const& site:centers(c)) {
    auto a=site.center;
    int start=int(result.indices.size());
    double const center[3]={a.x,a.y,a.z};
    int lower[3],upper[3];
    for(int ax=0;ax<3;++ax) {
      lower[ax]=lattice_points::grid_bound(
          std::floor((center[ax]-r+half[ax])/width[ax])-2.,dim[ax]);
      upper[ax]=lattice_points::grid_bound(
          std::floor((center[ax]+r+half[ax])/width[ax])+3.,dim[ax]);
    }
    for(int i=lower[0];i<upper[0];++i)
      for(int j=lower[1];j<upper[1];++j)
        for(int k=lower[2];k<upper[2];++k) {
          auto dist=hcp::distance2(
              {shape.center(0,i),shape.center(1,j),shape.center(2,k)},a);
          if(dist<=r*r) result.indices.push_back((i*ny+j)*nz+k);
        }
    int end=int(result.indices.size());
    if(start>=end) throw std::runtime_error("Empty site mask");
    result.ranges.push_back({start,end,site.group});
  }
  auto keys=result.indices;
  std::sort(keys.begin(),keys.end());
  if(std::adjacent_find(keys.begin(),keys.end())!=keys.end())
    throw std::runtime_error("Overlapping site masks");
  return result;
}
inline Layout make(int n,Lattice const& c,lattice_points::Set const* points=nullptr) {
  return make(studio::GridShape::cubic(n),c,points);
}
} // namespace lattice_sites
