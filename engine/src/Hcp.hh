#pragma once
// Explicit A/B/A cluster. y is normal to the hexagonal x,z layers.
// The central layer and its two adjacent layers are symmetric about y=0.
#include <cmath>
#include <stdexcept>
#include "GridShape.hh"
#ifdef __CUDACC__
# define HCP_BOTH __host__ __device__ inline
#else
# define HCP_BOTH inline
#endif
namespace hcp {
struct Point {double x,y,z;};
struct Sphere {Point center; int group;};
struct Layout {
  Sphere sites[79];
  double limit;
  double radius2;
};
HCP_BOTH Point center(int i,double d) {
  constexpr double rt3=1.732050807568877293527446341505872;
  constexpr double height=0.816496580927726032732428024901964;
  if(i==0) return {0.,0.,0.};
  if(i<=2) return {i==1?-d:d,0.,0.};
  if(i<7) return {(i>=5?.5:-.5)*d,0.,(i%2?-.5:.5)*rt3*d};
  double y=(i<13?-height:height)*d;
  switch((i-7)%6) {
    case 0: return {-.5*d,y,d*rt3/6.};
    case 1: return { .5*d,y,d*rt3/6.};
    case 2: return {0.,y,-d*rt3/3.};
    case 3: return {0.,y,2.*d*rt3/3.};
    case 4: return {-d,y,-d*rt3/3.};
    default:return { d,y,-d*rt3/3.};
  }
}
HCP_BOTH double square(double v) {return v*v;}
HCP_BOTH double distance2(Point a,Point b) {
  return square(a.x-b.x)+square(a.y-b.y)+square(a.z-b.z);
}
inline Layout make(double d,double roi) {
  if(!(d>=20 && d<=50 && roi>=6 && roi<=20 && 2*roi<=d && int(d)==d && int(roi)==roi))
    throw std::runtime_error("Unexpected HCP geometry");
  Layout a{};
  a.limit=1.16*d+.5*roi;
  a.radius2=.25*roi*roi;
  int k=0,across=0;
  for(int i=0;i<19;++i) a.sites[k++]={center(i,d),1};
  for(int i=0;i<19;++i) for(int j=0;j<i;++j) {
    auto u=center(i,d),v=center(j,d);
    if(std::abs(distance2(u,v)-d*d)>1.e-8) continue;
    if(k>=79) throw std::runtime_error("HCP site capacity");
    bool gap=u.y!=v.y;
    across+=gap;
    a.sites[k++]={{.5*(u.x+v.x),.5*(u.y+v.y),.5*(u.z+v.z)},gap?3:2};
  }
  if(k!=79 || across!=30) throw std::runtime_error("HCP connectivity");
  for(int i=0;i<k;++i) for(int j=0;j<i;++j)
    if(distance2(a.sites[i].center,a.sites[j].center)+1.e-8<roi*roi)
      throw std::runtime_error("Overlapping HCP regions");
  return a;
}
HCP_BOTH unsigned char classify(Layout const& a,int i,int n) {
  double w=300./n;
  Point v{(i/(n*n)-n/2+.5)*w,((i/n)%n-n/2+.5)*w,(i%n-n/2+.5)*w};
  if(fabs(v.x)>a.limit || fabs(v.y)>a.limit || fabs(v.z)>a.limit) return 0;
  for(int j=0;j<79;++j)
    if(distance2(v,a.sites[j].center)<=a.radius2)
      return static_cast<unsigned char>(a.sites[j].group);
  return 0;
}
HCP_BOTH unsigned char classify(Layout const& a,int i,studio::GridShape const& shape) {
  const int ny=shape.ny,nz=shape.nz;
  Point v{shape.center(0,i/(ny*nz)),shape.center(1,(i/nz)%ny),shape.center(2,i%nz)};
  if(fabs(v.x)>a.limit || fabs(v.y)>a.limit || fabs(v.z)>a.limit) return 0;
  for(int j=0;j<79;++j)
    if(distance2(v,a.sites[j].center)<=a.radius2)
      return static_cast<unsigned char>(a.sites[j].group);
  return 0;
}
}
#undef HCP_BOTH
