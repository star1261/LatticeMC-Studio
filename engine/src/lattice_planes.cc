// Independent reader for centered cubic water in x,y,z order, z contiguous.
// Keep raw in-plane pixels. Average parallel slabs in y, not neighboring x,z.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include "Symmetry.hh"

namespace {
void check(bool ok,char const* what) {
  if (!ok) throw std::runtime_error(what);
}

struct Pair {double sum=0.; unsigned n=0;
  void add(double v){sum+=v;++n;}
  double avg() const {check(n>0,"No voxel in bin"); return sum/n;}
};

// Union of the cylinders through the peaks for profiles along X, Y and Z.
// Several distinct HCP peaks have identical projections on a transverse plane.
using Projections=std::array<std::vector<unsigned char>,3>;
Projections hcp_projections(std::vector<double> const& pos,double d,double radius) {
  const int n=static_cast<int>(pos.size());
  Projections mask;
  for(auto& m:mask) m.resize(n*n,0);
  auto peak=[&](double x,double y,double z) {
    for(int i=0;i<n;++i) for(int j=0;j<n;++j) {
      const double dx=pos[i]-x,dy=pos[i]-y,dz=pos[j]-z,dyj=pos[j]-y;
      if(dy*dy+dz*dz<=radius*radius) mask[0][i*n+j]=1;
      if(dx*dx+dz*dz<=radius*radius) mask[1][i*n+j]=1;
      if(dx*dx+dyj*dyj<=radius*radius) mask[2][i*n+j]=1;
    }
  };
  const double a=std::sqrt(3.)*d/6, h=std::sqrt(2./3)*d;
  peak(0.,0.,0.);
  for(double x:{-d,d}) {
    peak(x,0.,0.);
    peak(x/2,0.,3*a);
    peak(x/2,0.,-3*a);
  }
  for(double y:{-h,h}) {
    peak(0.,y,-2*a);
    peak(0.,y,4*a);
    for(double x:{-d,d}) {
      peak(x/2,y,a);
      peak(x,y,-2*a);
    }
  }
  return mask;
}

void read(int bins,int side,double pitch,double radius,std::string const& file,std::string const& prefix,bool packed) {
  const bool hcp=side==19;
  check((bins==300 || bins==120) && (side==2 || side==3 || hcp),"Unsupported water grid");
  check(20<=pitch && pitch<=60 && radius>0 && radius<.5*pitch,"Invalid lattice");
  check(!hcp || (pitch<=50 && pitch==std::floor(pitch)),"Invalid HCP spacing");
  check(!hcp || !packed,"HCP19 does not have cubic symmetry");
  std::ifstream in(file,std::ios::binary);
  check(bool(in),"Cannot open volume");
  const int n=bins;
  const double width=300./n;
  const double extent=hcp ? 75. : std::max(75.,(side-1)*pitch*.5+25.);
  const int half=static_cast<int>(std::ceil(extent/width));
  const int points=2*half;
  const double depth=width*(hcp ? 2 : (bins==300 ? 4 : 2));
  const double vertexY=side==2 ? pitch/2 : 0;
  // A pair of adjacent voxel centers averages to an integral multiple of
  // width. Report the sampled centroid, not the nominal HCP mid-layer.
  const double valleyY=hcp ? std::round(std::sqrt(2./3)*pitch/(2*width))*width
                           : (side==2 ? 0 : pitch/2);
  std::vector<double> pos(n),d2(n);
  std::vector<int> slab(n,-1);
  for(int i=0;i<n;++i) {
    double p=pos[i]=(i-n*.5+.5)*width;
    if(!hcp) {
      double dv=300.;
      for (int v=0;v<side;++v)
        dv=std::min(dv,std::abs(p-(v-(side-1)*.5)*pitch));
      d2[i]=dv*dv;
    }
    auto inside=[&](double center){
      double t=std::abs(p)-center;
      return t>=-depth*.5 && t<depth*.5;
    };
    if(inside(vertexY)) slab[i]=0;
    if(inside(valleyY)) {
      check(slab[i]<0,"Overlapping slabs");
      slab[i]=1;
    }
  }
  const auto projected=hcp ? hcp_projections(pos,pitch,radius) : Projections{};
  std::vector<Pair> map(2*points*points),line(3*n);
  std::vector<double> plane(n*n);
  std::vector<double> folded;
  if(packed) {
    folded.resize(lattice_symmetry::count(n));
    in.read(reinterpret_cast<char*>(folded.data()),sizeof(double)*folded.size());
    check(bool(in),"Truncated symmetry field");
  }
  double total=0.;
  auto inside=[&](int i){return std::abs(i+.5-n*.5)<half;};
  for(int x=0;x<n;++x) {
    if(!packed) {
      in.read(reinterpret_cast<char*>(plane.data()),sizeof(double)*plane.size());
      check(bool(in),"Truncated grid");
    }
    for(int y=0;y<n;++y) {
      const bool take=slab[y]>=0 && inside(x);
      const int offset=(slab[y]*points+(x-n/2+half))*points;
      for(int z=0;z<n;++z) {
        double e=packed?folded[lattice_symmetry::index(x,y,z,n)]:plane[y*n+z];
        check(std::isfinite(e) && e>=0.,"Invalid energy");
        total+=e;
        if(take && inside(z)) map[offset+z-n/2+half].add(e);
        if(hcp ? projected[0][y*n+z] : d2[y]+d2[z]<=radius*radius) line[x].add(e);
        if(hcp ? projected[1][x*n+z] : d2[x]+d2[z]<=radius*radius) line[n+y].add(e);
        if(hcp ? projected[2][x*n+y] : d2[x]+d2[y]<=radius*radius) line[2*n+z].add(e);
      }
    }
  }
  check(in.peek()==std::char_traits<char>::eof(),"Extra grid data");
  check(!hcp || (map[0].n==2 && map[points*points].n==4),"Incorrect HCP slab sampling");
  std::ofstream profile(prefix+"-lines.csv");
  profile<<"axis,mm,voxels,mean_MeV\n"<<std::setprecision(16);
  for(int k=0;k<3;++k) for(int i=0;i<n;++i) {
    auto const& val=line[k*n+i];
    profile<<"xyz"[k]<<','<<pos[i]<<','<<val.n<<','<<val.avg()<<'\n';
  }
  std::ofstream planes(prefix+"-planes.f64",std::ios::binary);
  for(int k=0;k<2;++k) {
    const int base=k*points*points;
    for(int i=0;i<points*points;++i) {
      auto const& bin=map[base+i];
      double mean=bin.avg();
      check(bin.n==map[base].n,"Inconsistent averaging");
      planes.write(reinterpret_cast<char const*>(&mean),sizeof(mean));
    }
  }
  profile.close();
  planes.close();
  check(planes.good() && profile.good(),"Write error");
  std::cout<<std::setprecision(16)<<total<<" "<<points<<" "<<width<<" "
           <<depth<<" "<<vertexY<<" "<<valleyY<<" "<<map[0].n<<" "
           <<map[points*points].n<<"\n";
}
}

int main(int argc,char** argv) {
  if (argc!=7 && !(argc==8 && std::string(argv[7])=="--symmetry")) {
    std::cerr<<"Usage: lattice_planes bins side pitch_mm radius_mm energy.f64 outputPrefix [--symmetry]\n";
    return 1;
  }
  try{
    read(std::stoi(argv[1]),std::stoi(argv[2]),std::stod(argv[3]),std::stod(argv[4]),argv[5],argv[6],argc==8);
  } catch(std::exception const& e){
    std::cerr<<e.what()<<'\n';
    return 2;
  }
}
