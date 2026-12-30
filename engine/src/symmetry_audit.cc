// Independent CPU scatter audit of the packed CUDA gather. Additional
// two-pass, paired field moments avoid a dense covariance matrix.
#include "Symmetry.hh"
#include "Score.hh"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
namespace sym=lattice_symmetry;
using Vec=std::vector<double>;
void verify(bool ok,char const* s) {
  if(!ok) throw std::runtime_error(s);
}
Vec load(std::string const& name,int count) {
  std::ifstream input(name,std::ios::binary);
  verify(bool(input),"Cannot open volume");
  Vec v(count);
  input.read(reinterpret_cast<char*>(v.data()),count*sizeof(double));
  verify(bool(input) && input.peek()==std::char_traits<char>::eof(),"Invalid size");
  for(double x:v) if(!(x>=0 && std::isfinite(x))) throw std::runtime_error("Invalid energy");
  return v;
}
struct GridMap {
  std::vector<int> index;
  std::vector<unsigned char> times,area;
  int diag=0;
  std::array<int,6> size{};
  GridMap(int n,Lattice lattice):index(n*n*n),times(sym::count(n)),area(n*n*n) {
    std::vector<unsigned char> groups(times.size(),99);
    double width=300./n;
    auto center=[&](int i){return (i+.5-n*.5)*width;};
    int k=0;
    for(int x=0;x<n;++x) for(int y=0;y<n;++y) for(int z=0;z<n;++z,++k) {
      auto a=center(x),b=center(y),c=center(z);
      int region=locate(a,b,c,n,lattice).region;
      if(!region) {
        if(std::max({std::abs(a),std::abs(b),std::abs(c)})>=75.) region=4;
        else if(std::abs(std::abs(b)-(lattice.side==2?0.:lattice.spacing*.5))<10.) region=5;
      }
      int j=index[k]=sym::index(x,y,z,n);
      ++times[j];
      ++size[region];
      if(groups[j]==99) groups[j]=region;
      verify(groups[j]==region,"Symmetry does not preserve scoring masks");
      area[k]=region;
    }
    for(auto ncopy:times) {
      verify(ncopy==8 || ncopy==16,"Orbit multiplicity is wrong");
      diag+=ncopy==8;
    }
    verify(diag==n*n/4,"Unexpected diagonal count");
  }
  Vec fold(Vec const& src) const {
    Vec out(times.size());
    for(std::size_t k=0;k<src.size();++k) out[index[k]]+=src[k];
    for(std::size_t j=0;j<out.size();++j) out[j]/=times[j];
    return out;
  }
};
void audit(GridMap const& m,std::string const& rawfile,std::string const& packedfile) {
  auto raw=load(rawfile,m.index.size());
  auto packed=load(packedfile,m.times.size());
  auto truth=m.fold(raw);
  double worst=0.,scaled=0.;
  for(std::size_t j=0;j<packed.size();++j) {
    double d=std::abs(packed[j]-truth[j]);
    worst=std::max(worst,d);
    scaled=std::max(scaled,d/std::max(1.e-20,truth[j]));
  }
  std::array<double,4> a{},b{};
  for(std::size_t k=0;k<raw.size();++k) {
    int region=m.area[k]>3 ? 0 : m.area[k];
    a[region]+=raw[k];
    b[region]+=packed[m.index[k]];
  }
  std::cout<<"cells,orbit8,orbit16,max_abs_mev,max_rel,other,target,within,between\n"
           <<truth.size()<<','<<m.diag<<','<<truth.size()-m.diag<<','<<worst<<','<<scaled;
  for(int k=0;k<4;++k) {
    verify(std::abs(a[k]-b[k])<=1.e-9*std::max(a[k],1.),"Region changed");
    std::cout<<','<<b[k];
  }
  std::cout<<'\n';
  verify(scaled<=1.e-12 && worst<=1.e-9,"Invalid orbit average");
}
struct Terms {double sr=0.,sp=0.,ar=0.,br=0.,ap=0.,bp=0.;};
void study(GridMap const& m,std::string const& list) {
  std::ifstream f(list);
  std::vector<std::string> names;
  std::string path;
  Vec sum(m.index.size());
  while(std::getline(f,path)) {
    verify(!path.empty() && names.size()<64,"Invalid manifest");
    auto v=load(path,sum.size());
    names.push_back(path);
    for(std::size_t k=0;k<v.size();++k) sum[k]+=v[k];
  }
  verify(f.eof() && names.size()>=3,"Missing independent fields");
  auto pool=m.fold(sum);
  std::cout<<"pair,stratum,cells,sum_raw,sum_projected,a_raw,b_raw,a_projected,b_projected\n";
  int id=0;
  for(auto const& name:names) {
    auto v=load(name,sum.size());
    auto proj=m.fold(v);
    std::array<Terms,6> t{};
    for(std::size_t k=0;k<v.size();++k) {
      auto& s=t[m.area[k]];
      int j=m.index[k];
      double a=v[k],b=proj[j];
      s.sr+=a; s.sp+=b;
      s.ar+=a*sum[k]; s.br+=a*a;
      s.ap+=b*pool[j]; s.bp+=b*b;
    }
    ++id;
    for(int i=0;i<6;++i) {
      auto const& q=t[i];
      std::cout<<id<<','<<i<<','<<m.size[i]<<','<<q.sr<<','<<q.sp<<','<<q.ar<<','
               <<q.br<<','<<q.ap<<','<<q.bp<<'\n';
    }
  }
}
}
int main(int argc,char** argv) {
  try {
    std::uint16_t endian=1;
    verify(sizeof(double)==8 && *reinterpret_cast<unsigned char*>(&endian)==1,"Need little-endian binary64");
    verify(argc==7 || argc==8,"Usage: symmetry_audit check bins side pitch roi raw packed | moments bins side pitch roi list");
    int n=std::stoi(argv[2]);
    Lattice l;
    l.side=std::stoi(argv[3]); l.spacing=std::stoi(argv[4]); l.roi_diameter=std::stoi(argv[5]);
    verify((n==120 || n==300 || n==24) && (l.side==2 || l.side==3) && l.spacing>=20 &&
           l.spacing<=60 && l.roi_diameter>=6 && l.roi_diameter<=20 &&
           l.roi_diameter*2<=l.spacing,"Unexpected geometry");
    GridMap m(n,l);
    std::cout<<std::setprecision(17);
    std::string task=argv[1];
    if(task=="check" && argc==8) audit(m,argv[6],argv[7]);
    else if(task=="moments" && argc==7) study(m,argv[6]);
    else throw std::runtime_error("Invalid command");
    verify(bool(std::cout),"Output failed");
  } catch(std::exception const& e) {
    std::cerr<<e.what()<<'\n';return 2;
  }
}
