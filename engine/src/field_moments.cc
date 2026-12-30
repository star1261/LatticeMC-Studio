// Matched-volume reduction. R_i is the CPU field at seed i and D_i is an
// unrenormalized GPU minus CPU field. Retain inner products for deleting
// whole source pairs, without constructing a dense voxel covariance matrix.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
void check(bool cond, std::string const& msg) {
  if (!cond) throw std::runtime_error(msg);
}
using Vec = std::vector<double>;
struct Moment {
  std::uint64_t cells=0;
  double total=0, a=0, b=0;
  void add(double const* v, double const* pool, int count) {
    double sum=0, dot=0, sq=0;
    for(int i=0;i<count;++i) {
      sum+=v[i];
      dot+=v[i]*pool[i];
      sq+=v[i]*v[i];
    }
    total+=sum;
    a+=dot;
    b+=sq;
    cells+=count;
  }
};
struct File {
  std::string arm;
  int id;
  std::ifstream stream;
  std::array<std::array<Moment,3>,2> m{};
  File(std::string label,int pair,std::string const& path) :
      arm(std::move(label)), id(pair), stream(path,std::ios::binary) {
    check(bool(stream),"Cannot open input "+path);
  }
  void read(Vec& v) {
    stream.read(reinterpret_cast<char*>(v.data()),v.size()*sizeof(double));
    check(bool(stream),"Truncated volume");
    for(double x:v) if(!(x>=0 && std::isfinite(x))) throw std::runtime_error("Negative or nonfinite deposition");
  }
};

// Disjoint strata. Combine them in the Python analysis to get the whole
// phantom, the central cube and the interlayer band within that cube.
void reduce(File& f,int n,int side,int start,int scale,Vec const& v,Vec const& pool) {
  auto& m=f.m[scale==1 ? 0 : 1];
  int bins=n/scale;
  int z0=std::max(0,(n/2-75)/scale);
  int w=bins-2*z0;
  for(int x=0;x<5/scale;++x) {
    double cx=start+(x+.5)*scale-n/2;
    for(int y=0;y<bins;++y) {
      double cy=std::abs((y+.5)*scale-n/2);
      int q=(x*bins+y)*bins;
      auto update=[&](int part,int offset,int size) {
        if(size) m[part].add(v.data()+q+offset,pool.data()+q+offset,size);
      };
      if(std::abs(cx)>=75 || cy>=75) {
        update(0,0,bins);
      } else {
        bool layer=(std::abs(cy-(side==2?0:20))<10);
        update(0,0,z0);
        update(layer?2:1,z0,w);
        update(0,z0+w,z0);
      }
    }
  }
}

void coarsen(Vec const& v,Vec& out,int n) {
  std::fill(out.begin(),out.end(),0.);
  for(int x=0;x<5;++x) for(int y=0;y<n;++y) {
    auto* dest=out.data()+(y/5)*(n/5);
    auto const* src=v.data()+(x*n+y)*n;
    for(int z=0;z<n;z+=5)
      dest[z/5]+=src[z]+src[z+1]+src[z+2]+src[z+3]+src[z+4];
  }
  for(auto& a:out) a/=125.;
}

void compute(int n,int side,int pairs,int arms,std::string const& manifest) {
  std::uint16_t one=1;
  check(sizeof(double)==8 && *reinterpret_cast<unsigned char*>(&one)==1,
        "Input must be little-endian binary64");
  check((n==300 || n==60) && (side==2 || side==3) && pairs>=3 && pairs<=32 &&
        arms>=2 && arms<=12,"Bad dimensions");
  std::ifstream in(manifest);
  check(bool(in),"Cannot open manifest");
  std::vector<File> files;
  std::vector<std::string> labels;
  for(int group=0;group<arms;++group) for(int i=0;i<pairs;++i) {
    std::string label,path;
    check(bool(std::getline(in,label,'\t')) && bool(std::getline(in,path)) &&
          !label.empty() && label.find_first_not_of("abcdefghijklmnopqrstuvwxyz_0123456789")==std::string::npos,
          "Bad manifest entry");
    if(i==0) {
      check(std::find(labels.begin(),labels.end(),label)==labels.end(),"Repeated arm");
      labels.push_back(label);
    }
    check(label==labels.back() && (group!=0 || label=="reference"),"Bad arm order");
    files.emplace_back(label,i+1,path);
  }
  check(in.peek()==std::char_traits<char>::eof(),"Extra manifest entries");
  // Five adjacent x planes at a time. The 300^3 case with 24 pairs uses
  // about 170 MiB for reference and current slabs. Paths are read in order.
  const int len=5*n*n,small=n*n/25;
  std::vector<Vec> ref(pairs,Vec(len)),diff(pairs,Vec(len)),blocks(pairs,Vec(small));
  Vec total(len),total5(small);
  for(int start=0;start<n;start+=5) {
    for(int arm=0;arm<arms;++arm) {
      auto& current=arm==0 ? ref : diff;
      std::fill(total.begin(),total.end(),0.);
      std::fill(total5.begin(),total5.end(),0.);
      for(int i=0;i<pairs;++i) {
        Vec& v=current[i];
        files.at(arm*pairs+i).read(v);
        if(arm) for(int j=0;j<len;++j) v[j]-=ref[i][j];
        for(int j=0;j<len;++j) total[j]+=v[j];
        coarsen(v,blocks[i],n);
        for(int j=0;j<small;++j) total5[j]+=blocks[i][j];
      }
      for(int i=0;i<pairs;++i) {
        File& f=files[arm*pairs+i];
        reduce(f,n,side,start,1,current[i],total);
        reduce(f,n,side,start,5,blocks[i],total5);
      }
    }
  }
  std::cout<<"arm,pair,step_mm,stratum,cells,sum,a,b\n"<<std::setprecision(17);
  char const* strata[]={"outside","core","layer"};
  for(auto& f:files) {
    check(f.stream.peek()==std::char_traits<char>::eof(),"Extra volume data");
    for(int s=0;s<2;++s) for(int j=0;j<3;++j) {
      auto const& x=f.m[s][j];
      std::cout<<f.arm<<','<<f.id<<','<<(s?5:1)<<','<<strata[j]<<','
               <<x.cells<<','<<x.total<<','<<x.a<<','<<x.b<<'\n';
    }
  }
  check(bool(std::cout),"Output failed");
}
} // namespace

int main(int argc,char** argv) {
  try {
    check(argc==6,"Usage: field_moments bins side pairs arms manifest.tsv");
    compute(std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]),argv[5]);
  } catch(std::exception const& e) {
    std::cerr<<e.what()<<'\n';
    return 2;
  }
}
