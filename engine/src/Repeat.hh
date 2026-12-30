#pragma once
// Independent, serial replicates in a single Geant4/Celeritas context.
// This interface does not change materials, geometry, cuts, or scoring.
#include <charconv>
#include <filesystem>
#include <fstream>
#include <set>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

namespace lattice_repeat {
struct SeedPair { unsigned source; unsigned transport; };
struct Plan {
  std::vector<SeedPair> pairs;
  bool grid=false;
  explicit operator bool() const noexcept { return !pairs.empty(); }
};
inline unsigned number(std::string const& s) {
  unsigned v=0;
  auto end=s.data()+s.size();
  auto read=std::from_chars(s.data(),end,v);
  if(s.empty() || s.size()>10 || s.front()=='0' || read.ec!=std::errc() ||
     read.ptr!=end || !v || v>2147483647u)
    throw std::runtime_error("Invalid repeat seed or count");
  return v;
}
inline std::string name(std::size_t i) {
  return std::string("draw-")+(i<9?"0":"")+std::to_string(i+1);
}
inline Plan read(std::string const& count,unsigned first,long transport,bool grid) {
  namespace fs=std::filesystem;
  auto n=number(count);
  if(n>32 || fs::is_symlink("seeds.csv") || !fs::is_regular_file("seeds.csv") ||
      fs::file_size("seeds.csv")>1024 || fs::exists("draws.csv"))
    throw std::runtime_error("Invalid replicate configuration or reused directory");
  std::ifstream f("seeds.csv");
  std::string line;
  auto get=[&]() {
    if(!std::getline(f,line))throw std::runtime_error("Missing seed pair");
    if(!line.empty() && line.back()=='\r')line.pop_back();
  };
  get();
  if(line!="source_seed,transport_seed")throw std::runtime_error("Unexpected seed header");
  Plan q;
  q.grid=grid;
  std::set<unsigned> used;
  for(unsigned i=0;i<n;++i) {
    get();
    auto p=line.find(',');
    if(p==std::string::npos || fs::exists(name(i)) || fs::is_symlink(name(i)))
      throw std::runtime_error("Unexpected repeat output or missing transport seed");
    auto a=number(line.substr(0,p)),b=number(line.substr(p+1));
    if(!used.insert(a).second || !used.insert(b).second || (!i && (a!=first || b!=transport)))
      throw std::runtime_error("Unexpected or reused seed");
    q.pairs.push_back({a,b});
  }
  if(std::getline(f,line) || !f.eof())throw std::runtime_error("Unexpected extra seeds");
  return q;
}

// Only the serial GPU executable is permitted to enter per-draw folders. Its
// graph and all transfers are synchronized before the current path changes.
struct Folder {
  std::filesystem::path base;
  explicit Folder(std::size_t i):base(std::filesystem::current_path()) {
    auto p=base/name(i);
    if(!std::filesystem::create_directory(p))
      throw std::runtime_error("Refusing to overwrite existing draw");
    std::filesystem::current_path(p);
  }
  Folder(Folder const&)=delete;
  Folder& operator=(Folder const&)=delete;
  void leave(){
    std::filesystem::current_path(base);
    base.clear();
  }
  ~Folder() noexcept {
    if(!base.empty()) {
      std::error_code e;
      std::filesystem::current_path(base,e);
    }
  }
};
} // namespace lattice_repeat
