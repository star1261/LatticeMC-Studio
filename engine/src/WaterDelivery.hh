#pragma once

#include "CounterSource.hh"
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <vector>

namespace water_delivery {
// Little-endian IEEE double, matching the desktop source writer. Energy
// uses the same independent, ordinal-keyed spectrum as the paired driver.
struct Entrance { double x, y, z, dx, dy, dz; };
static_assert(sizeof(Entrance)==48);

class Source {
  std::vector<Entrance> records_;
public:
  void load(std::size_t count) {
    if(!count || count>4800000 || !records_.empty())
      throw std::runtime_error("Invalid water delivery size");
    std::ifstream file("../water.rays", std::ios::binary);
    std::vector<Entrance> rays(count);
    if(!file.read(reinterpret_cast<char*>(rays.data()), count*sizeof(Entrance))
       || file.peek()!=std::ifstream::traits_type::eof() || file.bad())
      throw std::runtime_error("Incomplete or extra entrance records");
    for(auto const& r:rays) {
      double radius2=r.x*r.x+r.y*r.y+r.z*r.z;
      double norm2=r.dx*r.dx+r.dy*r.dy+r.dz*r.dz;
      double inward=r.x*r.dx+r.y*r.dy+r.z*r.dz;
      if(!(std::abs(radius2-270.*270.)<1.e-6 &&
           std::abs(norm2-1.)<1.e-12 && inward<0.))
        throw std::runtime_error("Invalid water entrance ray");
    }
    records_.swap(rays);
  }
  bool active() const {return !records_.empty();}
  lattice_source::Ray get(lattice_source::Parameters const& p, unsigned ordinal) const {
    auto const& r=records_.at(ordinal);
    int i=lattice_source::bin_index(p,ordinal);
    return {r.x,r.y,r.z,r.dx,r.dz,int(p.kev[i]),i,r.dy};
  }
};
} // namespace water_delivery
