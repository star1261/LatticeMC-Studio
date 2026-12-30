#pragma once
#include "Score.hh"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

// Statistical blocks always contain 50 packets. At 8 vertices one block
// contains 480,000 photons, balanced over directions and lattice vertices.
struct Checkpoint {
  int blocks;
  std::array<double,3> rse;
  int streak;
  std::uint64_t source;
  double elapsed;
};

inline Checkpoint measure(std::vector<Batch> const& batch, int events, int per_event,
                          std::vector<std::uint64_t> const& hashes, int goal_bp,
                          int previous, double seconds) {
  if ((per_event!=1 && per_event!=50) || events*per_event%100!=0 ||
      events*per_event<600 || events>static_cast<int>(batch.size())
      || events*per_event>static_cast<int>(hashes.size()))
    throw std::runtime_error("Invalid precision checkpoint");
  int stride=50/per_event;
  int n=events/stride;
  Checkpoint r{n,{},0,14695981039346656037ULL,seconds};
  for (int i=0;i<events*per_event;++i) {
    if (!hashes[i]) throw std::runtime_error("Source packet missing");
    r.source=(r.source^hashes[i])*1099511628211ULL;
  }
  bool pass=true;
  for (int g=1;g<=3;++g) {
    double mean=0., m2=0.;
    for (int i=0;i<n;++i) {
      double x=0.;
      for (int j=i*stride;j<(i+1)*stride;++j) {
        auto const& b=batch[j];
        if (!b.hits || b.outside || !std::isfinite(b.edep[g]) || b.edep[g]<0)
          throw std::runtime_error("Bad batch at checkpoint");
        x+=b.edep[g];
      }
      double diff=x-mean;
      mean+=diff/(i+1);
      m2+=diff*(x-mean);
    }
    r.rse[g-1]=mean>0 ? std::sqrt(std::max(0.,m2)/(n*(n-1)))/mean :
                         std::numeric_limits<double>::infinity();
    pass=pass && r.rse[g-1]<=goal_bp/10000.;
  }
  if (pass) r.streak=previous+1;
  return r;
}
