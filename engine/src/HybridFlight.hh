#pragma once
// Native CT only. Never base the choice of tracker on the sampled optical
// depth or on the material of a proposed collision.
#include "FlightBands.hh"
#include <cfloat>

#ifdef __CUDACC__
#  define HYBRID_HD __host__ __device__
#else
#  define HYBRID_HD
#endif

namespace lattice_gamma {
inline constexpr double delta_min_mev = .15;

// A single energy interval can have multiple winners. Do not interpolate
// endpoint maxima or assume that an endpoint winner stays on top.
template<unsigned N>
struct MajorantRows {
  static_assert(studio::media<=256);
  unsigned short size[N-1]{};
  unsigned char row[N-1][studio::media]{};

  explicit MajorantRows(FlightBand<N> const& band,unsigned count) {
    if (!count || count>studio::media) throw std::runtime_error("Invalid CT material count");
    for (unsigned i=0;i+1<N;++i) {
      double floor=0.,ceiling[studio::media];
      for (unsigned m=0;m<count;++m) {
        // Evaluate the same rounded linear expression at f=0 and f=1.
        // For f in [0,1], multiplication by a fixed signed slope followed
        // by addition is monotone even with binary64 rounding.
        double a=band.value(band.mu,{i,0.},m);
        double b=band.value(band.mu,{i,1.},m);
        if (!(a>0. && b>0. && std::isfinite(a) && std::isfinite(b)))
          throw std::runtime_error("Invalid CT attenuation interval");
        floor=std::fmax(floor,std::fmin(a,b));
        ceiling[m]=std::fmax(a,b);
      }
      for (unsigned m=0;m<count;++m)
        if (ceiling[m]>=floor) row[i][size[i]++]=static_cast<unsigned char>(m);
      if (!size[i]) throw std::runtime_error("Empty CT majorant");
    }
  }
  HYBRID_HD double maximum(FlightBand<N> const& band,Segment at,unsigned count) const {
    // The original log-knot tie-break may extrapolate by a few ulps.
    // Outside the certified interval, fall back to every registered row.
    bool bounded=at.fraction>=0. && at.fraction<=1.;
    unsigned n=bounded ? size[at.i] : count;
    double result=0.;
    for (unsigned j=0;j<n;++j) {
      unsigned m=bounded ? row[at.i][j] : j;
      double v=band.value(band.mu,at,m);
      if (!(v>0. && v<=DBL_MAX)) return -1.;
      result=v>result ? v : result;
    }
    return result;
  }
};
struct HybridBounds {
  MajorantRows<41> low;
  MajorantRows<51> high;
  HybridBounds(FlightBands const& bands,unsigned count)
    :low(bands.low,count),high(bands.high,count) {}
};
} // namespace lattice_gamma
#undef HYBRID_HD
