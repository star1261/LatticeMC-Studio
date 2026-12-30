#pragma once
// Research layout for the two linear photon bands only. Coordinates and values
// come from the original tables. The low energy spline/atom path is unchanged.
#include "GeneralGamma.hh"
#include <stdexcept>

#ifdef __CUDACC__
#  define FLIGHT_HD __host__ __device__
#else
#  define FLIGHT_HD
#endif
namespace lattice_gamma {
struct Segment {
  unsigned i;
  double fraction;
};

template<unsigned N>
struct FlightBand {
  // The five high mantissa bits and exponent give an initial knot for
  // positive binary64 energy in [0.125,16). Never quantize interpolation.
  static constexpr unsigned base=1020*32, bins=7*32;
  unsigned char lower[bins];
  double energy[N],log_min,inv_width;
  double mu[N][studio::media];
  double cdf1[N][studio::media],cdf2[N][studio::media];

  void import_row(unsigned m,Band<N> const& b) {
    static_assert(N>1 && N<=256);
    if (m==0) {
      log_min=b.log_min;
      inv_width=b.inv_width;
      for (unsigned i=0;i<N;++i) {
        energy[i]=b.grid[i].mev;
        if (!(std::isfinite(energy[i]) && energy[i]>0 &&
              (!i || energy[i]>energy[i-1])))
          throw std::runtime_error("Invalid photon band");
      }
      unsigned j=0;
      for (unsigned k=0;k<bins;++k) {
        std::uint64_t bits=std::uint64_t(base+k)<<47;
        double e;
        std::memcpy(&e,&bits,sizeof(e));
        while (j+2<N && energy[j+1]<e) ++j;
        lower[k]=static_cast<unsigned char>(j);
      }
    }
    if (!same_bits(log_min,b.log_min) || !same_bits(inv_width,b.inv_width))
      throw std::runtime_error("Incompatible photon band scaling");
    for (unsigned i=0;i<N;++i) {
      auto const& r=b.grid[i];
      if (!same_bits(energy[i],r.mev))
        throw std::runtime_error("Incompatible photon knots");
      mu[i][m]=r.mu;
      cdf1[i][m]=r.cdf1;
      cdf2[i][m]=r.cdf2;
    }
  }

  FLIGHT_HD Segment locate(double e) const {
    std::uint64_t bits;
#if defined(__CUDA_ARCH__)
    bits=static_cast<std::uint64_t>(__double_as_longlong(e));
#else
    std::memcpy(&bits,&e,sizeof(e));
#endif
    unsigned k=static_cast<unsigned>(bits>>47)-base;
    unsigned i=k<bins ? lower[k] : 0;
    while (i+2<N && e>energy[i+1]) ++i;
    // At a knot the original logarithm may select either neighbouring
    // interval. Preserve that exact tie break, including its last bit.
    if (e==energy[i] || e==energy[i+1]) {
      int j=int((log(e)-log_min)*inv_width);
      i=j<0 ? 0u : j>int(N-2) ? N-2 : unsigned(j);
      if (i>0 && e<energy[i]) --i;
      if (i+2<N && e>energy[i+1]) ++i;
    }
    return {i,(e-energy[i])/(energy[i+1]-energy[i])};
  }
  FLIGHT_HD double value(double const (&v)[N][studio::media],Segment s,unsigned m) const {
    double a=v[s.i][m];
    return a+s.fraction*(v[s.i+1][m]-a);
  }
  FLIGHT_HD Prob lookup(Segment s,unsigned m,bool high) const {
    return {value(mu,s,m),value(cdf1,s,m),value(cdf2,s,m),high};
  }
};

struct FlightBands {
  FlightBand<41> low;
  FlightBand<51> high;
  explicit FlightBands(Tables const& t) {
    if (!t.count || t.count>studio::media)
      throw std::runtime_error("Invalid material count");
    for (unsigned m=0;m<t.count;++m) {
      low.import_row(m,t.medium[m].low);
      high.import_row(m,t.medium[m].high);
    }
  }
  FLIGHT_HD Prob lookup(Tables const& t,unsigned m,double e) const {
    if (e<.15) return t.medium[m].soft.compute(e);
    return e<t.pair_threshold ? low.lookup(low.locate(e),m,false)
                              : high.lookup(high.locate(e),m,true);
  }
};
} // namespace lattice_gamma
#undef FLIGHT_HD
