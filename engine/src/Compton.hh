#pragma once
// GPU formulation of the free electron Klein-Nishina Compton model.
// Uses the same random-input convention and basis as the Geant4 11.4.3
// standard EM model. See docs/photon-port.md for scope and attribution.
#include <cmath>
#ifdef __CUDACC__
#  define LG_KN __host__ __device__
#else
#  define LG_KN
#endif

namespace lattice_kn {
struct Vector {
  double x,y,z;
  LG_KN Vector unit() const {
    double r=1./sqrt(x*x+y*y+z*z);
    return {x*r,y*r,z*r};
  }
};
struct Params {
  double mass,cutoff,twopi,activation;
};
struct Input {
  Vector axis;
  double mev;
};
struct Output {
  Vector photon,electron;
  double photon_mev,electron_mev,local_mev;
  int attempts;
};
// The transverse basis is fixed for an incident photon parallel or
// antiparallel to Z. Rotation about the photon direction must use the
// same basis to reproduce individual tracks with equal random inputs.
LG_KN inline Vector scatter(Vector axis,double x,double y,double z) {
  double t=axis.x*axis.x+axis.y*axis.y;
  if (t>0.) {
    double u=sqrt(t);
    return {(axis.x*axis.z*x-axis.y*y)/u+axis.x*z,
            (axis.y*axis.z*x+axis.x*y)/u+axis.y*z,
            axis.z*z-u*x};
  }
  return axis.z<0 ? Vector{-x,y,-z} : Vector{x,y,z};
}

template<class Uniform>
LG_KN inline Output sample(Params p,Input const& incident,Uniform& next) {
  Output out{};
  double energy=incident.mev;
  if (energy<=p.activation) {
    out.photon=incident.axis;
    out.photon_mev=energy;
    return out;
  }
  double scaled=energy/p.mass;
  double minimum=1./(1.+2.*scaled);
  double floor_sq=minimum*minimum;
  double weight_log=-log(minimum);
  double weights=weight_log+.5*(1.-floor_sq);
  double fraction=0, deflection=0, transverse_sq=0;
  // Mixture of reciprocal and linearly increasing densities. Consume
  // three variates per proposal, then one for the azimuth on acceptance.
  for (int n=1;n<=1000;++n) {
    double u=next();
    double v=next();
    double test=next();
    double squared;
    if (u*weights<weight_log) {
      fraction=exp(-weight_log*v);
      squared=fraction*fraction;
    } else {
      squared=floor_sq+(1.-floor_sq)*v;
      fraction=sqrt(squared);
    }
    deflection=(1.-fraction)/(fraction*scaled);
    transverse_sq=deflection*(2.-deflection);
    double accept=1.-fraction*transverse_sq/(1.+squared);
    if (test<=accept) {
      out.attempts=n;
      break;
    }
  }
  if (!out.attempts) {
    out.photon=incident.axis;
    out.photon_mev=energy;
    return out;
  }
  double azimuth=p.twopi*next();
  double transverse=sqrt(transverse_sq>0. ? transverse_sq : 0.);
  Vector g=scatter(incident.axis,transverse*cos(azimuth),transverse*sin(azimuth),1.-deflection);
  double remaining=energy*fraction;
  double recoil=energy-remaining;
  if (remaining>p.cutoff) {
    out.photon=g;
    out.photon_mev=remaining;
  } else {
    out.local_mev=remaining;
  }
  if (recoil>p.cutoff) {
    Vector q{energy*incident.axis.x-remaining*g.x,
             energy*incident.axis.y-remaining*g.y,
             energy*incident.axis.z-remaining*g.z};
    out.electron=q.unit();
    out.electron_mev=recoil;
  } else {
    out.local_mev+=recoil;
  }
  return out;
}

// Bounded buffers are used only in the independent replay check.
constexpr unsigned words=64;
struct Case {
  Input incident;
  double tape[words];
};
struct Answer { Output output; unsigned used; };
void replay(Params,Case const*,Answer*,unsigned);
void verify();
Params parameters();
}
#undef LG_KN
