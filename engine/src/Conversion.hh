#pragma once
// Pair conversion in the Studio media at 1.022--10 MeV. Mathematical
// prescription from the Geant4 11.4.3 standard EM model. See docs/photon-port.md.
#include "Compton.hh"
#include "StudioMedia.hh"
#include <cmath>
#include <memory>
#ifdef __CUDACC__
#  define LG_PAIR __host__ __device__
#else
#  define LG_PAIR
#endif

namespace lattice_conv {
using lattice_kn::Vector;
// Preserve the original CSV column order for the air/water comparison.
// Layered reports include all permitted Z values, even those with zero hits.
inline bool report_z(unsigned count,unsigned z) {
  return count>2 || z==1 || z==6 || z==7 || z==8 || z==18;
}
struct Atom {
  double factor,log_term,maximum;
  unsigned z;
};
struct Node {
  double energy,cdf[studio::elements-1];
};
struct Material {
  unsigned count,n;
  Atom atom[studio::elements];
  Node node[120];
  LG_PAIR unsigned select(double energy,double r) const {
    unsigned j=0,k=n-1;
    while (k>j+1) {
      unsigned mid=(j+k)/2;
      if (energy<node[mid].energy) k=mid;
      else j=mid;
    }
    auto const& a=node[j];
    auto const& b=node[k];
    double f=energy<=a.energy ? 0. : energy>=b.energy ? 1. :
             (energy-a.energy)/(b.energy-a.energy);
    for (unsigned i=0;i+1<count;++i)
      if (r<=a.cdf[i]+f*(b.cdf[i]-a.cdf[i])) return i;
    return count-1;
  }
};
struct Data {
  Material mat[studio::media];
  unsigned count;
  double mass,twopi;
  double root[512],quarter[17];
  // Geant4 uses a tabulated Taylor approximation, including for the
  // nonuniform proposal variate. A library cbrt alone does not replay it.
  LG_PAIR double proposal(double u) const {
    if (u<=0.) return 0.;
    double a=1./u;
    double third=1./3.;
    if (a>=511.4) return 1./exp(log(a)*third);
    bool fine=a<4.;
    unsigned i=fine ? unsigned(4.*(a+.125)) : unsigned(a+.5);
    double y=fine ? .25*i : i;
    double h=(a/y-1.)*third;
    double factor=1.+h-h*h*(1.-1.666667*h);
    return 1./((fine ? quarter[i] : root[i])*factor);
  }
};
struct Source {
  Vector axis;
  double mev;
  unsigned medium;
};
struct Produced {
  Vector electron,positron;
  double ekin,pkin;
  unsigned z;
  bool valid;
};

template<class U>
LG_PAIR inline double polar(double kinetic,double mass,U& draw) {
  double limit=2.*(1.+kinetic/mass);
  for (int i=0;i<1024;++i) {
    double a=draw();
    double b=draw();
    double x=-log(a*b)*(draw()<.25 ? 1.6 : 1.6/3.);
    if (x<=limit) return 1.-2.*x*x/(limit*limit);
  }
  return 2.; // an invalid event must fail the run
}

template<class U>
LG_PAIR inline Produced convert(Data const& data,Source const& in,U& draw) {
  Produced result{};
  double energy=in.mev;
  double m=data.mass/energy;
  if (!(energy>0. && energy<=10.000000001) || m>.5 ||
      in.medium>=data.count || in.medium>=studio::media) return result;
  auto const& mat=data.mat[in.medium];
  if (mat.count<2 || mat.count>studio::elements || mat.n<2 || mat.n>120) return result;
  auto const& atom=mat.atom[mat.select(energy,draw())];
  result.z=atom.z;
  double fraction;
  if (energy<2.) {
    fraction=m+(.5-m)*draw();
  } else {
    // Over the supported energies and elements, delta is strictly above
    // 1.4. Both screening functions reduce to the same logarithmic form.
    double d=atom.factor*m;
    double minimum=4.*d;
    if (minimum<=1.4 || minimum>=atom.maximum) return result;
    double lower=.5-.5*sqrt(1.-minimum/atom.maximum);
    lower=lower>m ? lower : m;
    double width=.5-lower;
    double norm=42.038-8.29*log(minimum+.958)-atom.log_term;
    double first=norm*width*width;
    double chance=first/(first+1.5*norm);
    bool accepted=false;
    for (int j=0;j<1024;++j) {
      bool cubic=draw()<chance;
      double u=draw();
      fraction=cubic ? .5-width*data.proposal(u) : lower+width*u;
      double delta=d/(fraction*(1.-fraction));
      double test=(42.038-8.29*log(delta+.958)-atom.log_term)/norm;
      if (test>=draw()) {
        accepted=true;
        break;
      }
    }
    if (!accepted) return result;
  }
  double small=fraction*energy-data.mass;
  double large=(1.-fraction)*energy-data.mass;
  if (small<0.) small=0.;
  if (large<0.) large=0.;
  bool reverse=draw()>.5;
  result.ekin=reverse ? large : small;
  result.pkin=reverse ? small : large;
  double phi=draw()*data.twopi;
  double cos_phi=cos(phi),sin_phi=sin(phi);
  double ct=polar(result.ekin,data.mass,draw);
  double cp=polar(result.pkin,data.mass,draw);
  if (!(ct>=-1 && ct<=1 && cp>=-1 && cp<=1)) return result;
  double st=sqrt((1.-ct)*(1.+ct));
  double sp=sqrt((1.-cp)*(1.+cp));
  result.electron=lattice_kn::scatter(in.axis,st*cos_phi,st*sin_phi,ct);
  result.positron=lattice_kn::scatter(in.axis,-sp*cos_phi,-sp*sin_phi,cp);
  result.valid=true;
  return result;
}

constexpr unsigned words=128;
struct Sample { Source input; double tape[words]; };
struct Reply { Produced out; unsigned used; };
std::unique_ptr<Data> parameters();
void verify();
void replay(Data const&,Sample const*,Reply*,unsigned);
}
#undef LG_PAIR
