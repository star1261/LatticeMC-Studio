#pragma once
// Unit convention for the isolated charged-particle comparisons: MeV and mm.
#include "GeneralGamma.hh"
#include "celeritas/phys/PhysicsStepUtils.hh"
#include "celeritas/Units.hh"

namespace lattice_el {
using namespace celeritas;
struct Tables {
  // The stored inverse has x in mm and y in MeV. Direct vectors have x in MeV.
  lattice_gamma::Vector<1024> dedx,range,inverse;
  double min_kinetic,linear_limit,stop;
  // Stable studio medium number, independent of the ordering of PhysMatIds.
  unsigned medium;
};
struct Trial { double mev,mm; };
struct Result { double dedx,range,limit,loss; };
struct Record {
  Trial input;
  Result ref,host,device,port;
};

CELER_FUNCTION inline Result direct(Tables const& t,Trial i) {
  double d=t.dedx.find(i.mev);
  double r=t.range.find(i.mev);
  if (i.mev<t.min_kinetic) {
    double f=sqrt(i.mev/t.min_kinetic);
    r*=f;
    d*=f;
  }
  // Standard EM electron step function with default settings.
  double limit=r>1. ? .2*r+.8*(2.-1./r) : r;
  double loss=d*i.mm;
  if (i.mm>=r || i.mev<=t.stop) loss=i.mev;
  else if (loss>i.mev*t.linear_limit) {
    double q=r-i.mm;
    double x=q/t.inverse.data[0].energy;
    double e=x>=1. ? t.inverse.find(q) : t.min_kinetic*x*x;
    if (e<i.mev) loss=i.mev-e;
  }
  if (i.mev-loss<=t.stop) loss=i.mev;
  return {d,r,limit,loss};
}

// Evaluate the same Celeritas accessors as the stepper on the CPU or the GPU.
// The single interaction uses the supplied absolute path, in mm, on both.
CELER_FUNCTION inline Result current(ParticleTrackView const& particle,
                                     PhysicsTrackView& view,Trial i,double stop) {
  double mm=units::millimeter.value();
  auto d=view.make_calculator<EnergyLossCalculator>(view.energy_loss_grid());
  auto r=view.make_calculator<RangeCalculator>(view.range_grid());
  auto e=particle.energy();
  double range=r(e);
  view.dedx_range(range);
  double length=i.mm*mm;
  double loss=length>=range ? i.mev : calc_mean_energy_loss(particle,view,length).value();
  if (i.mev-loss<=stop) loss=i.mev;
  return {d(e)*mm,range/mm,view.range_to_step(range)/mm,loss};
}
void test_device(CoreParams const&, ParticleId, PhysMatId,Tables const&,Record*,unsigned);
void verify(CoreParams const&);
}
