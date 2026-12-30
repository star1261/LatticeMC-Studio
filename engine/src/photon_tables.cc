// Optional, read-only diagnostics of the *loaded* water physics tables.
// Celeritas is evaluated through its host view of the same parameters.
// Geant4's general process uses a test track after all production events.
// The sampled interaction distance is discarded. Only the deterministic
// current interaction length (before multiplication by the random variate)
// is used. This probe is deliberately outside timing studies.
#include "G4DynamicParticle.hh"
#include "G4Gamma.hh"
#include "G4LossTableManager.hh"
#include "G4Material.hh"
#include "G4ProductionCutsTable.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VEmProcess.hh"
#include "corecel/data/StateDataStore.hh"
#include "celeritas/Units.hh"
#include "celeritas/global/CoreParams.hh"
#include "celeritas/mat/MaterialParams.hh"
#include "celeritas/phys/PDGNumber.hh"
#include "celeritas/phys/ParticleParams.hh"
#include "celeritas/phys/ParticleTrackView.hh"
#include "celeritas/phys/PhysicsParams.hh"
#include "celeritas/phys/PhysicsTrackView.hh"
#include "celeritas/phys/Process.hh"
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <vector>

void device_photons(celeritas::CoreParams const&,
                    celeritas::DeviceCRef<celeritas::MaterialParamsData> const&,
                    celeritas::ParticleId,celeritas::PhysMatId,
                    unsigned const*,double const*,unsigned,double*);

namespace {
using Parts=std::array<double,4>;
struct Probe {
  Parts partial{};
  double sum=0;
};
template<class F>
void sample(char const* name,F get) {
  std::ofstream file(name);
  file<<"energy_kev,photoelectric,compton,conversion,rayleigh,total\n"<<std::setprecision(16);
  // Scan from 0.5 to 10 MeV at 25 keV increments with two extra points
  // around the e-/e+ threshold. Deliberately not sampled from the dose.
  for (int k=500;k<=10000;++k) {
    if (k%25 && k!=1021 && k!=1022) continue;
    Probe p=get(k*1.e-3);
    if (!(p.sum>0 && std::isfinite(p.sum))) throw std::runtime_error("Invalid total cross section");
    file<<k;
    for (double v:p.partial) {
      if (!(v>=0 && std::isfinite(v))) throw std::runtime_error("Invalid partial cross section");
      file<<','<<v;
    }
    file<<','<<p.sum<<'\n';
  }
  file.close();
  if (!file) throw std::runtime_error("Failed to write photon tables");
}
} // namespace

void probe_celer_photons(celeritas::CoreParams const& core,bool test_device) {
  using namespace celeritas;
  auto pid=core.particle()->find(pdg::gamma());
  PhysMatId water;
  for (unsigned i=0;i<core.material()->size();++i) {
    auto m=id_cast<PhysMatId>(i);
    if (core.material()->id_to_label(m).name=="G4_WATER") water=m;
  }
  if (!water || !pid) throw std::runtime_error("Cannot find photon probe material");
  auto const& pp=core.particle()->host_ref();
  auto const& hp=core.physics()->host_ref();
  StateDataStore<ParticleStateData,MemSpace::host> particle_state(pp,1);
  StateDataStore<PhysicsStateData,MemSpace::host> phys_state(hp,1);
  ParticleTrackView particle(pp,particle_state.ref(),TrackSlotId{0});
  auto mat=core.material()->get(water);
  std::vector<double> energies;
  std::array<unsigned,4> processes{};
  sample("xs-celer.csv",[&](double mev){
    energies.push_back(mev);
    units::MevEnergy e{mev};
    particle=ParticleTrackInitializer{pid,e};
    PhysicsTrackView view(hp,phys_state.ref(),particle,water,TrackSlotId{0});
    Probe r;
    unsigned seen=0;
    for (unsigned j=0;j<view.num_particle_processes();++j) {
      auto proc=id_cast<ParticleProcessId>(j);
      auto name=core.physics()->process(view.process(proc))->label();
      int k=-1;
      if (name=="Photoelectric effect") k=0;
      else if (name=="Compton scattering") k=1;
      else if (name=="Photon annihiliation" || name=="Photon annihilation") k=2;
      else if (name=="Rayleigh scattering") k=3;
      if (k<0 || (seen&(1u<<k))) throw std::runtime_error("Unknown or repeated photon process");
      seen|=1u<<k;
      processes[k]=j;
      r.partial[k]=view.calc_xs(proc,mat,e)*units::centimeter.value();
    }
    if (seen!=15) throw std::runtime_error("Missing imported EM process");
    r.sum=std::accumulate(r.partial.begin(),r.partial.end(),0.);
    return r;
  });
  if (test_device) {
    std::vector<double> result(4*energies.size());
    device_photons(core,core.material()->device_ref(),pid,water,processes.data(),energies.data(),
                   energies.size(),result.data());
    unsigned i=0;
    sample("xs-device.csv",[&](double mev){
      if (energies.at(i)!=mev) throw std::runtime_error("Changed device grid");
      Probe r;
      for (unsigned j=0;j<4;++j) r.partial[j]=result[4*i+j];
      r.sum=std::accumulate(r.partial.begin(),r.partial.end(),0.);
      ++i;
      return r;
    });
  }
}

void probe_geant_photons() {
  auto* general=G4LossTableManager::Instance()->GetGammaGeneralProcess();
  if (!general) throw std::runtime_error("The photon probe requires the Geant4 general process");
  auto* table=G4ProductionCutsTable::GetProductionCutsTable();
  G4MaterialCutsCouple const* water=nullptr;
  for (std::size_t i=0;i<table->GetTableSize();++i) {
    auto const* c=table->GetMaterialCutsCouple(i);
    if (c->GetMaterial()->GetName()=="G4_WATER") water=c;
  }
  if (!water) throw std::runtime_error("Missing Geant4 water");
  std::array<G4VEmProcess*,4> processes{};
  char const* names[]={"phot","compt","conv","Rayl"};
  for (unsigned i=0;i<processes.size();++i) {
    processes[i]=general->GetEmProcess(names[i]);
    if (!processes[i]) throw std::runtime_error("Cannot find Geant4 photon process");
  }
  G4Step step;
  step.GetPreStepPoint()->SetMaterialCutsCouple(water);
  sample("xs-geant.csv",[&](double mev){
    double e=mev*MeV;
    G4Track track(new G4DynamicParticle(G4Gamma::GammaDefinition(),{0.,0.,1.},e),0.,{0.,0.,0.});
    track.SetStep(&step);
    general->StartTracking(&track);
    G4ForceCondition condition=NotForced;
    general->PostStepGetPhysicalInteractionLength(track,0.,&condition);
    Probe r;
    r.sum=cm/general->GetCurrentInteractionLength();
    general->EndTracking();
    for(unsigned i=0;i<4;++i)
      r.partial[i]=cm*processes[i]->GetLambda(e,water,std::log(e));
    return r;
  });
}
