// Independent reference calls to the active Geant4 Compton process. The
// replay uses only the original energy, direction and random variates.
// Executed after reported transport so no validation draw enters the tally.
#include "Compton.hh"
#include "G4DynamicParticle.hh"
#include "G4Electron.hh"
#include "G4EmParameters.hh"
#include "G4Gamma.hh"
#include "G4KleinNishinaCompton.hh"
#include "G4LossTableManager.hh"
#include "G4Material.hh"
#include "G4ParticleChangeForGamma.hh"
#include "G4PhysicalConstants.hh"
#include "G4ProductionCutsTable.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4VEmProcess.hh"
#include "Randomize.hh"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <random>
#include <stdexcept>
#include <vector>

namespace lattice_kn {
namespace {
void ensure(bool b,char const* s) {
  if (!b) throw std::runtime_error(std::string("Compton replay: ")+s);
}
Vector copy(G4ThreeVector const& v) {return {v.x(),v.y(),v.z()};}
double difference(Vector a,Vector b) {
  return std::max({std::abs(a.x-b.x),std::abs(a.y-b.y),std::abs(a.z-b.z)});
}
}
Params parameters() {
  auto* general=G4LossTableManager::Instance()->GetGammaGeneralProcess();
  auto* proc=general ? general->GetEmProcess("compt") : nullptr;
  auto* model=proc ? dynamic_cast<G4KleinNishinaCompton*>(proc->GetModelByIndex(0)) : nullptr;
  ensure(bool(model),"no active Geant4 Klein-Nishina process");
  // Geant4 uses two separate thresholds. Although both are normally
  // reported as 100 eV, their representations can differ by one ULP.
  return {CLHEP::electron_mass_c2/MeV,100.*CLHEP::eV/MeV,CLHEP::twopi,model->LowEnergyLimit()/MeV};
}

void verify() {
  auto* general=G4LossTableManager::Instance()->GetGammaGeneralProcess();
  ensure(bool(general),"missing general process");
  auto* proc=general->GetEmProcess("compt");
  ensure(proc && dynamic_cast<G4KleinNishinaCompton*>(proc->GetModelByIndex(0)),
         "expected standard unpolarized Klein-Nishina model");
  auto params=parameters();
  auto* model=proc->GetModelByIndex(0);
  ensure(std::abs(model->LowEnergyLimit()/MeV-params.cutoff)<1.e-15,
         "unexpected low energy limit");
  auto* ct=G4ProductionCutsTable::GetProductionCutsTable();
  G4MaterialCutsCouple const* water=nullptr;
  for (unsigned i=0;i<ct->GetTableSize();++i) {
    auto const* v=ct->GetMaterialCutsCouple(i);
    if (v->GetMaterial()->GetName()=="G4_WATER") water=v;
  }
  ensure(bool(water),"water missing");
  auto* engine=G4Random::getTheEngine();
  auto initial=engine->put();
  std::mt19937_64 seeds(712913);
  std::uniform_real_distribution<double> draw(0.,1.);
  constexpr unsigned per=16384;
  constexpr unsigned n=per*4;
  std::vector<Case> cases(n);
  std::vector<Answer> truth(n),test(n);
  G4Step step;
  for (auto* p:{step.GetPreStepPoint(),step.GetPostStepPoint()}) {
    p->SetMaterialCutsCouple(water);
    p->SetMaterial(const_cast<G4Material*>(water->GetMaterial()));
  }
  for (unsigned i=0;i<n;++i) {
    auto& c=cases[i];
    unsigned group=i/per;
    double e=group==0 ? params.cutoff*std::exp(std::log(1500.)*draw(seeds)) :
             group==1 ? .15+.872*draw(seeds) : group==2 ? 1.022+8.978*draw(seeds) : 6.;
    if (i==0) e=params.cutoff;
    if (i==1) e=std::nextafter(params.cutoff,1.);
    if (i==2) e=10.;
    if (i==3) e=params.activation;
    if (i==4) e=std::nextafter(params.activation,1.);
    G4ThreeVector axis=G4ThreeVector(draw(seeds)-.5,draw(seeds)-.5,draw(seeds)-.5).unit();
    if (i%4==0) axis={0.,0.,1.};
    if (i%4==1) axis={0.,0.,-1.};
    if (i%4==2) {
      double angle=((i%24)+.5)*params.twopi/24;
      axis={std::sin(angle),0.,std::cos(angle)};
    }
    G4Track tr(new G4DynamicParticle(G4Gamma::GammaDefinition(),axis,e*MeV),0.,{0.,0.,0.});
    step.SetTrack(&tr);
    tr.SetStep(&step);
    c.incident={copy(tr.GetMomentumDirection()),tr.GetKineticEnergy()/MeV};
    proc->StartTracking(&tr);
    proc->CurrentSetup(water,e*MeV);
    auto pos=engine->put();
    engine->flatArray(words,c.tape);
    ensure(engine->get(pos),"could not restore CLHEP for model call");
    auto* change=dynamic_cast<G4ParticleChangeForGamma*>(proc->PostStepDoIt(tr,step));
    ensure(change && change->GetNumberOfSecondaries()<=1,"unexpected secondary multiplicity");
    double next=engine->flat();
    unsigned used=0;
    while (used<words && c.tape[used]!=next) ++used;
    ensure(used<words,"unmatched CLHEP position or replay budget exceeded");
    auto& ref=truth[i];
    ref.used=used;
    auto& v=ref.output;
    v.local_mev=change->GetLocalEnergyDeposit()/MeV;
    v.photon_mev=change->GetProposedKineticEnergy()/MeV;
    if (v.photon_mev>0) v.photon=copy(change->GetProposedMomentumDirection());
    if (change->GetNumberOfSecondaries()==1) {
      auto* t=change->GetSecondary(0);
      ensure(t && t->GetDefinition()==G4Electron::ElectronDefinition(),"unexpected outgoing species");
      v.electron_mev=t->GetKineticEnergy()/MeV;
      v.electron=copy(t->GetMomentumDirection());
      delete t;
    }
    change->Clear();
    proc->EndTracking();
  }
  ensure(engine->get(initial),"could not restore run RNG");
  replay(params,cases.data(),test.data(),n);
  std::ofstream edges("compton-boundary.csv");
  edges<<"mev,activation,cutoff,cpu_variates,gpu_variates,cpu_gamma_mev,gpu_gamma_mev\n"
       <<std::setprecision(17);
  for (unsigned j=0;j<5;++j)
    edges<<cases[j].incident.mev<<','<<params.activation<<','<<params.cutoff<<','
         <<truth[j].used<<','<<test[j].used<<','<<truth[j].output.photon_mev
         <<','<<test[j].output.photon_mev<<'\n';
  edges.close();
  ensure(bool(edges),"boundary record unavailable");
  std::ofstream f("compton-replay.csv");
  f<<std::setprecision(17)
   <<"group,n,electrons,absorbed,wrong_count,wrong_random_use,max_energy_mev,max_gamma_component,"
     "max_electron_component,max_balance_mev,max_variates\n";
  bool good=true;
  for (unsigned g=0;g<4;++g) {
    double deficit=0,dE=0,dg=0,de=0;
    unsigned ne=0,na=0,nwrong=0,nrandom=0,worst=0;
    for (unsigned i=g*per;i<(g+1)*per;++i) {
      auto const& a=test[i].output;
      auto const& b=truth[i].output;
      ensure(a.electron_mev>=0 && a.photon_mev>=0 && a.local_mev>=0 &&
             std::isfinite(a.electron_mev+a.photon_mev+a.local_mev),"invalid GPU energy");
      ne+=b.electron_mev>0;
      na+=b.photon_mev==0;
      nwrong+=(a.electron_mev>0)!=(b.electron_mev>0) || (a.photon_mev>0)!=(b.photon_mev>0);
      nrandom+=truth[i].used!=test[i].used;
      worst=std::max(worst,test[i].used);
      auto energy=cases[i].incident.mev;
      deficit=std::max({deficit,std::abs(a.electron_mev+a.photon_mev+a.local_mev-energy),
                          std::abs(b.electron_mev+b.photon_mev+b.local_mev-energy)});
      dE=std::max({dE,std::abs(a.electron_mev-b.electron_mev),
                   std::abs(a.photon_mev-b.photon_mev),std::abs(a.local_mev-b.local_mev)});
      dg=std::max(dg,difference(a.photon,b.photon));
      de=std::max(de,difference(a.electron,b.electron));
    }
    f<<g<<','<<per<<','<<ne<<','<<na<<','<<nwrong<<','<<nrandom<<','<<dE<<','<<dg
     <<','<<de<<','<<deficit<<','<<worst<<'\n';
    good=good && !nwrong && !nrandom && ne>0 && dE<1.e-11 && dg<1.e-8 && de<1.e-8
         && deficit<1.e-11 && worst<words;
  }
  f.close();
  ensure(bool(f) && good,"failed Geant4/CUDA comparison");
}
}
