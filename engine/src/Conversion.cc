// G4 11.4 EM reference for the unpolarized Studio media.
// Construct material selection CDFs via the public per-atom cross sections.
// Verify every selected Z against the actual Geant4 conversion process.
#include "Conversion.hh"
#include "G4DynamicParticle.hh"
#include "G4Electron.hh"
#include "G4EmParameters.hh"
#include "G4Exp.hh"
#include "G4Gamma.hh"
#include "G4IonisParamElm.hh"
#include "G4Log.hh"
#include "G4LossTableManager.hh"
#include "G4Material.hh"
#include "G4ModifiedTsai.hh"
#include "G4PairProductionRelModel.hh"
#include "G4ParticleChangeForGamma.hh"
#include "G4PhysicsLogVector.hh"
#include "G4Positron.hh"
#include "G4PhysicalConstants.hh"
#include "G4ProductionCutsTable.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4VEmProcess.hh"
#include "Randomize.hh"
#include <algorithm>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

namespace lattice_conv {
namespace {
void check(bool v,char const* why) {
  if (!v) throw std::runtime_error(std::string("Conversion: ")+why);
}
G4VEmProcess* process() {
  auto* general=G4LossTableManager::Instance()->GetGammaGeneralProcess();
  auto* conv=general ? general->GetEmProcess("conv") : nullptr;
  auto* model=conv ? dynamic_cast<G4PairProductionRelModel*>(conv->GetModelByIndex(0)) : nullptr;
  check(model && dynamic_cast<G4ModifiedTsai*>(model->GetAngularDistribution()),
      "unexpected reference model");
  return conv;
}
G4MaterialCutsCouple const* medium(unsigned m) {
  auto* t=G4ProductionCutsTable::GetProductionCutsTable();
  auto count=studio::media_count();
  check(m<count && t->GetTableSize()==count,"wrong cuts-table size or medium");
  G4MaterialCutsCouple const* found=nullptr;
  for (unsigned i=0;i<t->GetTableSize();++i) {
    auto const* c=t->GetMaterialCutsCouple(i);
    check(c && c->GetMaterial() && c->GetIndex()==i,"invalid cuts table entry");
    if (c->GetMaterial()->GetName()==studio::medium_name(m)) {
      check(!found,"multiple production cuts for one material");
      found=c;
    }
  }
  check(found,"missing pair conversion material");
  return found;
}
void initialize(Material& mat,G4MaterialCutsCouple const* couple,G4VEmModel* model) {
  auto* gamma=G4Gamma::GammaDefinition();
  auto* cuts=G4ProductionCutsTable::GetProductionCutsTable()->GetEnergyCutsVector(1);
  auto cut=cuts->at(couple->GetIndex());
  auto const* material=couple->GetMaterial();
  model->SetCurrentCouple(couple);
  double low=std::max(model->LowEnergyLimit(),model->MinPrimaryEnergy(material,gamma,cut));
  double high=std::max(10.*low,model->HighEnergyLimit());
  int density=G4EmParameters::Instance()->NumberOfBinsPerDecade();
  int bins=std::max(3,int(std::lrint(density*G4Log(high/low)/(6.*G4Log(10.)))));
  G4PhysicsLogVector g(low,high,bins,false);
  mat.count=material->GetNumberOfElements();
  mat.n=g.GetVectorLength();
  check(mat.count>=2 && mat.count<=studio::elements && mat.n>1 && mat.n<=120,
        "unsupported conversion table shape");
  std::array<bool,studio::max_z+1> present{};
  for (unsigned j=0;j<mat.count;++j) {
    auto* e=material->GetElement(j);
    double z13=e->GetIonisation()->GetZ3();
    double term=8.*e->GetIonisation()->GetlogZ3();
    unsigned z=e->GetZasInt();
    check(z>0 && z<=studio::max_z && !present[z],"unexpected conversion element");
    present[z]=true;
    mat.atom[j]={136./z13,term,G4Exp((42.038-term)/8.29)-.958,z};
    // The port uses the common logarithmic screening branch over 2--10 MeV.
    // Bound its minimum delta at both endpoints for every new element.
    double scale=4.*mat.atom[j].factor*(CLHEP::electron_mass_c2/MeV);
    check(scale/10.000000001>1.4 && scale/2.<mat.atom[j].maximum,
          "element outside the implemented screening branch");
  }
  for (unsigned i=0;i<mat.n;++i) {
    auto& row=mat.node[i];
    row.energy=g.Energy(i);
    model->SetupForMaterial(gamma,material,row.energy);
    double cumulative=0;
    for (unsigned j=0;j<mat.count;++j) {
      double micro=model->ComputeCrossSectionPerAtom(gamma,material->GetElement(j),
                                                    row.energy,cut,row.energy);
      check(std::isfinite(micro) && micro>=0.,"nonphysical conversion cross section");
      cumulative+=micro*material->GetVecNbOfAtomsPerVolume()[j];
      if (j+1<mat.count) row.cdf[j]=cumulative;
    }
    if (cumulative>0) {
      for (unsigned j=0;j+1<mat.count;++j) row.cdf[j]/=cumulative;
    } else {
      check(i==0,"zero pair cross section inside selector");
      row.cdf[0]=-1.;
    }
  }
  if (mat.node[0].cdf[0]<0) {
    for (unsigned j=0;j+1<mat.count;++j) mat.node[0].cdf[j]=mat.node[1].cdf[j];
  }
  for (unsigned i=0;i<mat.n;++i) {
    double last=0;
    for (unsigned j=0;j+1<mat.count;++j) {
      auto x=mat.node[i].cdf[j];
      check(x>=last && x<=1.,"invalid elemental probability");
      last=x;
    }
  }
}
Vector copy(G4ThreeVector const& v) { return {v.x(),v.y(),v.z()}; }
double diff(Vector a,Vector b) {
  return std::max({std::abs(a.x-b.x),std::abs(a.y-b.y),std::abs(a.z-b.z)});
}
}

std::unique_ptr<Data> parameters() {
  auto storage=std::make_unique<Data>();
  auto& data=*storage;
  data.count=studio::media_count();
  check(data.count>=2 && data.count<=studio::media,"unsupported medium count");
  data.mass=CLHEP::electron_mass_c2/MeV;
  data.twopi=CLHEP::twopi;
  auto* model=process()->GetModelByIndex(0);
  for (unsigned m=0;m<data.count;++m) initialize(data.mat[m],medium(m),model);
  for (unsigned i=1;i<512;++i) data.root[i]=std::pow(double(i),1./3.);
  for (unsigned i=4;i<17;++i) data.quarter[i]=std::pow(.25*i,1./3.);
  return storage;
}

void verify() {
  auto storage=parameters();
  auto const& data=*storage;
  auto* conv=process();
  auto* model=conv->GetModelByIndex(0);
  auto* rng=G4Random::getTheEngine();
  auto initial=rng->put();
  std::mt19937_64 draws(1759003);
  std::uniform_real_distribution<double> u(0.,1.);
  constexpr unsigned per=8192;
  const unsigned groups=4*data.count,n=groups*per;
  std::vector<Sample> input(n);
  std::vector<Reply> truth(n),test(n);
  G4Step step;
  std::array<G4MaterialCutsCouple const*,studio::media> cuts{};
  for (unsigned m=0;m<data.count;++m) cuts[m]=medium(m);
  for (unsigned i=0;i<n;++i) {
    auto& x=input[i];
    unsigned m=i/(4*per);
    unsigned band=(i/per)%4;
    auto* c=cuts[m];
    auto* mat=const_cast<G4Material*>(c->GetMaterial());
    for (auto* point:{step.GetPreStepPoint(),step.GetPostStepPoint()}) {
      point->SetMaterialCutsCouple(c);
      point->SetMaterial(mat);
    }
    auto axis=G4ThreeVector(u(draws)-.5,u(draws)-.5,u(draws)-.5).unit();
    if (i%4==0) axis={0.,0.,1.};
    if (i%4==1) axis={0.,0.,-1.};
    if (i%4==2) {
      double phi=data.twopi*((i%24)+.5)/24.;
      axis={std::sin(phi),0.,std::cos(phi)};
    }
    double e=band==0 ? 1.022+.978*u(draws) : band==1 ? 2.+4.*u(draws) :
             band==2 ? 6.+4.*u(draws) : 6.;
    if (!(i%per)) e=band==0 ? 1.022 : band==1 ? 2. : band==2 ? 10. : 6.;
    G4Track tr(new G4DynamicParticle(G4Gamma::GammaDefinition(),axis,e*MeV),0.,{0.,0.,0.});
    tr.SetStep(&step);
    step.SetTrack(&tr);
    x.input={copy(tr.GetMomentumDirection()),tr.GetKineticEnergy()/MeV,m};
    conv->StartTracking(&tr);
    conv->CurrentSetup(c,tr.GetKineticEnergy());
    auto state=rng->put();
    rng->flatArray(words,x.tape);
    check(rng->get(state),"could not restore test variates");
    auto* pc=dynamic_cast<G4ParticleChangeForGamma*>(conv->PostStepDoIt(tr,step));
    check(pc && pc->GetNumberOfSecondaries()==2 && pc->GetLocalEnergyDeposit()==0 &&
          pc->GetProposedKineticEnergy()==0 && pc->GetTrackStatus()==fStopAndKill,
          "unexpected pair outcome");
    auto* a=pc->GetSecondary(0);
    auto* b=pc->GetSecondary(1);
    auto* atom=model->GetCurrentElement();
    check(atom && a->GetDefinition()==G4Electron::ElectronDefinition() &&
          b->GetDefinition()==G4Positron::PositronDefinition(),"unexpected secondary order");
    auto& ref=truth[i];
    ref.out={copy(a->GetMomentumDirection()),copy(b->GetMomentumDirection()),a->GetKineticEnergy()/MeV,
             b->GetKineticEnergy()/MeV,unsigned(atom->GetZasInt()),true};
    double first=rng->flat(),second=rng->flat();
    while (ref.used+1<words && (x.tape[ref.used]!=first || x.tape[ref.used+1]!=second)) ++ref.used;
    check(ref.used+1<words,"random tape too short");
    delete a;
    delete b;
    pc->Clear();
    conv->EndTracking();
  }
  check(rng->get(initial),"failed to restore process RNG");
  replay(data,input.data(),test.data(),n);
  std::ofstream out("conversion-replay.csv");
  out<<std::setprecision(17)<<"medium,band,n";
  for (unsigned z=1;z<=studio::max_z;++z) if(report_z(data.count,z)) out<<",z"<<z;
  out<<",wrong_z,wrong_variates,invalid,max_mev,max_direction,"
       "max_balance_mev,max_variates,nodes\n";
  bool pass=true;
  for (unsigned g=0;g<groups;++g) {
    unsigned nz[studio::max_z+1]{};
    unsigned mismatch=0,invalid=0,random=0,used=0;
    double energy=0,direction=0,balance=0;
    for (unsigned i=g*per;i<(g+1)*per;++i) {
      auto& a=truth[i].out;
      auto& b=test[i].out;
      check(a.z && a.z<=studio::max_z && report_z(data.count,a.z),"unexpected reference Z");
      ++nz[a.z];
      mismatch+=a.z!=b.z;
      random+=test[i].used!=truth[i].used;
      invalid+=!b.valid || !std::isfinite(b.ekin+b.pkin+b.electron.x+b.electron.y+b.electron.z+
                          b.positron.x+b.positron.y+b.positron.z);
      energy=std::max({energy,std::abs(b.ekin-a.ekin),std::abs(b.pkin-a.pkin)});
      direction=std::max({direction,diff(a.electron,b.electron),diff(a.positron,b.positron)});
      balance=std::max(balance,std::abs(b.ekin+b.pkin+2.*data.mass-input[i].input.mev));
      used=std::max(used,truth[i].used);
    }
    out<<g/4<<','<<g%4<<','<<per;
    for (unsigned z=1;z<=studio::max_z;++z) if(report_z(data.count,z)) out<<','<<nz[z];
    out<<','<<mismatch<<','<<random<<','<<invalid<<','<<energy<<','<<direction<<','
       <<balance<<','<<used<<','<<data.mat[g/4].n<<'\n';
    pass=pass && !invalid && !mismatch && !random && energy<1e-10 &&
         direction<1.e-8 && balance<1e-11;
  }
  out.close();
  check(out && pass,"device results disagree with reference");
}
}
