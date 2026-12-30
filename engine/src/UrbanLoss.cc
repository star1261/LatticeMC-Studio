// Independent calls to the active Geant4 Urban fluctuation model. No reference
// loss or model choice is supplied to the CUDA sampler.
#include "UrbanLoss.hh"
#include "UrbanAction.hh"
#include "celeritas/ext/GeantImporter.hh"
#include "celeritas/global/CoreParams.hh"
#include "corecel/sys/ActionRegistry.hh"
#include "celeritas/em/params/UrbanMscParams.hh"
#include "celeritas/io/ImportData.hh"
#include "celeritas/mat/MaterialParams.hh"
#include "celeritas/phys/ParticleParams.hh"
#include "celeritas/phys/PDGNumber.hh"
#include "G4DynamicParticle.hh"
#include "G4Electron.hh"
#include "G4EmParameters.hh"
#include "G4IonisParamMat.hh"
#include "G4LossTableManager.hh"
#include "G4Material.hh"
#include "G4PhysicalConstants.hh"
#include "G4Positron.hh"
#include "G4ProductionCutsTable.hh"
#include "G4SystemOfUnits.hh"
#include "G4UrbanFluctuation.hh"
#include "G4VEnergyLossProcess.hh"
#include "G4VEmModel.hh"
#include "Randomize.hh"
#include <algorithm>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

namespace lattice_urban {
namespace {
void check(bool ok,char const* s) {
  if(!ok) throw std::runtime_error(std::string("Urban energy fluctuations: ")+s);
}
struct GaussianGrid : CLHEP::RandGaussQ {
  static double at(double r) {return transformQuick(r);}
};
G4MaterialCutsCouple const* couple(unsigned m) {
  auto* table=G4ProductionCutsTable::GetProductionCutsTable();
  auto const* name=studio::medium_name(m);
  G4MaterialCutsCouple const* result=nullptr;
  for(unsigned i=0;i<table->GetTableSize();++i) {
    auto const* c=table->GetMaterialCutsCouple(i);
    if(c->GetMaterial()->GetName()!=name) continue;
    check(!result,"multiple production cuts for a single medium");
    result=c;
  }
  check(result && result->GetIndex()<table->GetTableSize(),"missing G4 medium");
  return result;
}
G4ParticleDefinition* charge(unsigned positive) {
  if (positive) return G4Positron::PositronDefinition();
  return G4Electron::ElectronDefinition();
}
G4VEmModel* active(unsigned positive) {
  auto* proc=G4LossTableManager::Instance()->GetEnergyLossProcess(charge(positive));
  auto* model=proc?proc->GetModelByIndex(0):nullptr;
  check(model && dynamic_cast<G4UrbanFluctuation*>(model->GetModelOfFluctuations()),
        "active standard EM model is not G4UrbanFluctuation");
  return model;
}
struct Summary {
  int count=0;
  double mean=0.,ss=0.;
  void add(double x) {
    double delta=x-mean;
    mean+=delta/(++count);
    ss+=delta*(x-mean);
  }
  double sd() const {return sqrt(ss/(count-1));}
};
struct Replay {
  Case const* c;
  unsigned used=0;
  double operator()() { return used<words ? c->tape[used++] : .5; }
};
} // namespace

Params parameters() {
  check(G4EmParameters::Instance()->LossFluctuation(),"fluctuations disabled");
  Params p{};
  p.mass=CLHEP::electron_mass_c2/MeV;
  p.minimum=10.*CLHEP::eV/MeV;
  p.correction=.5*CLHEP::keV/MeV;
  check(p.mass>.510 && p.mass<.512,"unexpected electron mass");
  auto* cuts=G4ProductionCutsTable::GetProductionCutsTable();
  p.num_media=studio::media_count();
  check(p.num_media>0 && p.num_media<=studio::media,"invalid medium count");
  for(unsigned& m:p.map) m=studio::media;
  for(unsigned sign=0;sign<2;++sign) active(sign);
  auto const* electron_cuts=cuts->GetEnergyCutsVector(1);
  check(electron_cuts && electron_cuts->size()==cuts->GetTableSize(),"missing electron cuts");
  for(unsigned m=0;m<p.num_media;++m) {
    auto* c=couple(m);
    auto* data=c->GetMaterial()->GetIonisation();
    check(data,"missing material ionisation data");
    auto& v=p.mat[m];
    v.cut=electron_cuts->at(c->GetIndex())/MeV;
    v.threshold=data->GetEnergy0fluct()/MeV;
    v.excitation=data->GetMeanExcitationEnergy()/MeV;
    v.log_excitation=data->GetLogMeanExcEnergy();
    v.binding[0]=data->GetEnergy1fluct()/MeV;
    v.binding[1]=data->GetEnergy2fluct()/MeV;
    v.log_binding[0]=data->GetLogEnergy1fluct();
    v.log_binding[1]=data->GetLogEnergy2fluct();
    v.fraction[0]=data->GetF1fluct();
    v.fraction[1]=data->GetF2fluct();
    check(v.threshold==p.minimum && v.cut>v.threshold && v.excitation>v.threshold &&
          std::isfinite(v.cut+v.excitation+v.log_excitation+v.binding[0]+v.binding[1]+
                        v.log_binding[0]+v.log_binding[1]) && v.fraction[0]>=0 && v.fraction[1]>=0 &&
          v.binding[0]>0 && v.binding[1]>0 && std::abs(v.fraction[0]+v.fraction[1]-1.)<1.e-13,
          "incompatible material parameters");
  }
  // Query the knots from the active dependency. No precomputed CLHEP
  // coefficients or random-number tables are distributed with the source.
  for(unsigned j=0;j<250;++j) {
    double r=double(j+1)/500000.;
    if (j==0) r=std::nextafter(r,1.);
    p.normal[j]=static_cast<float>(GaussianGrid::at(r));
  }
  for(unsigned j=0;j<1000;++j)
    p.normal[250+j]=static_cast<float>(GaussianGrid::at(double(j+1)/2000.));
  check(p.normal[0]<-4. && p.normal[1249]==0.,"unrecognized Gaussian transform");
  return p;
}

ActionPtr make_action(celeritas::CoreParams const& input,State& state) {
  // SetupOptions 0.7.1 rejects custom along-step factories. The standard
  // linear action owns private MSC data. Retrieve only the required EM
  // transport tables a second time from the initialized G4 context. Keep
  // this cost inside the reported process time. No base library is patched.
  celeritas::GeantImporter::DataSelection select;
  select.particles=select.processes=celeritas::GeantImporter::DataSelection::em_basic;
  select.reader_data=false;
  auto imported=celeritas::GeantImporter{}(select);
  auto action=input.action_reg()->find_action("along-step-general-linear");
  auto const count=studio::media_count();
  check(action && imported.em_params.energy_loss_fluct && input.material()->num_materials()==count &&
        input.material()->size()==count,"unexpected material set or disabled energy fluctuations");
  auto msc=celeritas::UrbanMscParams::from_import(*input.particle(),*input.material(),imported);
  auto neg=input.particle()->find(celeritas::pdg::electron());
  auto pos=input.particle()->find(celeritas::pdg::positron());
  check(msc && neg && pos,"missing multiple scattering or charged species");
  state.params=parameters();
  check(state.params.num_media==count,"changed medium count");
  std::array<bool,studio::media> found{};
  for(unsigned i=0;i<count;++i) {
    auto id=celeritas::id_cast<celeritas::PhysMatId>(i);
    auto const& name=input.material()->id_to_label(id).name;
    unsigned m=studio::medium_index(name);
    check(m<count && !found[m],"ambiguous material mapping");
    found[m]=true;
    state.params.map[i]=m;
  }
  return device_action(action,msc,neg,pos,state);
}

void verify() {
  auto p=parameters();
  auto* rng=G4Random::getTheEngine();
  auto initial=rng->put();
  // Include both tails and the two interpolation grid boundaries even if
  // ordinary histories do not happen to visit them.
  std::vector<double> quantiles;
  for(double r:{1.e-15,1.e-12,1.e-8,1.e-6,2.e-6,.0005,.01,.49,.5}) {
    for(double x:{std::nextafter(r,0.),r,std::nextafter(r,1.)}) {
      quantiles.push_back(x);
      quantiles.push_back(1.-x);
    }
  }
  for(unsigned i=0;i<20001;++i) quantiles.push_back((i+.41)/20001.);
  std::vector<double> quantiles_gpu(quantiles.size());
  check_quantiles(p,quantiles.data(),quantiles_gpu.data(),quantiles.size());
  double worst=0;
  for(unsigned i=0;i<quantiles.size();++i) {
    double err=std::abs(quantiles_gpu[i]-GaussianGrid::at(quantiles[i]));
    check(std::isfinite(err),"invalid Gaussian output");
    worst=std::max(worst,err);
  }
  std::ofstream q("urban-normal.csv");
  q<<"n,max_abs\n"<<quantiles.size()<<','<<std::setprecision(17)<<worst<<'\n';
  q.close();
  check(q && worst<1.e-10,"Gaussian transform differs");

  // A deliberately fixed set of kinetic energy and mean-loss inputs.
  // The length is a diagnostic input, not a live step-limit prediction.
  constexpr unsigned n=4096;
  const std::array<std::array<double,2>,12> inputs{{
    {{.001,5.e-6}}, {{.000019,1.1e-5}}, {{.01,p.minimum}},
    {{.01,.00015}}, {{.04,.0008}}, {{.1,.0012}}, {{.3,.003}},
    {{1.,.015}}, {{2.,.03}}, {{6.,.1}}, {{10.,.5}}, {{0.,0.}}}};
  std::mt19937_64 mix(671223);
  std::uniform_real_distribution<double> u(0,1);
  std::vector<Case> tape(n);
  std::vector<Answer> truth(n),gpu(n);
  std::ofstream csv("urban-replay.csv");
  csv<<"medium,positive,index,n,mev,mean_mev,cut_mev,sampled,cont_exc,cont_ion,tail,"
        "bad_count,invalid,max_words,max_abs_mev,max_rel,ref_mean,ref_sd,dev_mean,dev_sd,"
        "alternate_mean,alternate_sd\n"<<std::setprecision(17);
  unsigned errors=0;
  for(unsigned material=0;material<p.num_media;++material) for(unsigned sign=0;sign<2;++sign) {
    auto* c=couple(material);
    auto* part=charge(sign);
    auto* model=active(sign);
    auto* fluc=model->GetModelOfFluctuations();
    fluc->InitialiseMe(part);
    for(unsigned j=0;j<inputs.size();++j) {
      Summary ref,dev,alt;
      for(unsigned i=0;i<n;++i) {
        auto& v=tape[i];
        double kinetic=inputs[j][0],mean=inputs[j][1];
        if(!kinetic) {
          kinetic=.0001*std::exp(std::log(1.e5)*u(mix));
          mean=kinetic*std::exp(-10.*u(mix))*.8;
        }
        v.in={kinetic,mean,material,sign};
        G4DynamicParticle dp(part,{0.,0.,1.},kinetic*MeV);
        double transfer=model->MaxSecondaryKinEnergy(&dp);
        check(std::abs(transfer/MeV-kinetic*(sign?1.:.5))<1.e-11,"unexpected transfer limit");
        auto saved=rng->put();
        rng->flatArray(words,v.tape);
        check(rng->get(saved),"cannot restore random stream");
        double value=fluc->SampleFluctuations(c,&dp,std::min(transfer,p.mat[material].cut*MeV),
                                              transfer,1.*mm,mean*MeV)/MeV;
        double next=rng->flat();
        double next2=rng->flat();
        unsigned k=0;
        while(k+1<words && (v.tape[k]!=next || v.tape[k+1]!=next2)) ++k;
        check(k+1<words && value>=0 && std::isfinite(value),"invalid reference or exhausted tape");
        truth[i]={{value,0},k};
        ref.add(value);
        // Change only the continuous ionization variance coefficient for a
        // same-input sensitivity analysis. This is not a native-engine run.
        Replay alternative{&v};
        auto answer=sample(p,v.in,alternative,true);
        check(!(answer.flags&invalid) && alternative.used<words,"invalid counterfactual draw");
        alt.add(answer.loss);
      }
      replay(p,tape.data(),gpu.data(),n);
      double absolute=0,relative=0;
      unsigned bad=0,fail=0,active_count=0,exc=0,ion=0,tail=0,maximum=0;
      for(unsigned i=0;i<n;++i) {
        auto const& x=gpu[i];
        auto const& y=truth[i];
        if(x.used!=y.used) ++bad;
        maximum=std::max(maximum,x.used);
        if((x.value.flags&invalid) || !(x.value.loss>=0 && std::isfinite(x.value.loss))) ++fail;
        if(x.value.flags&sampled) ++active_count;
        if(x.value.flags&continuous_exc) ++exc;
        if(x.value.flags&continuous_ion) ++ion;
        if(x.value.flags&rare_normal) ++tail;
        double delta=std::abs(x.value.loss-y.value.loss);
        absolute=std::max(absolute,delta);
        relative=std::max(relative,delta/std::max({y.value.loss,x.value.loss,1.e-12}));
        dev.add(x.value.loss);
      }
      csv<<material<<','<<sign<<','<<j<<','<<n<<','<<inputs[j][0]<<','<<inputs[j][1]<<','
         <<p.mat[material].cut<<','<<active_count<<','<<exc<<','<<ion<<','<<tail<<','
         <<bad<<','<<fail<<','<<maximum<<','<<absolute<<','<<relative<<','
         <<ref.mean<<','<<ref.sd()<<','<<dev.mean<<','<<dev.sd()<<','<<alt.mean<<','<<alt.sd()<<'\n';
      if(bad || fail || maximum>=words || absolute>=1.e-9) ++errors;
    }
  }
  csv.close();
  check(rng->get(initial),"could not restore run RNG");
  std::cout<<"urban_replay="<<n*inputs.size()*2*p.num_media<<" failed_cells="<<errors<<std::endl;
  check(csv && errors==0,"GPU and Geant4 fluctuation mismatch");
}
}
