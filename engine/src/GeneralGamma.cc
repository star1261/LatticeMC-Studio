#include "GeneralGamma.hh"

#include "G4DynamicParticle.hh"
#include "G4Gamma.hh"
#include "G4Element.hh"
#include "G4EmParameters.hh"
#include "G4PhysicsFreeVector.hh"
#include "G4GammaGeneralProcess.hh"
#include "G4Log.hh"
#include "G4LossTableManager.hh"
#include "G4Material.hh"
#include "G4PhysicalConstants.hh"
#include "G4PhysicsTable.hh"
#include "G4ProductionCutsTable.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4VParticleChange.hh"
#include "G4Version.hh"
#include "Randomize.hh"

#include "corecel/data/StateDataStore.hh"
#include "celeritas/global/CoreParams.hh"
#include "celeritas/mat/MaterialParams.hh"
#include "celeritas/mat/MaterialView.hh"
#include "celeritas/phys/PDGNumber.hh"
#include "celeritas/phys/ParticleParams.hh"
#include "celeritas/phys/ParticleTrackView.hh"
#include "celeritas/phys/PhysicsParams.hh"
#include "celeritas/phys/PhysicsTrackView.hh"
#include "celeritas/phys/Process.hh"

#include <algorithm>
#include <array>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace lattice_gamma {
namespace {
void ensure(bool ok,char const* s) {
  if (!ok) throw std::runtime_error(std::string("Photon port: ")+s);
}
G4GammaGeneralProcess* general() {
  auto* p=dynamic_cast<G4GammaGeneralProcess*>(
      G4LossTableManager::Instance()->GetGammaGeneralProcess());
  ensure(p && !p->GetGammaNuclear(),"EM-only Geant4 general process required");
  ensure(G4VERSION_NUMBER==1143,"verified for Geant4 11.4.3 only");
  return p;
}
using Couple=G4MaterialCutsCouple const*;
std::array<Couple,studio::media> couples(unsigned count) {
  auto* cut=G4ProductionCutsTable::GetProductionCutsTable();
  std::array<Couple,studio::media> c{};
  ensure(count>=2 && count<=studio::media && cut->GetTableSize()==count,
         "expected exactly one cuts couple per active material");
  for (unsigned i=0;i<count;++i) {
    Couple v=cut->GetMaterialCutsCouple(i);
    ensure(v && v->GetMaterial() && i==v->GetIndex(),"unexpected material-cuts index");
    auto m=studio::medium_index(v->GetMaterial()->GetName());
    ensure(m<count && !c[m],"unexpected or repeated material-cuts couple");
    c[m]=v;
  }
  for (unsigned m=0;m<count;++m) ensure(c[m],"missing material-cuts couple");
  return c;
}
// Read only G4's own freshly written binary tables. No approximated or tuned
// cross sections. The low-energy region uses splines. The two higher regions
// use linear interpolation in energy over logarithmically spaced knots.
struct Raw {
  G4PhysicsTable table[10];
  explicit Raw(unsigned count) {
    for (int i:{0,1,2,3,4,6,7,8,9}) {
      std::string f="g4-photon-source/";
      f+=(i==0 || i==2 || i==6 ? "LambdaGeneral" : "ProbGeneral");
      f+=std::to_string(i)+".GammaGeneralProc.gamma.dat";
      ensure(table[i].RetrievePhysicsTable(f,false,i<2) && table[i].size()==count,
             "missing or unreadable Geant4 vector");
      for (unsigned j=0;j<count;++j) {
        ensure(table[i][j],"material has no dedicated general-process vector");
        if (i<2) table[i][j]->FillSecondDerivatives();
      }
    }
  }
  ~Raw() {
    for (auto& t:table) t.clearAndDestroy();
  }
  G4PhysicsVector const& get(unsigned i,Couple c) const {
    auto* v=table[i][c->GetIndex()];
    ensure(v && v->GetSpline()==(i<2),"unexpected interpolation type");
    return *v;
  }
  template<int N>
  void band(Band<N>& b,unsigned offset,Couple c,double lo,double hi) const {
    auto& mu=get(offset,c);
    auto& p=get(offset+1,c);
    auto& q=get(offset+2,c);
    ensure(mu.GetVectorLength()==N && p.GetVectorLength()==N && q.GetVectorLength()==N,
           "unexpected Geant4 band size");
    for (int i=0;i<N;++i) {
      auto& a=b.grid[i];
      a={mu.Energy(i)/MeV,mu[i]*mm,p[i],q[i]};
      ensure(mu.Energy(i)==p.Energy(i) && mu.Energy(i)==q.Energy(i)
             && a.mu>0 && std::isfinite(a.mu) && a.cdf1>=0 && a.cdf1<=a.cdf2
             && a.cdf2<=1 && (!i || a.mev>b.grid[i-1].mev),"invalid probability row");
      if (offset==6)
        ensure(get(9,c).GetVectorLength()==N && get(9,c)[i]==1.,"non-EM probability");
    }
    ensure(std::abs(b.grid[0].mev-lo)<1.e-12 && std::abs(b.grid[N-1].mev-hi)<1.e-10,
           "unsupported Geant4 energy bands");
    b.log_min=std::log(b.grid[0].mev);
    b.inv_width=(N-1)/(std::log(b.grid[N-1].mev)-b.log_min);
    for (int i=0;i<N;++i)
      ensure(std::abs((std::log(b.grid[i].mev)-b.log_min)*b.inv_width-i)<1.e-10,
             "unexpected energy node");
  }
};


// Copy the public G4PhysicsVector into a derived value so that the spline
// curvature is read from the same implementation that fills the Geant4 tables.
class Snapshot final : public G4PhysicsVector {
 public:
  explicit Snapshot(G4PhysicsVector const& v):G4PhysicsVector(v) {}
  template<unsigned Max>
  void copy_to(Vector<Max>& dst) const {
    auto n=GetVectorLength();
    ensure(n>=2 && n<=Max,"unexpected Livermore or general vector length");
    dst.n=n;
    ensure(!GetSpline() || secDerivative.size()==n,"missing curvature coefficients");
    for (std::size_t j=0;j<n;++j) {
      dst.data[j]={Energy(j),operator[](j),GetSpline()?secDerivative[j]:0.};
      auto& a=dst.data[j];
      ensure(std::isfinite(a.value) && std::isfinite(a.second) && a.energy>0 &&
             (!j || a.energy>=dst.data[j-1].energy),"invalid vector data");
    }
  }
};

void read_atom(Atom& a,int z,double density) {
  a.z=z;
  a.density=density;
  auto* params=G4EmParameters::Instance();
  bool spline=params->LivermoreDataDir()=="livermore";
  std::string base=params->GetDirLEDATA();
  base+=(spline ? "/livermore/phot_epics2014/pe-" : "/epics2017/phot/pe-");
  auto name=[&](std::string const& key){return base+key+"-"+std::to_string(z)+".dat";};
  auto fit=[&](Fit& f,bool high) {
    std::ifstream in(name(high ? "high" : "low"));
    int rows=0,used=0;
    ensure(bool(in>>rows>>used>>f.threshold) && rows>0 && rows<=32 &&
           used>0 && used<=rows && f.threshold>0,"unexpected photoelectric coefficient file");
    // The final parameter row gives the integrated cross section.
    for (int j=0;j<rows;++j) {
      double shell=0;
      ensure(bool(in>>shell) && shell>0,"invalid shell binding");
      if (high && j==0) a.k_edge=shell;
      if (high && j==rows-1) a.binding=shell;
      for (double& x:f.c) {
        ensure(bool(in>>x) && std::isfinite(x),"unreadable fit coefficient");
        x*=barn;
      }
    }
    return rows;
  };
  int shells=fit(a.high,true);
  ensure(shells==fit(a.low,false) && a.k_edge>=a.binding &&
         a.low.threshold>=a.k_edge && a.low.threshold<a.high.threshold,"incompatible Livermore fits");
  auto grid=[&](auto& out,bool above) {
    G4PhysicsFreeVector v(above && spline);
    std::ifstream input(name(above ? "cs" : "le-cs"));
    ensure(input.good() && v.Retrieve(input,true),"unreadable G4EMLOW cross section vector");
    v.ScaleVector(MeV,barn);
    if (above) v.FillSecondDerivatives();
    Snapshot(v).copy_to(out);
  };
  grid(a.above,true);
  if (shells>1) grid(a.below,false);
  else ensure(a.binding==a.k_edge,"missing lower table");
}

void read_soft(Soft& s,Raw const& raw,Couple c) {
  Snapshot(raw.get(0,c)).copy_to(s.other);
  Snapshot(raw.get(1,c)).copy_to(s.rayleigh_fraction);
  ensure(s.other.n==s.rayleigh_fraction.n &&
         std::abs(s.other.data[0].energy-1.e-4)<1.e-12 &&
         std::abs(s.other.data[s.other.n-1].energy-.15)<1.e-12,"unexpected low band edges");
  auto* mat=c->GetMaterial();
  auto* density=mat->GetVecNbOfAtomsPerVolume();
  s.n=mat->GetNumberOfElements();
  ensure(s.n>=2 && s.n<=studio::elements,"unsupported material composition");
  std::array<bool,studio::max_z+1> seen{};
  for (unsigned j=0;j<s.n;++j) {
    auto z=mat->GetElement(j)->GetZasInt();
    ensure(z>0 && static_cast<unsigned>(z)<=studio::max_z && !seen[z] &&
           std::isfinite(density[j]) && density[j]>0,"invalid elemental component");
    seen[z]=true;
    read_atom(s.atoms[j],z,density[j]);
  }
}

void material_map(Tables& t,celeritas::CoreParams const& core) {
  using namespace celeritas;
  auto pid=core.particle()->find(pdg::gamma());
  ensure(bool(pid) && core.material()->size()==t.count,"unexpected Celeritas material set");
  std::array<bool,studio::media> assigned{};
  for (unsigned j=0;j<t.count;++j) {
    auto id=id_cast<PhysMatId>(j);
    auto m=studio::medium_index(core.material()->id_to_label(id).name);
    ensure(m<t.count && !assigned[m],"unexpected or repeated Celeritas material");
    t.map[j]=m;
    assigned[m]=true;
    // Celeritas sorts by element ID. Compare atom fractions by atomic
    // number so that a harmless difference of component order is allowed.
    auto material=core.material()->get(id);
    auto const& soft=t.medium[m].soft;
    ensure(material.num_elements()==soft.n,"different element count");
    std::array<double,studio::max_z+1> density{};
    double total=0.;
    for (unsigned k=0;k<soft.n;++k) {
      auto const& a=soft.atoms[k];
      density[a.z]=a.density;
      total+=a.density;
    }
    for (unsigned k=0;k<soft.n;++k) {
      auto el=id_cast<ElementComponentId>(k);
      unsigned z=material.element_record(el).atomic_number().unchecked_get();
      ensure(z>0 && z<=studio::max_z && density[z]>0 &&
             std::abs(material.elements()[k].fraction*total/density[z]-1.)<1.e-9,
             "inconsistent element or atom fraction");
      density[z]=0.;
    }
  }
  auto const& pp=core.particle()->host_ref();
  auto const& hp=core.physics()->host_ref();
  StateDataStore<ParticleStateData,MemSpace::host> ps(pp,1);
  StateDataStore<PhysicsStateData,MemSpace::host> hs(hp,1);
  ParticleTrackView particle(pp,ps.ref(),TrackSlotId{0});
  particle=ParticleTrackInitializer{pid,units::MevEnergy{6.}};
  PhysicsTrackView view(hp,hs.ref(),particle,PhysMatId{0},TrackSlotId{0});
  ensure(view.num_particle_processes()==4,"expected exactly four photon processes");
  unsigned mask=0;
  for (unsigned j=0;j<4;++j) {
    auto proc=id_cast<ParticleProcessId>(j);
    auto label=core.physics()->process(view.process(proc))->label();
    unsigned k=4;
    if (label=="Photoelectric effect") k=photoelectric;
    else if (label=="Compton scattering") k=compton;
    else if (label=="Photon annihiliation" || label=="Photon annihilation") k=pair_production;
    else if (label=="Rayleigh scattering") k=rayleigh;
    ensure(k<4 && !(mask&(1u<<k)),"unrecognized photon process");
    ensure(!view.integral_xs_process(proc),"unexpected photon rejection method");
    mask|=1u<<k;
    t.proc[k]=j;
  }
}

template<int N>
void record(std::ofstream& f,int m,int band,Band<N> const& array) {
  for (int i=0;i<N;++i) {
    auto& a=array.grid[i];
    f<<m<<','<<band<<','<<i<<','<<a.mev<<','<<a.mu<<','<<a.cdf1<<','<<a.cdf2<<'\n';
  }
}
} // namespace

void export_reference() {
  auto* p=general();
  ensure(std::filesystem::create_directory("g4-photon-source"),"use a new run directory");
  ensure(p->StorePhysicsTable(G4Gamma::GammaDefinition(),"g4-photon-source",false),
         "Geant4 export failed");
}

void load(State& state,celeritas::CoreParams const* core) {
  ensure(!state.tables && !state.gpu,"duplicate table import");
  auto tables=std::make_unique<Tables>();
  Tables& t=*tables;
  t.count=studio::media_count();
  auto c=couples(t.count);
  t.pair_threshold=2*CLHEP::electron_mass_c2/MeV;
  Raw raw(t.count);
  std::ofstream file("gamma-nodes.csv");
  file<<std::setprecision(17)<<"medium,band,node,mev,mu_mm_inv,cdf1,cdf2\n";
  for (unsigned i=0;i<t.count;++i) {
    auto& m=t.medium[i];
    read_soft(m.soft,raw,c[i]);
    raw.band(m.low,2,c[i],.15,t.pair_threshold);
    raw.band(m.high,6,c[i],t.pair_threshold,100.);
    record(file,i,1,m.low);
    record(file,i,2,m.high);
  }
  file.close();
  ensure(bool(file),"cannot write the photon node ledger");
  if (core) material_map(t,*core);
  state.tables=std::move(tables);
}

// The offline replay is run after event transport. It never changes the random
// stream used for reported energy deposition. Give both implementations the
// actual optical depth and process-selection draw from Geant4.
void verify(State const& state) {
  ensure(state.tables && state.tables->count==studio::media_count(),"missing replay tables");
  auto const& t=*state.tables;
  auto c=couples(t.count);
  Raw raw(t.count);
  auto* process=general();
  auto* engine=G4Random::getTheEngine();
  auto initial=engine->put();
  std::mt19937_64 energies(0x1729256bULL);
  std::uniform_real_distribution<double> draw(0.,1.);
  std::vector<Trial> inputs;
  std::vector<Value> reference;
  auto* gamma=G4Gamma::GammaDefinition();
  for (unsigned m=0;m<t.count;++m) {
    G4Step step;
    for (auto* p : {step.GetPreStepPoint(),step.GetPostStepPoint()}) {
      p->SetMaterialCutsCouple(c[m]);
      p->SetMaterial(const_cast<G4Material*>(c[m]->GetMaterial()));
    }
    for (unsigned i=0;i<49152;++i) {
      double e=i%2 ? .15+draw(energies)*(t.pair_threshold-.15) :
                     t.pair_threshold+draw(energies)*(10-t.pair_threshold);
      if (i<41) e=t.medium[m].low.grid[i].mev;
      if (i>=41 && i<92) e=std::min(10.,t.medium[m].high.grid[i-41].mev);
      if (i==92) e=.15;
      if (i==93) e=std::nextafter(t.pair_threshold,0.);
      if (i==94) e=t.pair_threshold;
      if (i==95) e=std::nextafter(t.pair_threshold,10.);
      if (i==96) e=6.;
      if (i==97) e=10.;
      e=std::max(.15,e);
      if (i>=32768) {
        e=std::max(.0001,.0001*std::exp(draw(energies)*std::log(1500.)));
        unsigned j=i-32768;
        if (!j) e=.0001;
        if (j==1) e=std::nextafter(.15,0.);
        auto& soft=t.medium[m].soft;
        if (j>=2 && j<2+9*soft.n) {
          auto& a=soft.atoms[(j-2)/9];
          unsigned r=(j-2)%9;
          double edge=r<3 ? a.k_edge : r<6 ? a.low.threshold : a.high.threshold;
          if (edge>.0001 && edge<.15) {
            e=r%3==0 ? edge : std::nextafter(edge,r%3==1 ? 0. : 1.);
          }
        }
      }
      unsigned band=e<.15 ? 0 : e<t.pair_threshold ? 2 : 6;
      G4Track track(new G4DynamicParticle(gamma,{0.,0.,1.},e*MeV),0.,{0.,0.,0.});
      step.SetTrack(&track);
      track.SetStep(&step);
      process->StartTracking(&track);
      G4ForceCondition cond=NotForced;
      double length=process->PostStepGetPhysicalInteractionLength(track,0.,&cond)/mm;
      double z=process->GetNumberOfInteractionLengthLeft();
      double mu=mm/process->GetCurrentInteractionLength();
      double photo=0;
      if (!band) photo=mm*process->GetEmProcess("phot")->GetLambda(e*MeV,c[m],G4Log(e*MeV));
      auto cursor=engine->put();
      double q=G4UniformRand();
      ensure(engine->get(cursor),"cannot replay CLHEP stream");
      G4VParticleChange* out=process->PostStepDoIt(track,step);
      auto* chosen=process->GetSelectedProcess();
      ensure(chosen && out,"no selected Geant4 process");
      auto name=chosen->GetProcessName();
      unsigned which=name=="phot" ? photoelectric : name=="compt" ? compton :
                     name=="conv" ? pair_production : name=="Rayl" ? rayleigh : 4;
      ensure(which<4,"unexpected selected process");
      // This standalone oracle has no tracking manager to own secondaries.
      for (int j=0;j<out->GetNumberOfSecondaries();++j) delete out->GetSecondary(j);
      out->Clear();
      process->EndTracking();
      inputs.push_back({e,z,q,m});
      auto prob=[&](unsigned n) { return raw.get(band+n,c[m]).LogVectorValue(e*MeV,G4Log(e*MeV)); };
      double first=band ? prob(1) : photo/mu;
      double second=band ? prob(2) : ((mu-photo)*prob(1)+photo)/mu;
      reference.push_back({mu,length,first,second,which});
    }
  }
  ensure(engine->get(initial),"cannot restore CLHEP state");
  std::vector<Value> actual(inputs.size());
  check_cuda(t,inputs.data(),inputs.size(),actual.data());
  struct Test {
    double mu_abs=0,length_abs=0,length_rel=0,cdf_abs=0;
    unsigned n=0,different=0,chosen[4]{};
  } tests[studio::media][3]{};
  for (std::size_t i=0;i<inputs.size();++i) {
    auto const& a=actual[i];
    auto const& b=reference[i];
    auto const& x=inputs[i];
    auto& v=tests[x.medium][x.mev<.15 ? 0 : 1+int(x.mev>=t.pair_threshold)];
    ensure(a.mu>0 && a.length_mm>0 && b.length_mm>0 && a.cdf1>=0 && a.cdf2<=1
           && a.cdf1<=a.cdf2 && std::isfinite(a.length_mm),"invalid replay result");
    v.mu_abs=std::max(v.mu_abs,std::abs(a.mu-b.mu));
    v.length_abs=std::max(v.length_abs,std::abs(a.length_mm-b.length_mm));
    v.length_rel=std::max(v.length_rel,std::abs(a.length_mm/b.length_mm-1.));
    v.cdf_abs=std::max({v.cdf_abs,std::abs(a.cdf1-b.cdf1),std::abs(a.cdf2-b.cdf2)});
    ++v.n;
    ++v.chosen[b.process];
    v.different+=a.process!=b.process;
  }
  std::ofstream f("gamma-replay.csv");
  f<<std::setprecision(17)
   <<"medium,band,n,phot,compt,conv,rayl,wrong_process,max_mu_abs_mm_inv,max_path_abs_mm,max_path_rel,max_cdf_abs\n";
  bool good=true;
  for (unsigned m=0;m<t.count;++m) for (unsigned b=0;b<3;++b) {
    auto const& v=tests[m][b];
    f<<m<<','<<b<<','<<v.n;
    for (auto n:v.chosen) f<<','<<n;
    f<<','<<v.different<<','<<v.mu_abs<<','<<v.length_abs<<','<<v.length_rel<<','<<v.cdf_abs<<'\n';
    good=good && v.n>10000 && !v.different && v.length_rel<1.e-11 && v.cdf_abs<1.e-12;
  }
  f.close();
  ensure(bool(f) && good,"reference/GPU tests disagree");
}
} // namespace lattice_gamma
