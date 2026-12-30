// Test G4VEnergyLossProcess::AlongStepDoIt in a dedicated, non-fluctuating
// experiment. Complete simulation histories are not repeated in this check.
#include "Lepton.hh"
#include "StudioMedia.hh"
#include "G4Electron.hh"
#include "G4EmParameters.hh"
#include "G4LossTableManager.hh"
#include "G4Material.hh"
#include "G4PhysicsVector.hh"
#include "G4Positron.hh"
#include "G4ProductionCutsTable.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VEnergyLossProcess.hh"
#include "Randomize.hh"
#include "corecel/data/StateDataStore.hh"
#include "celeritas/global/CoreParams.hh"
#include "celeritas/mat/MaterialParams.hh"
#include "celeritas/phys/PDGNumber.hh"
#include "celeritas/phys/ParticleParams.hh"
#include "celeritas/phys/PhysicsParams.hh"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace lattice_el {
namespace {
void check(bool ok,char const* message) {
  if (!ok) throw std::runtime_error(std::string("Lepton probe: ")+message);
}
// Lookup by name on both sides. A shared table order cannot be assumed
// even when the lists contain exactly the same materials and cuts.
struct Medium {
  G4MaterialCutsCouple const* couple{};
  PhysMatId id{};
};
std::array<Medium,studio::media> media_map(CoreParams const& core,unsigned n) {
  auto* table=G4ProductionCutsTable::GetProductionCutsTable();
  check(n>0 && n<=studio::media && core.material()->size()==n &&
        core.material()->num_materials()==n,"unexpected material count");
  std::array<Medium,studio::media> media{};
  for(unsigned i=0;i<n;++i) {
    auto id=id_cast<PhysMatId>(i);
    auto m=studio::medium_index(core.material()->id_to_label(id).name);
    check(m<n && !media[m].id,"duplicate or inactive Celeritas medium");
    media[m].id=id;
  }
  for(unsigned m=0;m<n;++m) {
    auto const* name=studio::medium_name(m);
    for(std::size_t i=0;i<table->GetTableSize();++i) {
      auto const* c=table->GetMaterialCutsCouple(i);
      if(c->GetMaterial()->GetName()!=name) continue;
      check(!media[m].couple,"ambiguous Geant4 production cuts");
      media[m].couple=c;
    }
    check(media[m].couple && media[m].id,"missing medium");
  }
  return media;
}
double max_difference(Result const& x,Result const& ref) {
  auto error=[](double a,double b) {
    if(a==b) return 0.;
    return b>0. ? std::abs(a/b-1.) : std::numeric_limits<double>::infinity();
  };
  return std::max({error(x.dedx,ref.dedx),error(x.range,ref.range),
                   error(x.limit,ref.limit),error(x.loss,ref.loss)});
}
class Curve final : public G4PhysicsVector {
 public:
  explicit Curve(G4PhysicsVector const& v):G4PhysicsVector(v) {}
  void save(lattice_gamma::Vector<1024>& vec) const {
    auto n=GetVectorLength();
    check(n>=2 && n<=1024 && (!GetSpline() || secDerivative.size()==n),"bad spline");
    vec.n=n;
    for (unsigned i=0;i<n;++i) {
      vec.data[i]={Energy(i),operator[](i),GetSpline()?secDerivative[i]:0.};
      check(Energy(i)>0 && (!i || Energy(i)>Energy(i-1)) && operator[](i)>0
            && std::isfinite(vec.data[i].second),"bad node");
    }
  }
};
Tables extract(G4VEnergyLossProcess* proc,G4MaterialCutsCouple const* couple) {
  auto* em=G4EmParameters::Instance();
  Tables t{};
  t.medium=studio::medium_index(couple->GetMaterial()->GetName());
  auto load=[&](G4PhysicsTable* table,auto& dst){
    auto idx=couple->GetIndex();
    check(table && table->size()>idx && (*table)[idx],"missing vector");
    Curve(*(*table)[idx]).save(dst);
  };
  load(proc->DEDXTable(),t.dedx);
  load(proc->RangeTableForLoss(),t.range);
  load(proc->InverseRangeTable(),t.inverse);
  check(MeV==1. && mm==1. && !em->UseCutAsFinalRange(),"unexpected Geant4 configuration");
  t.min_kinetic=proc->MinKinEnergy();
  t.stop=em->LowestElectronEnergy();
  t.linear_limit=em->LinearLossLimit();
  check(t.min_kinetic>0 && t.stop>0 && t.linear_limit>0,"invalid limits");
  return t;
}
Record geant(G4ParticleDefinition* part,G4VEnergyLossProcess* proc,
             G4MaterialCutsCouple const* couple,double e,double fraction) {
  Record row{};
  G4Step step;
  G4Track track(new G4DynamicParticle(part,{0.,0.,1.},e),0.,{0.,0.,0.});
  auto* point=step.GetPreStepPoint();
  point->SetMaterialCutsCouple(couple);
  point->SetMaterial(const_cast<G4Material*>(couple->GetMaterial()));
  point->SetKineticEnergy(e);
  point->SetMomentumDirection({0.,0.,1.});
  track.SetStep(&step);
  step.SetTrack(&track);
  proc->StartTracking(&track);
  G4ForceCondition force=NotForced;
  proc->PostStepGetPhysicalInteractionLength(track,0.,&force);
  double safety=0.;
  G4GPILSelection where=NotCandidateForSelection;
  double limit=proc->AlongStepGetPhysicalInteractionLength(track,0.,DBL_MAX,safety,&where);
  check(limit>0 && limit<1e8,"inactive energy loss");
  double step_mm=limit*fraction;
  row.input={e,step_mm};
  track.SetStepLength(step_mm);
  step.SetStepLength(step_mm);
  auto* change=proc->AlongStepDoIt(track,step);
  check(change && change->GetNumberOfSecondaries()==0,"unexpected secondary after mean loss");
  row.ref={proc->GetDEDX(e,couple),proc->GetRange(e,couple),limit,change->GetLocalEnergyDeposit()};
  change->Clear();
  proc->EndTracking();
  return row;
}
}

// Preflight for the three parts of the active restricted energy-loss chain.
// Query both charges in every active medium. A library name is not evidence
// that a specific set of tables was actually selected.
static bool inspect_loss_splines(CoreParams const& core,bool report) {
  auto const n=studio::media_count();
  auto const media=media_map(core,n);
  auto const& pp=core.particle()->host_ref();
  auto const& hp=core.physics()->host_ref();
  StateDataStore<ParticleStateData,MemSpace::host> ps(pp,1);
  StateDataStore<PhysicsStateData,MemSpace::host> hs(hp,1);
  unsigned checks=0,splines=0;
  for (auto charge:{pdg::electron(),pdg::positron()}) {
    auto pid=core.particle()->find(charge);
    check(bool(pid),"missing charge");
    ParticleTrackView particle(pp,ps.ref(),TrackSlotId{0});
    particle=ParticleTrackInitializer{pid,units::MevEnergy{1.}};
    for (unsigned i=0;i<n;++i) {
      auto mid=media[i].id;
      PhysicsTrackView v(hp,hs.ref(),particle,mid,TrackSlotId{0});
      for (auto key:{v.energy_loss_grid(),v.range_grid(),v.inverse_range_grid()}) {
        check(bool(key),"missing energy-loss grid");
        ++checks;
        splines+=!hp.uniform_grids[key].derivative.empty();
      }
    }
  }
  check(checks==6*n && (!splines || splines==checks),"inconsistent interpolation");
  if(report) std::cout<<"loss_splines="<<splines<<" loss_tables="<<checks<<std::endl;
  return splines==checks;
}
bool has_loss_splines(CoreParams const& core) {
  return inspect_loss_splines(core,true);
}

bool verify_medium(CoreParams const& core, PhysMatId id, unsigned index) {
  return id && id.get()<core.material()->size() && index<studio::media_count() &&
      core.material()->id_to_label(id).name==studio::medium_name(index);
}

void verify(CoreParams const& core) {
  auto* em=G4EmParameters::Instance();
  check(!em->LossFluctuation(),"use only in the controlled nonfluctuating run");
  auto* rng=G4Random::getTheEngine();
  auto initial=rng->put();
  auto const n=studio::media_count();
  auto const media=media_map(core,n);
  bool const splines=inspect_loss_splines(core,false);
  std::ofstream out("lepton-replay.csv");
  out<<"pdg,material,index,fraction,mev,step_mm";
  for (auto const* name:{"g4","host","device","port"})
    for (auto const* field:{"dedx","range","limit","loss"}) out<<','<<name<<'_'<<field;
  out<<'\n'<<std::setprecision(17);
  std::vector<double> grid;
  for (unsigned i=0;i<=256;++i) grid.push_back(.01*std::pow(1000.,i/256.));
  for (double e:{.02,.05,.1,.2,.5,1.,2.,3.,4.,5.,6.,8.,9.}) grid.push_back(e);
  std::array<double,4> fractions{.01,.1,.5,.85};
  auto const& pp=core.particle()->host_ref();
  auto const& hp=core.physics()->host_ref();
  StateDataStore<ParticleStateData,MemSpace::host> ps(pp,1);
  StateDataStore<PhysicsStateData,MemSpace::host> hs(hp,1);
  for (int pdg_code:{11,-11}) {
    G4ParticleDefinition* charge=pdg_code==11
        ? static_cast<G4ParticleDefinition*>(G4Electron::ElectronDefinition())
        : static_cast<G4ParticleDefinition*>(G4Positron::PositronDefinition());
    auto* proc=G4LossTableManager::Instance()->GetEnergyLossProcess(charge);
    auto pid=core.particle()->find(pdg_code==11 ? pdg::electron() : pdg::positron());
    check(proc && pid,"missing particle or ionization process");
    for (unsigned m=0;m<n;++m) {
      auto const* name=studio::medium_name(m);
      auto const* couple=media[m].couple;
      auto mid=media[m].id;
      auto table=extract(proc,couple);
      check(table.medium==m,"wrong Geant4 medium");
      std::cout<<"lepton_replay="<<pdg_code<<' '<<name<<" nodes="<<table.dedx.n
               <<" range_nodes="<<table.range.n<<" lin="<<table.linear_limit
               <<" stop="<<table.stop<<std::endl;
      std::vector<Record> records;
      for (double e:grid) {
        for (double f:fractions) {
          auto row=geant(charge,proc,couple,e,f);
          ParticleTrackView particle(pp,ps.ref(),TrackSlotId{0});
          particle=ParticleTrackInitializer{pid,units::MevEnergy{e}};
          PhysicsTrackView physics(hp,hs.ref(),particle,mid,TrackSlotId{0});
          row.host=current(particle,physics,row.input,table.stop);
          records.push_back(row);
        }
      }
      test_device(core,pid,mid,table,records.data(),records.size());
      unsigned i=0;
      for (auto const& row:records) {
        out<<pdg_code<<','<<name<<','<<i/4<<','<<fractions[i%4]<<','<<row.input.mev<<','<<row.input.mm;
        for (auto const& p:{row.ref,row.host,row.device,row.port}) {
          check(std::isfinite(p.dedx+p.range+p.limit+p.loss) &&
                p.dedx>0 && p.range>0 && p.limit>0 && p.loss>=0 && p.loss<=row.input.mev,
                "invalid loss record");
          out<<','<<p.dedx<<','<<p.range<<','<<p.limit<<','<<p.loss;
        }
        // Same tolerances as the original independent lepton probe. A linear
        // import has a separate accuracy study and is not a spline replay.
        check(max_difference(row.host,row.device)<1.e-10,"host/device lepton mismatch");
        check(max_difference(row.port,row.ref)<1.e-10,"transport table replay mismatch");
        if(splines) check(max_difference(row.device,row.ref)<1.e-9,"active spline mismatch");
        out<<'\n';
        ++i;
      }
    }
  }
  out.close();
  check(out && rng->get(initial),"failed to finish diagnostic");
}
}
