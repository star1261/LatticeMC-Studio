// Serial GPU transport or Geant4 CPU reference with a shared, atomic grid.
#include "RunLimits.hh"
#include "WaterDelivery.hh"
#include "QueuePolicy.hh"
#include "Repeat.hh"
#include <mutex>
#include <future>
#include <algorithm>
#include <cstdlib>
#include "G4MTRunManager.hh"
#include "G4UserRunAction.hh"
#include "accel/SharedParams.hh"
#ifdef STUDIO_FAST_CT_INPUT
#  include "ct_input/Dispatch.hh"
#endif
#include "celeritas/global/Stepper.hh"
#include "celeritas/global/ActionSequence.hh"
#include "celeritas/phys/ParticleParams.hh"
#include "celeritas/phys/PDGNumber.hh"
#include "celeritas/phys/Primary.hh"
#include "celeritas/Units.hh"
#include "celeritas/phys/CutoffParams.hh"
#include "celeritas/mat/MaterialParams.hh"
#include "celeritas/mat/MaterialView.hh"
#include "G4Material.hh"
#include "G4Element.hh"
#include "G4ProductionCutsTable.hh"
#include "G4ProductionCuts.hh"
#include "G4MaterialCutsCouple.hh"
#include "Score.hh"
#include "Precision.hh"
#include "Spectrum.hh"
#include "DevicePrecision.hh"
#include "Resident.hh"
#include "DeviceLoop.hh"
#include "HostSites.hh"
#include "CtTarget.hh"
#include "GridShape.hh"
#include "CtGeometry.hh"
#include "DoseGridIO.hh"
#include "SparseExpand.hh"
#include <filesystem>
#include <sstream>
#ifdef STUDIO_CT_NAV
#  include "Guard.hh"
#endif
#include "Trace.hh"
#include "WaterPhantom.hh"
#include "G4Event.hh"
#include "G4PrimaryParticle.hh"
#include "G4PrimaryVertex.hh"
#include <atomic>
#include <numeric>
#include <stdexcept>
#include "CeleritasG4.hh"
#include "corecel/sys/Device.hh"
#include "FTFP_BERT.hh"
#include "G4EmStandardPhysics.hh"
#include "GeneralGamma.hh"
#include "UrbanAction.hh"
#include "Symmetry.hh"
#include "PhotonDispatch.hh"
#include "Compton.hh"
#include "G4EmParameters.hh"
#include "G4Electron.hh"
#include "G4Positron.hh"
#include "G4ProcessManager.hh"
#include "G4VProcess.hh"
#include "G4Gamma.hh"
#include "G4ParticleGun.hh"
#include "G4RunManagerFactory.hh"
#include "G4SDManager.hh"
#include "G4Step.hh"
#include "G4VSensitiveDetector.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"

#include <utility>
#include <vector>
#include <cstdint>
#include <cstring>
#include "G4UserEventAction.hh"
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <random>
#include <string>

#include "celeritas/global/CoreParams.hh"
#include "celeritas/track/TrackInitParams.hh"
#include "corecel/sys/ActionRegistry.hh"
#include "celeritas/alongstep/AlongStepGeneralLinearAction.hh"
#include "celeritas/phys/PhysicsParams.hh"
#include "celeritas/phys/Model.hh"
#include "celeritas/phys/Applicability.hh"
#include "geocel/VolumeParams.hh"
void check_geometry(celeritas::CoreParams const&);
void check_ct_geometry(celeritas::CoreParams const&);
void probe_celer_photons(celeritas::CoreParams const&,bool);
void probe_geant_photons();
namespace lattice_el {
  void verify(celeritas::CoreParams const&);
  bool has_loss_splines(celeritas::CoreParams const&);
}
namespace lattice_conv { void verify(); }
// Evaluate the electron SB element CDF at 5 MeV. Form the probabilities
// at both neighboring grid nodes before linear interpolation on E, as in
// ElementCdfCalculator and TabulatedElementSelector. Do not advance the RNG.
double report_sb(celeritas::CoreParams const& core, celeritas::PhysMatId id) {
  using namespace celeritas;
  auto water=core.material()->get(id);
  auto action=core.action_reg()->find_action("brems-sb");
  auto electron=core.particle()->find(pdg::electron());
  for(unsigned i=0;i<core.physics()->num_models();++i) {
    auto const& model=core.physics()->model(id_cast<ModelId>(i));
    if (model->action_id()!=action) continue;
    for (auto app:model->applicability()) {
      if (app.particle!=electron) continue;
      app.material=id;
      auto grids=model->micro_xs(app);
      if (water.num_elements()!=2 || grids.size()!=2) throw std::runtime_error("Water SB table");
      double w[2][2]={},e0=0.,e1=0.;
      constexpr double energy_mev=5.;
      for (unsigned j=0;j<2;++j) {
        auto const& table=grids.at(j);
        double lo=table.x[Bound::lo],hi=table.x[Bound::hi];
        if (!(lo<std::log(5.) && hi>std::log(5.)) || table.y.size()<2)
          throw std::runtime_error("Invalid SB grid");
        double step=(hi-lo)/(table.y.size()-1);
        auto k=static_cast<std::size_t>((std::log(energy_mev)-lo)/step);
        e0=std::exp(lo+k*step);
        e1=std::exp(lo+(k+1)*step);
        auto eid=id_cast<ElementComponentId>(j);
        int z=water.element_record(eid).atomic_number().unchecked_get();
        if (z!=1 && z!=8) throw std::runtime_error("Unexpected water element");
        for (int b=0;b<2;++b)
          w[b][z==8]=table.y.at(k+b)*water.elements()[j].fraction;
      }
      double prob[2];
      for(int b=0;b<2;++b) {
        if (!(w[b][0]>0. && w[b][1]>0.)) throw std::runtime_error("Invalid SB weight");
        prob[b]=w[b][1]/(w[b][0]+w[b][1]);
      }
      const double t=(energy_mev-e0)/(e1-e0);
      const double oxygen=prob[0]+t*(prob[1]-prob[0]);
      std::cout<<std::setprecision(16)<<"sb_check_mev="<<energy_mev
               <<" p_oxygen="<<oxygen<<'\n';
      std::cout<<"sb_bracket_mev="<<e0<<" "<<e1<<" p_nodes="<<prob[0]<<" "<<prob[1]<<'\n';
      return oxygen;
    }
  }
  throw std::runtime_error("Water SB model unavailable");
}
void report_g4_cuts() {
  auto* table=G4ProductionCutsTable::GetProductionCutsTable();
  for (std::size_t i=0;i<table->GetTableSize();++i) {
    auto* pair=table->GetMaterialCutsCouple(i);
    auto const* material=pair->GetMaterial();
    std::cout << std::setprecision(16) << "material_g4=" << material->GetName()
              << " " << material->GetDensity()/(g/cm3)
              << " " << material->GetRadlen()/mm << '\n';
    std::cout << "elements_g4=" << material->GetName();
    for (unsigned j=0;j<material->GetNumberOfElements();++j) {
      auto const* el=material->GetElement(j);
      std::cout<<" "<<el->GetZasInt()<<"@"<<el->GetIndex();
    }
    std::cout<<'\n';
    for(int k=0;k<3;++k) {
      std::cout << std::setprecision(15) << "cut_g4=" << pair->GetMaterial()->GetName()
                << " " << k << " " << pair->GetProductionCuts()->GetProductionCut(k)/mm
                << " " << table->GetEnergyCutsVector(k)->at(i)/MeV << '\n';
    }
  }
}
void report_gpu_cuts(celeritas::CoreParams const& core) {
  bool comparable=true;
  double oxygen=-1;
  unsigned checked=0;
  std::array<bool,studio::media> media_seen{};
  for (unsigned i=0; i<core.material()->size(); ++i) {
    auto id=celeritas::id_cast<celeritas::PhysMatId>(i);
    auto const& name=core.material()->id_to_label(id).name;
    auto material=core.material()->get(id);
    auto const* ref=G4Material::GetMaterial(name,false);
    if (!ref) throw std::runtime_error("Unknown material in Celeritas");
    const double unit=celeritas::units::centimeter.value();
    const double rho=material.density()*unit*unit*unit/celeritas::units::gram.value();
    const double x0=material.radiation_length()/celeritas::units::millimeter.value();
    std::cout << std::setprecision(16) << "material_cel=" << name
              << " " << rho << " " << x0 << '\n';
    std::cout << "elements_cel=" << name;
    for (unsigned j=0;j<material.num_elements();++j) {
      auto eid=celeritas::id_cast<celeritas::ElementComponentId>(j);
      std::cout<<" "<<material.element_record(eid).atomic_number().unchecked_get()
               <<"@"<<material.element_id(eid).get();
    }
    std::cout<<'\n';
    if (name=="G4_WATER") oxygen=report_sb(core,id);
    comparable=comparable && std::abs(rho/(ref->GetDensity()/(g/cm3))-1.)<1e-4
               && std::abs(x0/(ref->GetRadlen()/mm)-1.)<1e-4;
    ++checked;
    auto const slot=studio::medium_index(name);
    if (slot>=studio::media_count() || media_seen[slot])
      throw std::runtime_error("Duplicate or inactive Celeritas material");
    media_seen[slot]=true;
    auto cut=core.cutoff()->get(id);
    int k=0;
    for (auto pdg : {celeritas::pdg::gamma(),celeritas::pdg::electron(),celeritas::pdg::positron()}) {
      auto pid=core.particle()->find(pdg);
      std::cout << std::setprecision(15) << "cut_gpu=" << core.material()->id_to_label(id).name
                << " " << k++ << " " << cut.range(pid)/celeritas::units::millimeter.value()
                << " " << cut.energy(pid).value() << '\n';
    }
  }
  auto* flag=std::getenv("LAB_STOCK_CONTROL");
  const bool control=flag && std::string(flag)=="1";
  auto* orderFlag=std::getenv("LAB_ORDER_CONTROL");
  const bool orderControl=orderFlag && std::string(orderFlag)=="1";
  // Gross regression check for this water fixture only, not a dose tolerance.
  bool matchedOrder=oxygen>0.5 && oxygen<1.;
  std::cout<<"element_match="<<int(matchedOrder)<<" order_control="<<int(orderControl)<<'\n';
  std::cout << "material_match=" << int(comparable) << " stock_control=" << int(control)
            << std::endl;
  // Fail before submission of primaries. Only the explicit, labelled negative
  // control can use the unmodified 0.7.1 library with discrepant X0.
  if (checked!=studio::media_count() || control==comparable || !(oxygen>0. && oxygen<1.)
      || orderControl==matchedOrder) {
    std::cerr << "Material preflight failed. Check the loaded Celeritas library, "
                 "density, radiation length, element grids or control flags." << std::endl;
    std::quick_exit(28);
  }
}
celeritas::ParticleId gamma_id(celeritas::CoreParams const& core) {
  auto gamma=core.particle()->find(celeritas::pdg::gamma());
  if (!gamma) throw std::runtime_error("No gamma ID for scoring");
  return gamma;
}
celeritas::VolumeId studio_volume(celeritas::CoreParams const& core, const char* name) {
  return core.volume()->volume_labels().find_unique(name);
}
celeritas::VolumeId water_volume(celeritas::CoreParams const& core) {
  return core.volume()->volume_labels().find_unique("Water");
}

namespace {
lattice_repeat::Plan replicates;
int batches = 50;
unsigned sourceSeed = 12791;
int packet = 1;
int threads = 1;
int firstEvent = 0; // changed by the MT master only between completed BeamOn calls
int precisionBp = 0;
bool mt = false;
bool hostOnly = false;
bool overlap = false;
int narrow = 0;
bool attenuation = false;
bool indexed = false;
thread_local int eventNumber = -1;
std::vector<std::uint64_t> packetHash;
int option(const char* key, int dflt) {
  auto p = std::getenv(key);
  return p ? std::stoi(p) : dflt;
}
void add_atomic(double& destination, double add) {
  double old;
  __atomic_load(&destination, &old, __ATOMIC_RELAXED);
  while (true) {
    double update = old + add;
    if (__atomic_compare_exchange(&destination, &old, &update, true,
                                  __ATOMIC_RELAXED, __ATOMIC_RELAXED)) return;
  }
}
constexpr int directions = 24;
int rays_per_spot = 50;
Lattice lattice;
int vertices = 8;
thread_local std::uint64_t sourceHash = 14695981039346656037ULL;
void hashValue(double value) {
  std::uint64_t bits;
  std::memcpy(&bits, &value, sizeof(bits));
  sourceHash = (sourceHash ^ bits) * 1099511628211ULL;
}
int energyKev = 6000;
Spectrum spectrum;
int sourceEngine=0; // 0=historical mt19937, 1=host counter, 2=device counter
int deviceLoop=0;
int sourceReplay=0;
std::atomic<std::uint64_t> auditedPlanPrimaries{0};
lattice_source::Parameters sourceParameters;
water_delivery::Source rtWater;
lattice_points::Set pointSet{};
std::atomic<std::uint32_t> hostAngles[lattice_source::max_angle_bins]{};
std::uint32_t deviceAngles[lattice_source::max_angle_bins]{};
int actionProfile = 0;
int scheduling = 0;
int photons = directions * 8 * rays_per_spot;
double coordinate(int k) {return (k-(lattice.side-1)*.5)*lattice.spacing*mm;}
using Clock = std::chrono::steady_clock;
// Separately measured electromagnetic-only reference for the photon port.
class ElectromagneticOnly final : public G4VModularPhysicsList {
 public:
  ElectromagneticOnly() {
    SetVerboseLevel(0);
    SetDefaultCutValue(0.7*mm);
    RegisterPhysics(new G4EmStandardPhysics(0));
  }
};

// Deliberately nonphysical negative control, isolated from production paths.
class NoMscControl final : public FTFP_BERT {
 public:
  NoMscControl() : FTFP_BERT(0) {}
  void ConstructProcess() override {
    FTFP_BERT::ConstructProcess();
    for (G4ParticleDefinition* p : std::array<G4ParticleDefinition*,2>{
             G4Electron::Definition(), G4Positron::Definition()}) {
      auto* pm = p->GetProcessManager();
      int removed=0;
      for (int i=pm->GetProcessListLength()-1; i>=0; --i) {
        auto* proc=(*pm->GetProcessList())[i];
        if (proc->GetProcessName()=="msc") {
          if (pm->RemoveProcess(i)!=proc) throw std::runtime_error("Remove msc failed");
          ++removed;
        }
      }
      if (removed!=1) throw std::runtime_error("Expected one msc process per charge");
    }
  }
};
struct Scores {
  Grid gpu{};
  std::vector<double> energy, independent;
  std::size_t packed_values{};
  std::vector<unsigned char> regionalMask;
  std::unique_ptr<lattice_sites::HostSites> hostSites;
  studio_target::Reference ct_reference;
  std::vector<Batch> batch;
  std::vector<Attenuation> transmission;
  std::mutex guard;
  int finished = 0;
  Clock::time_point begin, first, last;
  // Wall times only. The action callback runs inside SharedParams.
  struct SetupTiming {
    double shared{}, actions{}, photon_tables{}, stepper{}, field{};
    bool pending{};
  } timing;
  bool device = false;
  std::vector<Checkpoint> checkpoints;
  std::unique_ptr<lattice_source::Store> source;
  std::unique_ptr<lattice_precision::Device> precision;
  std::uint64_t polls{},uploaded{},checkpointBytes{};
  int deviceBatches{},hostBatches{};
  std::uint64_t verifiedPrimaries{};
  unsigned graphBatches{},graphNodes{},graphIterations{};
  lattice_loop::RunReport series;
  bool reached() {
    if (!precisionBp || finished*packet<600 || finished*packet%100) return false;
    if (sourceEngine==2) {
      if(!precision || !source) throw std::runtime_error("Missing resident precision state");
      double elapsed=std::chrono::duration<double>(Clock::now()-begin).count();
      checkpoints.push_back(precision->checkpoint(finished,packet,source->hashes(),precisionBp,
                           checkpoints.empty() ? 0 : checkpoints.back().streak,elapsed));
      checkpoints.back().elapsed=std::chrono::duration<double>(Clock::now()-begin).count();
      checkpointBytes+=sizeof(Checkpoint);
      return checkpoints.back().streak==2;
    }
    if (!mt) read_batches(gpu,batch.data(),finished);
    if (!mt) checkpointBytes+=sizeof(Batch)*finished*gpu.shards;
    double elapsed = std::chrono::duration<double>(Clock::now()-begin).count();
    checkpoints.push_back(measure(batch,finished,packet,packetHash,precisionBp,
                           checkpoints.empty() ? 0 : checkpoints.back().streak,elapsed));
    if(hostSites && !hostSites->update(finished)) checkpoints.back().streak=0;
    checkpoints.back().elapsed=std::chrono::duration<double>(Clock::now()-begin).count();
    return checkpoints.back().streak==2;
  }
};

class DoseDetector final : public G4VSensitiveDetector {
 public:
  explicit DoseDetector(Scores& s) : G4VSensitiveDetector("waterSD"), scores_(s) {}
  G4bool ProcessHits(G4Step* step, G4TouchableHistory*) override {
    const double de = step->GetTotalEnergyDeposit()/MeV;
    if (attenuation && step->GetTrack()->GetParentID()==0 &&
        step->GetTrack()->GetDefinition()==G4Gamma::GammaDefinition() &&
        std::abs(step->GetPreStepPoint()->GetPosition().z()/mm-Attenuation::start_mm)<1.e-8) {
      auto const* proc=step->GetPostStepPoint()->GetProcessDefinedStep();
      unsigned j=4;
      if (proc) {
        auto const& name=proc->GetProcessName();
        if (name=="phot") j=0;
        else if (name=="compt") j=1;
        else if (name=="conv") j=2;
        else if (name=="Rayl") j=3;
      }
      scores_.transmission.at(eventNumber).record(step->GetPostStepPoint()->GetPosition().z()/mm,j);
    }
    if (!trace::rows.empty() && step->GetTrack()->GetParentID()==0) {
      auto const* a=step->GetPreStepPoint();
      auto const* b=step->GetPostStepPoint();
      double p[3],q[3],u[3],v[3];
      for (int k=0;k<3;++k) {
        p[k]=a->GetPosition()[k]/mm;
        q[k]=b->GetPosition()[k]/mm;
        u[k]=a->GetMomentumDirection()[k];
        v[k]=b->GetMomentumDirection()[k];
      }
      auto const* pr=b->GetProcessDefinedStep();
      int code=0;
      if (pr) {
        auto const& s=pr->GetProcessName();
        code=s=="eIoni" ? 1 : s=="msc" ? 2 : s=="eBrem" ? 3 : s=="Transportation" ? 4 : 5;
      }
      trace::sample(eventNumber,step->GetTrack()->GetCurrentStepNumber(),
                    a->GetKineticEnergy()/MeV,b->GetKineticEnergy()/MeV,de,
                    step->GetStepLength()/mm,p,q,u,v,code);
    }
    if (de <= 0) return false;
    if (scores_.gpu.split) {
      auto& b = scores_.batch.at(eventNumber);
      auto const a=step->GetPreStepPoint()->GetPosition()/mm;
      auto const z=step->GetPostStepPoint()->GetPosition()/mm;
      double u[]={a.x(),a.y(),a.z()}, w[]={z.x(),z.y(),z.z()};
      const bool neutral=step->GetTrack()->GetDefinition()->GetPDGCharge()==0;
      auto const& mesh=scores_.gpu.independent;
      if (mesh.energy) {
        DoseChord portion(u,w,neutral,scores_.gpu.shape,mesh);
        int index;
        double fraction;
        while (portion.next(index,fraction)) {
          if (index<0 || !std::isfinite(de)) {++b.outside; return false;}
          std::size_t row=mesh.blocks ? std::size_t(eventNumber/50)*mesh.stride() : 0;
          add_atomic(mesh.energy[row+index],fraction*de);
        }
        if (mesh.blocks) {
          // Full CT transport ledger is independent of the masked tally.
          // A hit outside the box never becomes a zero-dose voxel inside.
          b.edep[0]+=de;
          ++b.hits;
          return true;
        }
      }
      Chord line(u,w,neutral,scores_.gpu.shape);
      Voxel cell;
      double f;
      while (line.next(cell,f,scores_.gpu.lattice,
                       scores_.regionalMask.empty() ? nullptr : scores_.regionalMask.data())) {
        if (cell.index<0 || !std::isfinite(de)) {++b.outside; return false;}
        b.edep[cell.region] += f*de;
        if (scores_.ct_reference.enabled()) scores_.ct_reference.add(eventNumber,cell.index,f*de);
        if (scores_.hostSites && (cell.region || scores_.gpu.mid_bp>=0))
          scores_.hostSites->add(eventNumber,cell,f*de);
        if (mt) add_atomic(scores_.energy[cell.index],f*de);
        else scores_.energy[cell.index] += f*de;
      }
      ++b.hits;
      return true;
    }
    const auto p = (step->GetPreStepPoint()->GetPosition()
                    + step->GetPostStepPoint()->GetPosition()) * (0.5/mm);
    auto v = locate(p.x(), p.y(), p.z(), scores_.gpu.shape,scores_.gpu.lattice);
    auto& b = scores_.batch.at(eventNumber);
    if (v.index < 0 || !std::isfinite(de)) { ++b.outside; return false; }
    ++b.hits;
    b.edep[v.region] += de;
    if (mt) add_atomic(scores_.energy[v.index], de);
    else scores_.energy[v.index] += de;
    return true;
  }
 private:
  Scores& scores_;
};

class ScoredWater final : public WaterPhantom {
 public:
  explicit ScoredWater(Scores& scores) : WaterPhantom(true), scores_(scores) {}
  void ConstructSDandField() override {
    auto* sd = new DoseDetector(scores_);
    G4SDManager::GetSDMpointer()->AddNewDetector(sd);
    if(studio::is_ct()) SetSensitiveDetector("CTVoxel",sd);
    else for(unsigned k=1;k<studio::media_count();++k)
      SetSensitiveDetector(studio::volume_name(k),sd);
  }
 private:
  Scores& scores_;
};

// Pure CPU sampling. The worker never calls Geant4, CUDA or the stepper.
// One writer per packetHash element, read only after joining all tasks.
template<class Emit>
int sample(int event_id, Emit emit) {
    if(sourceEngine) {
      if(sourceEngine!=1) throw std::runtime_error("Unexpected host sampling");
      const int nAngles=lattice_source::angle_bins(pointSet);
      std::uint32_t localAngles[lattice_source::max_angle_bins];
      std::fill_n(localAngles,nAngles,0u);
      int count=0;
      for(int j=0;j<packet;++j) {
        int index=event_id*packet+j;
        std::uint64_t digest=0;
        for(int i=0;i<photons;++i) {
          std::uint32_t ord=index*photons+i;
          int bin=0;
          auto r=rtWater.active() ? rtWater.get(sourceParameters,ord) :
                 lattice_source::generate(sourceParameters,ord,lattice.side==0 ? &pointSet : nullptr,
                                          nAngles ? &bin : nullptr);
          if(nAngles) ++localAngles[bin];
          digest^=lattice_source::fingerprint(r,ord);
          if(r.bin>=0) spectrum.record(event_id,r.bin);
          emit(count++,G4ThreeVector(r.x*mm,r.y*mm,r.z*mm),
               G4ThreeVector(r.dx,r.dy,r.dz),r.kev);
        }
        packetHash.at(index)=digest;
      }
      for(int k=0;k<nAngles;++k)
        if(localAngles[k]) hostAngles[k].fetch_add(localAngles[k],std::memory_order_relaxed);
      return count;
    }
    std::mt19937 rng_{sourceSeed};
    std::uniform_real_distribution<double> unit_{0.,1.};
    int count = 0;
    for (int q=0; q<packet; ++q) {
      int i = event_id*packet + q;
      if (indexed) {
        // Stable stream per source packet, independent of scheduling.
        rng_.seed(sourceSeed + 2654435761u * static_cast<unsigned>(i));
        sourceHash = 14695981039346656037ULL;
        hashValue(static_cast<double>(energyKev));
        hashValue(narrow==2 ? 11. : 22.);
      }
      // Each event includes the same number of rays per angle and target.
      for (int a = 0; a < directions; ++a) {
        const double angle = narrow ? 0.0 : (a + 0.5) * 360 * deg / directions;
        const G4ThreeVector axis(std::sin(angle), 0, std::cos(angle));
        const G4ThreeVector transverse(std::cos(angle), 0, -std::sin(angle));

        hashValue(axis.x()); hashValue(axis.z());
        int side = lattice.side;
        const double radius = .5*lattice.beam_diameter*mm;
        // Keep the default 260 mm for the benchmark. For wider grids, put
        // the source in air at max(|x|,|z|)=225 mm before offsetting the ray.
        const double extent = ((side-1)*lattice.spacing+lattice.beam_diameter)*.5;
        const double distance = attenuation ? -Attenuation::start_mm*mm
          : narrow==2 ? 0. : extent<=33. ? 260.*mm
          : 225.*mm/std::max(std::abs(axis.x()),std::abs(axis.z()));
        for (int v = 0; v < vertices; ++v) {
          const G4ThreeVector center = narrow ? G4ThreeVector{} :
            G4ThreeVector(coordinate(v%side), coordinate(v/side%side), coordinate(v/(side*side)));
          for (int j = 0; j < rays_per_spot; ++j) {
            double r = radius * std::sqrt(unit_(rng_));
            double phi = unit_(rng_) * 360 * deg;
            auto p = center - axis * distance + transverse * (r * std::cos(phi))
                   + G4ThreeVector(0, r * std::sin(phi), 0);
            hashValue(p.x()); hashValue(p.y()); hashValue(p.z());
            int kev=energyKev;
            if (spectrum.size()) {
              kev=spectrum.sample(sourceSeed,event_id*packet*photons+count,event_id);
              hashValue(static_cast<double>(kev));
            }
            emit(count++,p,axis,kev);
          }
        }
      }
      if (indexed) packetHash[i] = sourceHash;
    }
    return count;
}

// Unit-weight photons or a monoenergetic diagnostic electron-only source.
// Keep Geant4 run initialization, geometry and physics tables. During primary
// generation send the complete event to Celeritas; never also track it in G4.
struct FieldTotal { double sum=0.; std::uint64_t input=0; unsigned long long hits=0; };
int write_field(Scores& scores,int& batches,int focus,bool grid_out,FieldTotal& totals,
                std::future<void>* writer=nullptr) {
  int const n=scores.gpu.bins,shards=scores.gpu.shards;
  bool const mixed=spectrum.size()>0,cpu=mt;
  if(scores.hostSites) scores.hostSites->write(scores.finished);
  if(scores.ct_reference.enabled()) scores.ct_reference.write(scores.finished);
  if (precisionBp) {
    if (scores.checkpoints.empty() || scores.finished>batches ||
        (scores.finished<batches && scores.checkpoints.back().streak!=2)) return 25;
    batches=scores.finished;
    scores.batch.resize(batches);
    packetHash.resize(batches*packet);
    std::ofstream file("precision.csv");
    file<<"blocks,target,within,between,streak,source_hash,"
        <<(deviceLoop==2?"completed_primaries":"elapsed_s")<<'\n'<<std::setprecision(17);
    for (auto const& r:scores.checkpoints) {
      file<<r.blocks<<','<<r.rse[0]<<','<<r.rse[1]<<','<<r.rse[2]<<','
          <<r.streak<<','<<r.source<<',';
      if(deviceLoop==2) file<<r.blocks*50*photons;
      else file<<r.elapsed;
      file<<'\n';
    }
    file.close();
    if (!file) return 26;
    std::cout<<"precision_bp="<<precisionBp<<" achieved="<<int(scores.checkpoints.back().streak==2)
             <<" actual_packets="<<batches*packet<<"\n";
  }
  if (indexed) {
    sourceHash = 14695981039346656037ULL;
    for (auto h : packetHash) {
      if (!h) return 12;
      sourceHash = (sourceHash ^ h) * 1099511628211ULL;
    }
  }
  if (scores.finished != batches || (!cpu && !hostOnly && !scores.device) ||
      (hostOnly && (scores.device || scores.gpu.launches<=0))) return 3;
  if(pointSet.planned) {
    std::uint64_t total=0;
    std::ofstream audit("beam-sampling.csv");
    audit<<"angle_bin,photons\n";
    for(int k=0;k<lattice_source::angle_bins(pointSet);++k) {
      auto n=sourceEngine==2 ? deviceAngles[k] : hostAngles[k].load(std::memory_order_relaxed);
      total+=n;
      audit<<k<<','<<n<<'\n';
    }
    audit.close();
    if(!audit || total!=std::uint64_t(batches)*packet*photons)
      throw std::runtime_error("Incomplete planned beam angle audit");
  }
  if(deviceLoop==2) {
    auto const& s=scores.series;
    if(int(s.reports.size()*s.width)!=batches || !batches || scores.polls!=1 || s.launches!=1) return 56;
    std::ofstream ctl("series-control.csv");
    ctl<<"batch_nodes,launches,waits,starts,seeded_slots,planned,reports_bytes,checkpoints_bytes,status_bytes\n"
       <<s.nodes<<','<<s.launches<<','<<s.waits<<','<<s.starts<<','<<s.seeded_slots<<','
       <<scores.gpu.batch_count<<','<<sizeof(lattice_loop::BatchReport)*scores.gpu.batch_count<<','
       <<scores.checkpointBytes<<','<<s.status_bytes<<'\n';
    ctl.close();
    if(!ctl) return 56;
    std::ofstream r("series.csv");
    r<<"event,generated,active,iterations,scored,cuts,failed,cumulative_steps\n";
    for(auto const& item:s.reports) {
      auto const& v=item.stats;
      r<<v.event<<','<<v.generated<<','<<v.active<<','<<v.iterations<<','<<v.scored
       <<','<<v.cuts<<','<<v.failed<<','<<item.cumulative_steps<<'\n';
    }
    r.close();
    if(!r) return 56;
  }
  if(sourceEngine) {
    // Byte counts are payload sizes at the named interfaces only. They do
    // not estimate all PCIe traffic or include transfers internal to CUDA.
    const bool dev=sourceEngine==2;
    const std::uint64_t rays=std::uint64_t(photons)*batches*packet;
    if(!cpu && (scores.deviceBatches+scores.hostBatches!=batches ||
        scores.uploaded!=(dev ? 0 : rays*sizeof(celeritas::Primary)))) return 52;
    std::ofstream f("resident.csv");
    f<<"source_engine,packet_count,event_count,source_hash,device_batches,staged_batches,"
       "primary_count,primary_bytes,primary_payload_h2d,parameter_h2d,source_digest_d2h,"
       "energy_ledger_d2h,stop_checks,checkpoint_bytes,checkpoint_d2h,batch_bytes,"
       "regional_d2h,step_polls,score_launches,graph_batches,graph_nodes,graph_iterations,"
       "verified_primaries,replay_d2h\n";
    f<<sourceEngine<<','<<batches*packet<<','<<batches<<','<<sourceHash<<','
     <<scores.deviceBatches<<','<<scores.hostBatches<<','<<rays<<','<<sizeof(celeritas::Primary)<<','
     <<scores.uploaded<<','<<(dev?sizeof(sourceParameters)+(lattice.side==0?sizeof(pointSet):0):0)<<','
     <<(dev?sizeof(std::uint64_t)*batches*packet:0)<<','
     <<(dev?sizeof(std::uint32_t)*batches*spectrum.size():0)<<','
     <<scores.checkpoints.size()<<','<<sizeof(Checkpoint)<<','<<scores.checkpointBytes<<','
     <<sizeof(Batch)<<','<<(cpu?0:sizeof(Batch)*(dev?batches:scores.gpu.batch_count*shards))
     <<','<<scores.polls<<','<<scores.gpu.launches<<','<<scores.graphBatches
     <<','<<scores.graphNodes<<','<<scores.graphIterations<<','<<scores.verifiedPrimaries
     <<','<<scores.verifiedPrimaries*sizeof(celeritas::Primary)<<'\n';
    f.close();
    if(!f) return 52;
  }
  double total = 0;
  const std::uint64_t inputKev=mixed ? spectrum.save("incident.csv",batches,packet*photons)
      : std::uint64_t(photons)*batches*packet*energyKev;
  unsigned long long hits = 0;
  {
    std::ofstream report("batches.csv");
    report << "batch,hits,other,target,within,between\n" << std::setprecision(17);
    int i = 0;
    for (auto const& b : scores.batch) {
      if (b.outside || !b.hits) return 4;
      hits += b.hits;
      report << i++ << ',' << b.hits;
      for (double e : b.edep) { total += e; report << ',' << e; }
      report << '\n';
    }
    report.close();
    auto const& mesh=scores.gpu.independent;
    if (mesh.blocks) {
      if (!scores.energy.empty() || !scores.regionalMask.empty() || scores.gpu.ct_mode ||
          scores.ct_reference.enabled() || scores.hostSites || !grid_out || focus)
        throw std::runtime_error("Unexpected extra CT tally");
      if (!writer) {
        studio::restore_zeros(scores.independent,scores.packed_values);
        std::cout<<studio::write_block_grid(mesh,scores.independent,total,"scored-blocks.f64")<<std::endl;
      } else {
        // The writer owns the host snapshot until join before readback.
        // The device uses separate storage. Never use a relative path on
        // the writer thread: the main thread may already be in a new field.
        auto dir=std::filesystem::current_path();
        *writer=std::async(std::launch::async,[dir,mesh,total,used=scores.packed_values,&data=scores.independent]{
          auto start=Clock::now();
          studio::restore_zeros(data,used);
          auto line=studio::write_block_grid(mesh,data,total,dir/"scored-blocks.f64");
          std::ofstream done;
          done.exceptions(std::ios::failbit|std::ios::badbit);
          done.open(dir/"score-summary.tmp");
          done<<line<<'\n'<<"session_write_s="
              <<std::chrono::duration<double>(Clock::now()-start).count()<<'\n';
          done.close();
          std::filesystem::rename(dir/"score-summary.tmp",dir/"score-summary.ready");
        });
      }
    }
    const double sum = mesh.blocks ? total : scores.gpu.ct_mode==1 ? scores.gpu.ct_mev :
                       std::accumulate(scores.energy.begin(), scores.energy.end(), 0.);
    if (scores.gpu.ct_mode && !(std::abs(scores.gpu.ct_mev-total)<1e-8*total))
      throw std::runtime_error("GPU material deposits disagree with regional energy");
    if (!report || !(0 < total && total < inputKev*0.001
                     && std::abs(sum-total) < 1e-8*total))
      return 5;
    if(focus) {
      // A 120 mm central cube still uses 1 mm voxels. Full-grid scoring
      // and the global check above always precede this storage-only crop.
      std::vector<double> central(120*120*120);
      for(int x=0;x<120;++x) for(int y=0;y<120;++y) {
        auto start=scores.energy.data()+((x+90)*300+y+90)*300+90;
        std::copy_n(start,120,central.data()+(x*120+y)*120);
      }
      std::ofstream out("focus.f64",std::ios::binary);
      out.write(reinterpret_cast<char const*>(central.data()),central.size()*sizeof(double));
      out.close();
      if(!out) return 55;
    }
    if (!mesh.blocks && !scores.independent.empty())
      studio::write_dose_energy(scores.gpu.independent,scores.independent,total);
    if (grid_out && !mesh.blocks && scores.gpu.ct_mode!=1) {
      std::ofstream grid("energy.f64", std::ios::binary);
      grid.write(reinterpret_cast<char const*>(scores.energy.data()), scores.energy.size()*sizeof(double));
      grid.close();
      if (!grid) return 6;
    }
  }
  totals={total,inputKev,hits};
  return 0;
}

class BulkRun final : public G4UserRunAction {
  using DeviceStepper = celeritas::Stepper<celeritas::MemSpace::device>;
  using HostStepper = celeritas::Stepper<celeritas::MemSpace::host>;
  Scores& scores_;
  celeritas::SetupOptions options_;
  lattice_gamma::State& gamma_;
  lattice_urban::State* urban_;
#ifdef STUDIO_FAST_CT_INPUT
  using RunParams = studio_ct_input::Dispatch;
#else
  using RunParams = celeritas::SharedParams;
#endif
  std::unique_ptr<RunParams> params_;
  std::unique_ptr<celeritas::StepperInterface> step_;
  celeritas::StepperInput deviceInput_;
  std::unique_ptr<lattice_loop::Loop> loop_;
  using Rays = std::vector<celeritas::Primary>;
  Rays rays_, next_;
  // Future is destroyed first, protecting all referenced data on exceptions.
  celeritas::ParticleId primary_;
  unsigned long long steps_ = 0, count_ = 0, cut_ = 0;
  int events_ = 0, completed_events_ = 0;
  double wait_seconds_ = 0.;
  std::future<int> producer_;
 public:
  BulkRun(Scores& scores, celeritas::SetupOptions&& options,lattice_gamma::State& gamma,
          lattice_urban::State* urban)
      : scores_(scores), options_(std::move(options)), gamma_(gamma), urban_(urban) {}
  bool persistent=false;
  unsigned initial_seed{}, field_seed{};
  void shutdown() {
    deviceInput_={};
    step_.reset();
    params_->Finalize();
    params_.reset();
  }
  void BeginOfRunAction(const G4Run*) override {
    if(persistent && params_) {
      steps_=count_=cut_=0;
      next_field(sourceSeed);
      return;
    }
    auto started=Clock::now();
    params_ = std::make_unique<RunParams>(options_);
    auto shared=Clock::now();
    auto core = params_->Params();
    primary_ = core->particle()->find(narrow==2 ? celeritas::pdg::electron() : celeritas::pdg::gamma());
    if (!primary_ || bool(celeritas::device())==hostOnly)
      throw std::runtime_error("Unexpected Celeritas device or missing primary");
    celeritas::StepperInput input;
    input.params = core;
    input.actions = params_->actions();
    if (gamma_.options || urban_) {
      lattice_urban::ActionPtr charged;
      if (urban_) charged=lattice_urban::make_action(*core,*urban_);
      input.actions=lattice_gamma::dispatch(gamma_,*core,input.actions,charged);
    }
    input.stream_id = celeritas::StreamId{0};
    input.primary_capacity = packet*photons*(scores_.gpu.pool_primaries ? scores_.gpu.ct_capacity : 1);
    if (hostOnly) {
      step_ = std::make_unique<HostStepper>(input);
      std::cout<<"host_stepper=enabled gpu=0\n";
    } else {
      step_ = std::make_unique<DeviceStepper>(input);
    }
    auto built=Clock::now();
    if(sourceEngine==2) {
      deviceInput_=input;
      scores_.source=std::make_unique<lattice_source::Store>(sourceParameters,packet,batches,
                                                            scores_.gpu.point_set);
      if(sourceReplay) scores_.source->enable_replay(sourceParameters);
      scores_.precision=std::make_unique<lattice_precision::Device>(scores_.gpu);
      if(deviceLoop) loop_=std::make_unique<lattice_loop::Loop>(scores_.gpu);
    } else {
      rays_.resize(packet*photons);
      if (overlap) next_.resize(rays_.size());
    }
    if (persistent) {
      auto& t=scores_.timing;
      t.shared=std::chrono::duration<double>(shared-started).count();
      t.stepper=std::chrono::duration<double>(built-shared).count();
      t.field=std::chrono::duration<double>(Clock::now()-built).count();
      t.pending=true;
    }
  }
  int fill(Rays& dst, int event) const {
    return sample(event, [&](int j, G4ThreeVector const& p, G4ThreeVector const& axis,int kev) {
      // Match Geant4's LIFO urgent stack.
      const auto k = dst.size()-1-j;
      auto& t = dst.at(k);
      t.particle_id = primary_;
      t.energy = celeritas::units::MevEnergy{kev*0.001};
      t.event_id = celeritas::EventId{0};
      t.primary_id = celeritas::id_cast<celeritas::PrimaryId>(k);
      t.unique_event_id = celeritas::id_cast<celeritas::UniqueEventId>(event);
      auto dir=sourceEngine ? axis : axis.unit();
      for (int d=0; d<3; ++d) {
        t.position[d] = p[d]/mm*celeritas::units::millimeter.value();
        t.direction[d] = dir[d];
      }
    });
  }
  void one_field(unsigned initial,unsigned current) {
    scores_.gpu.event=0;
    scores_.series=loop_->run(*step_,deviceInput_,*scores_.source,*scores_.precision,
                              primary_,packet,precisionBp,initial,current);
    scores_.checkpoints=std::move(scores_.series.checks);
    for(auto const& row:scores_.series.reports) {
      auto const& v=row.stats;
      steps_+=v.active;
      count_+=v.generated;
      cut_+=v.cuts;
      events_+=scores_.series.width;
      scores_.graphBatches+=scores_.series.width;
      scores_.graphIterations+=v.iterations;
    }
    scores_.polls=scores_.series.waits;
    scores_.graphNodes=loop_->nodes();
    scores_.finished=scores_.deviceBatches=events_;
    scores_.device=true;
    scores_.checkpointBytes=precisionBp ? sizeof(Checkpoint)*(batches/2-5) : 0;
    std::cout<<"active_device="<<celeritas::device().name()<<'\n';
    // end_transport is empty by construction for a captured series.
    step_->end_transport();
  }
  void next_field(unsigned seed) {
    if(scores_.source || scores_.precision || loop_ || !step_ || !deviceInput_.params ||
       scores_.gpu.device_event || scores_.gpu.device_launches)
      throw std::runtime_error("Previous CUDA graph still owns score state");
    sourceSeed=seed;
    sourceParameters.seed=seed;
    eventNumber=0;
    packetHash.assign(batches*packet,0);
    scores_.gpu.launches=0;
    scores_.gpu.event=-1;
    scores_.checkpoints.clear();
    scores_.series={};
    scores_.batch.assign(batches,Batch{});
    scores_.finished=0;
    scores_.device=false;
    scores_.polls=scores_.checkpointBytes=0;
    scores_.deviceBatches=scores_.hostBatches=0;
    scores_.graphBatches=scores_.graphNodes=scores_.graphIterations=0;
    events_=0;
    scores_.source=std::make_unique<lattice_source::Store>(sourceParameters,packet,batches,
                                                           scores_.gpu.point_set);
    scores_.precision=std::make_unique<lattice_precision::Device>(scores_.gpu);
    loop_=std::make_unique<lattice_loop::Loop>(scores_.gpu);
  }
  void repeated() {
    auto const& plan=replicates.pairs;
    std::ofstream out("draws.csv");
    out<<"draw,source_seed,transport_seed,packets,photons,input_kev,source_hash,steps,hits,launches,"
          "generated,achieved,MeV,graph_nodes,batch_nodes,seeded_slots,waits,launch_count,grid_bytes,draw_s\n"
       <<std::setprecision(17);
    for(std::size_t i=0;i<plan.size();++i) {
      auto start=Clock::now();
      auto key=plan[i];
      lattice_repeat::Folder here(i);
      std::filesystem::copy_file(here.base/"centers.txt","centers.txt");
      if(i)next_field(key.source);
      if(sourceParameters.seed!=key.source || sourceSeed!=key.source ||
         scores_.finished || events_ || scores_.gpu.launches || !loop_ || scores_.device)
        throw std::runtime_error("Unexpected initial state for replicate");
      auto begin_steps=steps_,begin_count=count_;
      one_field(plan.front().transport,key.transport);
      if(cut_ || events_!=scores_.finished || scores_.deviceBatches!=events_ ||
         scores_.source->events()!=events_ || scores_.source->replayed() ||
         scores_.uploaded || scores_.hostBatches || scores_.series.waits!=1 ||
         scores_.series.launches!=1 || scores_.series.starts!=unsigned(events_) ||
         std::uint64_t(events_)*packet*photons!=count_-begin_count)
        throw std::runtime_error("Incomplete or mixed replicate");
      completed_events_+=events_;
      scores_.source->download(events_,packetHash.data(),spectrum.data(),deviceAngles);
      scores_.precision->download(scores_.batch.data(),events_);
      loop_.reset();
      scores_.source.reset();
      scores_.precision.reset();
      copy_repeated_score(&scores_.gpu,scores_.energy.data(),i+1==plan.size());
      int done=batches;
      FieldTotal result;
      int rc=write_field(scores_,done,0,replicates.grid,result);
      if(rc || done!=events_ || result.hits==0 || result.input==0)
        throw std::runtime_error("Invalid completed field, code "+std::to_string(rc));
      std::ofstream hashes("packet-hashes.csv");
      hashes<<"packet,source_hash\n";
      for(std::size_t k=0;k<packetHash.size();++k)hashes<<k+1<<','<<packetHash[k]<<'\n';
      hashes.close();
      if(!hashes)throw std::runtime_error("Cannot save packet hashes");
      if(spectrum.size())std::filesystem::copy_file(here.base/"spectrum.csv","spectrum.csv");
      int reached=precisionBp?int(scores_.checkpoints.back().streak==2):-1;
      std::cout<<"repeat_index="<<i+1<<" source="<<key.source<<" transport="<<key.transport
               <<" steps="<<steps_-begin_steps<<" hits="<<result.hits
               <<" completed="<<done*packet<<'\n';
      here.leave();
      double elapsed=std::chrono::duration<double>(Clock::now()-start).count();
      out<<i+1<<','<<key.source<<','<<key.transport<<','<<done*packet<<','<<std::uint64_t(done)*packet*photons
         <<','<<result.input<<','<<sourceHash<<','<<steps_-begin_steps<<','<<result.hits<<','
         <<scores_.gpu.launches<<','<<count_-begin_count<<','<<reached<<','<<result.sum<<','
         <<scores_.graphNodes<<','<<scores_.series.nodes<<','<<scores_.series.seeded_slots<<','
         <<scores_.series.waits<<','<<scores_.series.launches<<','<<scores_.energy.size()*sizeof(double)
         <<','<<elapsed<<'\n';
      out.flush();
      if(!out)throw std::runtime_error("Cannot record replicate");
    }
    out.close();
    if(!out)throw std::runtime_error("Cannot close replicate record");
  }
  void transport(int event) {
    if(deviceLoop==2) {
      if(event || events_ || !loop_ || scores_.finished || scores_.device)
        throw std::runtime_error("Duplicate full-run submission");
      if (persistent) {
        std::cout<<"LMC_FIELD_START"<<std::endl;
        auto start=Clock::now();
        one_field(initial_seed,field_seed);
        auto finished=Clock::now();
        auto& t=scores_.timing;
        if(t.pending) {
          std::cout<<"ct_shared_s="<<t.shared<<" user_actions_s="<<t.actions
                   <<" photon_tables_s="<<t.photon_tables<<" stepper_s="<<t.stepper
                   <<" first_field_s="<<t.field<<'\n';
          t.pending=false;
        }
        std::cout<<"session_setup_s="<<std::chrono::duration<double>(start-scores_.begin).count()
                 <<" session_transport_s="<<std::chrono::duration<double>(finished-start).count()<<'\n';
      } else if(replicates)repeated();
      else one_field(0,0);
      return;
    }
    auto t0 = Clock::now();
    int n;
    if(sourceEngine==2) {
      n=scores_.source->count();
    } else if (overlap && event > 0) {
      n = producer_.get();
      rays_.swap(next_);
    } else {
      n = fill(rays_,event);
    }
    if (sourceEngine!=2 && overlap && event+1 < batches) {
      producer_ = std::async(std::launch::async,
                            [this,event]{return fill(next_,event+1);});
    }
    wait_seconds_ += std::chrono::duration<double>(Clock::now()-t0).count();
    if (event != events_ || n!=packet*photons) throw std::runtime_error("Batch size/order");
    scores_.gpu.event = event;
    if constexpr (CELERITAS_RESEED == CELERITAS_RESEED_TRACKSLOT)
      step_->reseed(celeritas::id_cast<celeritas::UniqueEventId>(event));
    step_->reset_track_ids();
    celeritas::StepperResult first{};
    if(sourceEngine==2) {
      if(loop_) {
        loop_->reset(*step_,event);
        lattice_source::enqueue(*step_,deviceInput_,*scores_.source,primary_,event);
      } else {
        first=lattice_source::start(*step_,deviceInput_,*scores_.source,primary_,event);
      }
      ++scores_.deviceBatches;
    } else {
      step_->async(celeritas::make_span(rays_));
      if(!hostOnly) scores_.uploaded+=rays_.size()*sizeof(celeritas::Primary);
      ++scores_.hostBatches;
    }
    int it = 0;
    unsigned long long generated = 0;
    if(loop_) {
      auto result=loop_->drain(*step_,deviceInput_);
      steps_+=result.active;
      cut_+=result.cuts;
      generated=result.generated;
      ++scores_.polls;
      ++scores_.graphBatches;
      scores_.graphIterations+=result.iterations;
      scores_.graphNodes=loop_->nodes();
    } else while (true) {
      auto r = (it==0 && sourceEngine==2) ? first : step_->get();
      ++scores_.polls;
      if (r.errored || ++it > 10000) throw std::runtime_error("Bulk transport error");
      generated += r.generated;
      cut_ += r.cut;
      steps_ += r.active;
      if (!r) break;
      step_->async();
    }
    step_->end_transport();
    if (generated != static_cast<unsigned>(n))
      throw std::runtime_error("Generated count " + std::to_string(generated));
    count_ += generated;
    ++events_;
  }
  void EndOfRunAction(const G4Run*) override {
    // A statistical stop may have prefetched one more group. Join the
    // producer before destroying the parameters or trimming source hashes.
    if (producer_.valid()) {
      auto start=Clock::now();
      if (producer_.get()!=static_cast<int>(next_.size()))
        throw std::runtime_error("Incomplete prefetched source");
      wait_seconds_+=std::chrono::duration<double>(Clock::now()-start).count();
    }
    std::cout<<std::setprecision(12)<<"source_wait_s="<<wait_seconds_<<"\n";
    if (actionProfile) {
      auto times=step_->actions().get_action_times(step_->state().aux());
      if (times.empty()) throw std::runtime_error("Missing action times");
      std::ofstream profile("action_times.csv");
      profile<<"action,seconds\n"<<std::setprecision(15);
      for (auto const& [label,time]:times)
        profile<<label<<','<<time<<'\n';
      profile.close();
      if (!profile) throw std::runtime_error("Cannot write action times");
    }
    if(replicates) {
      if(scores_.source || scores_.precision || loop_ || !events_)
        throw std::runtime_error("Replicate cleanup failed");
      deviceInput_={};
    } else if(sourceEngine==2) {
      if(events_!=scores_.finished || scores_.deviceBatches!=events_ || scores_.hostBatches ||
         scores_.uploaded || scores_.source->events()!=events_)
        throw std::runtime_error("Unverified resident transport");
      scores_.source->download(events_,packetHash.data(),spectrum.data(),deviceAngles);
      scores_.verifiedPrimaries=scores_.source->replayed();
      if(scores_.verifiedPrimaries!=(sourceReplay ? count_ : 0))
        throw std::runtime_error("Wrong number of replayed primary records");
      scores_.precision->download(scores_.batch.data(),events_);
      loop_.reset();
      scores_.source.reset();
      scores_.precision.reset();
    }
    if (!persistent) shutdown();
    std::cout << "bulk_steps=" << steps_ << " generated=" << count_ << " events=" << (replicates?completed_events_:events_)
              << " cut=" << cut_ << " errored=0\n";
  }
};

class Source final : public G4VUserPrimaryGeneratorAction {
 public:
  explicit Source(BulkRun* b) : bulk_(b) {
    if (narrow==2) gun_.SetParticleDefinition(G4Electron::Definition());
    else gun_.SetParticleDefinition(G4Gamma::GammaDefinition());
    if (energyKev) gun_.SetParticleEnergy(energyKev*0.001*MeV);
    gun_.SetParticleMomentumDirection({0, 0, 1});
  }
  void GeneratePrimaries(G4Event* event) override {
    if (bulk_) {
      bulk_->transport(event->GetEventID());
      return;
    }
    // The historical generator groups by angle. A planned angle can be
    // drawn independently for every primary, even inside one spot.
    G4PrimaryVertex* last=nullptr;
    int emitted=sample(firstEvent + event->GetEventID(), [&](int id,G4ThreeVector const& p,G4ThreeVector const& axis,int kev) {
      if (spectrum.size()) gun_.SetParticleEnergy(kev*0.001*MeV);
      if (rtWater.active() || pointSet.n_directions || pointSet.n_arcs || id % (vertices * rays_per_spot) == 0)
        gun_.SetParticleMomentumDirection(axis);
      gun_.SetParticlePosition(p);
      gun_.GeneratePrimaryVertex(event);
      if(pointSet.planned || rtWater.active()) {
        // Audit what Geant4 actually received, after any gun normalization.
        // Walk the vertex chain once. Indexing from its head for every ray
        // would make this check quadratic in the packet size.
        last=last?last->GetNext():event->GetPrimaryVertex();
        auto particle=last?last->GetPrimary():nullptr;
        if(!particle || particle->GetNext() || last->GetPosition()!=p ||
           !(std::abs(particle->GetKineticEnergy()-kev*0.001*MeV)<=1.e-12*MeV) ||
           !((particle->GetMomentumDirection()-axis).mag2()<=1.e-24))
          throw std::runtime_error("Geant4 primary differs from the paired source");
      }
    });
    if(pointSet.planned || rtWater.active()) {
      if(!last || last->GetNext() || event->GetNumberOfPrimaryVertex()!=emitted)
        throw std::runtime_error("Geant4 primary count mismatch");
      auditedPlanPrimaries.fetch_add(emitted,std::memory_order_relaxed);
    }
  }
 private:
  BulkRun* bulk_;
  G4ParticleGun gun_{1};
};

class Events final : public G4UserEventAction {
 public:
  explicit Events(Scores& s) : s_(s) {}
  void BeginOfEventAction(const G4Event* event) override {
    eventNumber = firstEvent + event->GetEventID();
    if (mt || deviceLoop==2) return;
    if (s_.finished != event->GetEventID()) throw std::runtime_error("Event order");
    s_.gpu.event = event->GetEventID();
  }
  void EndOfEventAction(const G4Event*) override {
    if(deviceLoop==2) return;
    std::lock_guard<std::mutex> lock(s_.guard);
    s_.last = Clock::now();
    if (++s_.finished == 1) {
      s_.first = s_.last;
      if (!mt && celeritas::device()) {
        s_.device = true;
        std::cout << "active_device=" << celeritas::device().name() << '\n';
      }
    }
    if (precisionBp && !mt && s_.reached() && s_.finished<batches)
      G4RunManager::GetRunManager()->AbortRun(true);
  }
 private:
  Scores& s_;
};

class Actions final : public G4VUserActionInitialization {
 public:
  Actions(Scores& scores, BulkRun* bulk) : scores_(scores), bulk_(bulk) {}
  void Build() const override {
    if (bulk_) SetUserAction(bulk_);
    SetUserAction(new Source(bulk_));
    SetUserAction(new Events(scores_));
  }
 private:
  Scores& scores_;
  BulkRun* bulk_;
};
} // namespace

#ifdef LATTICE_TRACE_KERNELS
namespace lattice_trace { void start(); void finish(); }
#endif
int main(int argc, char** argv) {
  if (argc != 7) {
    std::cerr << "lattice_gpu mt|direct|bulk|pipeline|celerhost bins batches sourceSeed transportSeed grid|stats\n";
    return 1;
  }
  std::string mode(argv[1]);
#ifdef LATTICE_TRACE_KERNELS
  if(mode!="pipeline") throw std::runtime_error("Use pipeline transport for the CUDA trace build");
  lattice_trace::start();
#endif
  const int n = std::stoi(argv[2]);
  const bool generalized_ct = studio::is_ct() && studio::has_ct_geometry_file();
  const int focus=option("LAB_FOCUS",0);
  if(focus && (focus!=1 || n!=300)) return 55;
  batches = std::stoi(argv[3]);
  sourceSeed = std::stoul(argv[4]);
  auto seed = std::stol(argv[5]);
  std::string output(argv[6]);
  mt = mode == "mt";
  hostOnly = mode == "celerhost";
  energyKev=option("LAB_ENERGY_KEV",6000);
  const int mixed=option("LAB_SPECTRUM",0);
  if (mixed<0 || mixed>1 ||
      (mixed ? energyKev!=0 : energyKev<500 || energyKev>10000) ||
      (mt && option("LAB_STOCK_CONTROL",0)))
    return 29;
  const int hydrogenFirst=option("LAB_H_FIRST",0);
  const int cubic=option("LAB_CUBIC",0);
  const int rejectSB=option("LAB_REJECT_SB",0);
  if (hydrogenFirst<0 || hydrogenFirst>1 || cubic<0 || cubic>1 ||
      rejectSB<0 || rejectSB>1 || (mt && cubic) || (!mt && rejectSB)) return 30;

  overlap = mode == "pipeline";
  const bool bulk = mode == "bulk" || overlap || hostOnly;
  if (!mt && !bulk && mode!="direct") return 1;
  const bool direct = bulk || mode == "direct", cpu = mt;
  threads = mt ? option("LAB_THREADS",8) : 1;
  packet = option("LAB_PACKET",1);
  indexed = true;
  int slots = option("LAB_SLOTS",16384);
  actionProfile=option("LAB_PROFILE",0);
  scheduling=option("LAB_SCHEDULE",0);
  if (actionProfile<0 || actionProfile>1 || scheduling<0 || scheduling>6 ||
      ((actionProfile || scheduling) && !(bulk && !hostOnly))) return 31;
  if (threads < 1 || threads > 16 || packet < 1 || packet > (bulk && !hostOnly ? 200 : 50) || slots < 2048 ||
      slots > 131072 || ((mt || packet>1) && !indexed)) return 9;
  // One batch is allowed only for a fixed-length validation prefix. It
  // cannot be used to estimate a relative error or make a stopping decision.
  const bool initialGrid=batches==1 && output=="grid" && option("LAB_DEVICE_LOOP",0)==2 &&
                         packet==50 && !option("LAB_PRECISION_BP",0) && !option("LAB_VOXEL_RSE",0);
  if ((output != "grid" && output != "stats") || (n != 120 && n != 300)
      || (batches < 2 && !initialGrid) || batches > lattice_limits::max_packets || !sourceSeed || seed <= 0) return 2;
  // Keep all count products in range, including direct calls to the binary.
  if (batches*packet>100000) return 2;
  {
    lattice.side=option("LAB_SIDE",2);
    lattice.spacing=option("LAB_SPACING_MM",40);
    lattice.beam_diameter=option("LAB_BEAM_MM",15);
    lattice.roi_diameter=option("LAB_ROI_MM",15);
    narrow = lattice.pencil = option("LAB_PENCIL",0);
    if (narrow<0 || narrow>2) return 20;
    if (narrow && (lattice.side!=2 || lattice.beam_diameter!=(narrow==2?1:15) || lattice.spacing!=40 || n!=300)) return 20;
    if ((lattice.side!=2 && lattice.side!=3 && lattice.side!=19 && lattice.side!=0)
        || (lattice.side==19 && lattice.spacing>50)
        || lattice.spacing<20 || lattice.spacing>60
        || (narrow!=2 && lattice.beam_diameter<6) || lattice.beam_diameter>20
        || lattice.roi_diameter<6 || lattice.roi_diameter>20
        || 2*lattice.roi_diameter>lattice.spacing) {
      std::cerr<<"Invalid custom lattice settings\n"; return 18;
    }
    vertices=lattice.side==19 ? 19 : lattice.side*lattice.side*lattice.side;
    rays_per_spot=lattice.side==19 ? 21 : (lattice.side==2 ? 50 : 15);
    int pointCount=option("LAB_POINT_COUNT",0);
    if(lattice.side==0) {
      if(!pointCount || n!=300 || lattice.spacing!=26 || lattice.beam_diameter!=10 ||
         lattice.roi_diameter!=10 || (!mixed && energyKev!=6000) || narrow ||
         option("LAB_EM_ONLY",0)!=1 ||
         option("LAB_EM_TEST",0) || option("LAB_CUT_UM",700)!=700)
        return 58;
      pointSet=lattice_points::parse("centers.txt",pointCount);
      if (generalized_ct) {
        auto const& g=studio::geometry();
        for(int a=0;a<3;++a) pointSet.limit[a]=g.grid.half(a)-12.5;
        pointSet.sx=g.source_half[0];
        pointSet.sz=g.source_half[1];
      } else {
        for(int a=0;a<3;++a) pointSet.limit[a]=130.0;
        pointSet.sx=pointSet.sz=225.0;
      }
      if(option("LAB_PLANNED_BEAMS",0)) {
        if (!generalized_ct || option("LAB_SCORING_ONLY",0)!=1 || option("LAB_PLANNED_BEAMS",0)!=1)
          throw std::runtime_error("Planned apertures require a native CT block tally");
        for (int a=0;a<3;++a) pointSet.limit[a]=studio::geometry().grid.half(a);
        pointSet.sy=studio::geometry().grid.half(1)+75.;
        lattice_points::load_apertures(pointSet,"apertures.txt");
        std::cout<<"planned_apertures="<<pointSet.size
                 <<" planned_directions="<<(pointSet.n_arcs?0:(pointSet.n_directions?pointSet.n_directions:24));
        if (pointSet.n_arcs) std::cout<<" planned_arcs="<<pointSet.n_arcs;
        std::cout<<" variable_spots="<<int(pointSet.variable_spots)<<'\n';
      }
      lattice_points::validate(pointSet);
      vertices=pointSet.size;
      rays_per_spot=(400+vertices-1)/vertices;
      std::cout<<"point_count="<<vertices<<" rays_per_spot="<<rays_per_spot<<(pointSet.planned?" shell_mm=plan\n":" shell_mm=5,10,12.5\n");
    } else if(pointCount) return 58;
    photons=directions*vertices*rays_per_spot;
  }
  int symmetry=option("LAB_SYMMETRY",0);
  if (symmetry && (symmetry!=1 || !bulk || hostOnly || narrow || output!="grid")) return 51;
  if (indexed) packetHash.resize(batches*packet);
  sourceEngine=option("LAB_SOURCE_ENGINE",0);
  deviceLoop=option("LAB_DEVICE_LOOP",0);
  sourceReplay=option("LAB_SOURCE_REPLAY",0);
  if((lattice.side==19 || lattice.side==0) && (symmetry || (option("LAB_FUSED",0) && (lattice.side==0 || !deviceLoop)) || !(mt ? sourceEngine==1 :
       (sourceEngine==2 && option("LAB_CACHE_REGIONS",0)==1 && option("LAB_URBAN_PORT",0)==1))))
    return 57;
  if(sourceReplay && (sourceReplay!=1 || sourceEngine!=2)) return 54;
  if(deviceLoop && ((deviceLoop!=1 && deviceLoop!=2) || sourceEngine!=2 ||
         (deviceLoop==2 && sourceReplay) ||
         !option("LAB_URBAN_PORT",0))) return 53;
  if(sourceEngine<0 || sourceEngine>2 || (sourceEngine &&
     (narrow || hostOnly || !(mt || bulk) || (sourceEngine==2 && mt)
      || actionProfile || option("LAB_FACTOR_MODEL",0)))) return 52;
  if (mixed) {
    if (narrow) return 35;
    spectrum.load("spectrum.csv",batches);
  }
  if(sourceEngine) {
    sourceParameters=lattice.side==0 ? lattice_source::irregular(sourceSeed,pointSet,
          spectrum.energies(),spectrum.cumulative(),int(spectrum.size()))
        : lattice_source::setup(sourceSeed,lattice.side,lattice.spacing,
        lattice.beam_diameter,energyKev,spectrum.energies(),spectrum.cumulative(),int(spectrum.size()));
    if(sourceParameters.photons!=photons) return 52;
  }
  if (int water=option("LAB_RT_WATER",0)) {
    if(water!=1 || studio::is_ct() || studio::media_count()!=2 || lattice.side!=2 ||
       sourceEngine!=1 || !mixed || n!=120 || (!mt && !overlap) ||
       (mt ? packet!=1 : packet!=5) || symmetry || focus || output!="grid" ||
       option("LAB_EM_ONLY",0)!=1 || option("LAB_DOSE_GRID",0) ||
       option("LAB_CT_TALLY",0) || option("LAB_CT_SESSION",0) ||
       option("LAB_PRECISION_BP",0) || option("LAB_SCORING_ONLY",0))
      throw std::runtime_error("RT delivery requires the dedicated water driver");
    rtWater.load(std::size_t(photons)*batches*packet);
    std::cout<<"rt_water_primaries="<<std::size_t(photons)*batches*packet<<'\n';
  }
  if (option("LAB_TRACE",0)) {
    if (narrow!=2 || !(mt || hostOnly) || batches*packet>50) return 27;
    trace::rows.resize(batches);
    if (mt) trace::labels={"none","eIoni","msc","eBrem","Transportation","other"};
  }
  studio::GridShape grid_shape = studio::GridShape::cubic(n);
  studio::GridShape material_shape = grid_shape;
  double voxel_volume = 1.0;
  if (generalized_ct) {
    auto const& g = studio::geometry();
    grid_shape = g.grid;
    material_shape = g.material;
    voxel_volume = g.voxel_volume_mm3;
  } else if (studio::is_ct()) {
    grid_shape = studio::GridShape::cubic(300);
    auto bytes = std::filesystem::file_size("ct-material.u8");
    int side = bytes == 1000000 ? 100 : (bytes == 125000 ? 50 : 0);
    if (!side) throw std::runtime_error("Unsupported legacy CT material map");
    material_shape = studio::GridShape::cubic(side);
  }
  Scores scores;
  scores.gpu = {nullptr, nullptr, n, batches, -1, 0};
  scores.gpu.shape = grid_shape;
  scores.gpu.material = material_shape;
  scores.gpu.voxel_volume_mm3 = voxel_volume;
  scores.gpu.ct_native = generalized_ct;
  scores.gpu.lattice = lattice;
  scores.gpu.split = true;
  const int shards=option("LAB_SHARDS",1);
  if (shards<1 || shards>1024 || (shards&(shards-1)) || ((cpu || hostOnly) && shards!=1))
    return 32;
  scores.gpu.shards=shards;
  int cached=option("LAB_CACHE_REGIONS",0);
  if (cached<0 || cached>1 || ((cpu || hostOnly) && cached)) return 33;
  scores.gpu.cache_regions=bool(cached);
  int fused=option("LAB_FUSED",0);
  if (fused<0 || fused>1 || (fused && (!bulk || hostOnly || !cached))) return 34;
  if (studio::media_count()>2 && (fused || (!mt && !bulk) || n!=300 || lattice.side!=0
      || narrow || symmetry || !scores.gpu.split)) throw std::runtime_error("Unsupported multi-medium mode");
  scores.gpu.fused=bool(fused);
  if (scores.gpu.split && !(cpu || direct)) return 13;
  scores.batch.resize(batches);
  int checkAttenuation=option("LAB_ATTENUATION",0);
  if (checkAttenuation<0 || checkAttenuation>1 ||
      (checkAttenuation && (narrow!=1 || fused || (!mt && mode!="bulk")))) return 38;
  attenuation=bool(checkAttenuation);
  if (attenuation) {
    scores.transmission.resize(batches);
    scores.gpu.transmission=scores.transmission.data();
  }
  const int ct_mode=option("LAB_CT_TALLY",0);
  const int primary=option("LAB_SCORING_ONLY",0);
  if(primary && (primary!=1 || ct_mode!=2 || option("LAB_DOSE_GRID",0)!=1 ||
                 option("LAB_SITE_BP",-1)!=-1 || option("LAB_MID_BP",-1)!=-1 ||
                 option("LAB_PRECISION_BP",0) || option("LAB_ORBIT_BP",-1)!=-1 ||
                 option("LAB_SCORE_PATH",0) || attenuation || batches*packet%50 ||
                 batches*packet<100 || batches*packet>lattice_limits::max_blocks*50))
      throw std::runtime_error("Invalid selected-grid mode");
  if(ct_mode) {
    if(!studio::is_ct() || ct_mode<1 || ct_mode>2 || n!=300 || focus || symmetry ||
       output!="grid" || (!mt && (deviceLoop!=2 || packet!=50)) || (mt && packet!=1) ||
       std::getenv("LAB_REPEAT_COUNT") || option("LAB_VOXEL_RSE",0))
      throw std::runtime_error("Unsupported CT dose configuration");
    if(mt && !primary) scores.ct_reference.prepare(batches,grid_shape.count());
    else if(!mt && !primary) {
      scores.gpu.ct_mode=ct_mode;
      scores.gpu.ct_primaries=photons*packet;
    }
  }
  if (option("LAB_DOSE_GRID",0)) {
    if (!ct_mode || !generalized_ct || hostOnly || fused || studio::geometry().kind!="ct-native")
      throw std::runtime_error("Independent dose scoring requires native CT");
    std::ifstream spec("dose-grid.json");
    if (!spec) throw std::runtime_error("Missing dose grid description");
    auto& mesh=scores.gpu.independent;
    mesh=studio::read_dose_grid(spec,grid_shape);
    if (primary) mesh.blocks=static_cast<unsigned>(batches*packet/50);
    scores.independent.resize(mesh.entries());
    mesh.energy=scores.independent.data();
  }
  if(!primary && scores.gpu.ct_mode!=1) scores.energy.resize(grid_shape.count());
  if(lattice.side==0) {
    scores.gpu.point_set=&pointSet;
    if(mt && !primary) {
      scores.regionalMask.assign(grid_shape.count(),0);
      lattice_points::assign_regions(scores.regionalMask.data(),grid_shape,pointSet);
    }
  } else if(lattice.side==19 && mt) {
    auto h=hcp::make(lattice.spacing,lattice.roi_diameter);
    scores.regionalMask.resize(grid_shape.count());
    for(int i=0;i<int(grid_shape.count());++i) scores.regionalMask[i]=hcp::classify(h,i,grid_shape);
  }
  if (hostOnly) {
    scores.gpu.host_only=true;
    scores.gpu.energy=scores.energy.data();
    scores.gpu.batches=scores.batch.data();
  }
  G4Random::setTheSeed(seed);
  std::unique_ptr<G4RunManager> run(
      G4RunManagerFactory::CreateRunManager(mt ? G4RunManagerType::MTOnly : G4RunManagerType::SerialOnly));
  if (mt) {
    auto* mgr = dynamic_cast<G4MTRunManager*>(run.get());
    if (!mgr) return 10;
    mgr->SetNumberOfThreads(threads);
    if (mgr->GetNumberOfThreads()!=threads) return 11;
  }
  // Negative control: change registration index only, no composition change.
  if (hydrogenFirst && !G4NistManager::Instance()->FindOrBuildElement(1))
    throw std::runtime_error("Failed to register hydrogen");
  if (direct) run->SetUserInitialization(new WaterPhantom);
  else run->SetUserInitialization(new ScoredWater(scores));
  const int emTest=option("LAB_EM_TEST",0);
  if (emTest<0 || emTest>4) return 21;
  precisionBp=option("LAB_PRECISION_BP",0);
  scores.gpu.site_bp=option("LAB_SITE_BP",-1);
  scores.gpu.orbit_bp=option("LAB_ORBIT_BP",-1);
  scores.gpu.mid_bp=option("LAB_MID_BP",-1);
  const int midBp=scores.gpu.mid_bp;
  if(midBp < -1 || midBp>1000 || (midBp>=0 &&
     (lattice.side!=0 || n!=300 || !scores.gpu.point_set || pointSet.size<2 ||
      scores.gpu.orbit_bp>=0 || scores.gpu.site_bp<0 || (midBp>0 && !precisionBp)))) return 63;
  if(midBp>=0) std::cout<<"mid_bp="<<midBp<<'\n';
  const int orbitBp=scores.gpu.orbit_bp;
  if(orbitBp < -1 || orbitBp>1000 || (orbitBp>=0 &&
     ((lattice.side!=2 && lattice.side!=3) || scores.gpu.site_bp!=0 ||
      (orbitBp>0 && !precisionBp)))) return 62;
  if(orbitBp>=0) std::cout<<"orbit_bp="<<orbitBp<<'\n';
  const int voxelRse=option("LAB_VOXEL_RSE",0);
  if(voxelRse!=0 && (voxelRse!=1 || deviceLoop!=2 || packet!=50 || batches<2 ||
                   batches>lattice_limits::max_blocks || symmetry || !cached || lattice.side==0)) return 61;
  scores.gpu.voxel_rse=voxelRse!=0;
  if(voxelRse) std::cout<<"voxel_rse=1\n";
  if(scores.gpu.site_bp < -1 || scores.gpu.site_bp>1000) return 60;
  if(lattice.side==0 && precisionBp && scores.gpu.site_bp<0) return 58;
  if(scores.gpu.site_bp>=0) {
    if(symmetry || narrow || !scores.gpu.split ||
       (scores.gpu.site_bp>0 && !precisionBp)) return 60;
    if(mt) {
      if(sourceEngine!=1 || packet!=1 || deviceLoop || batches%50 || batches>lattice_limits::max_packets) return 60;
      scores.hostSites=std::make_unique<lattice_sites::HostSites>(grid_shape,lattice,batches,scores.gpu.site_bp,orbitBp,scores.gpu.point_set,midBp);
    } else if(deviceLoop!=2 || !cached || packet!=50 || batches>lattice_limits::max_blocks) return 60;
    std::cout<<"site_bp="<<scores.gpu.site_bp<<'\n';
  }
  if (precisionBp && (precisionBp<1 || precisionBp>1000 || emTest!=0 || narrow ||
      !((mt && packet==1)||((mode=="bulk" || overlap) && packet==50)) ||
      batches*packet<700 || batches*packet>lattice_limits::max_packets || batches*packet%100)) return 23;
  const int emOnly=option("LAB_EM_ONLY",0);
  const int exportGamma=option("LAB_GAMMA_EXPORT",0);
  const int verifyGamma=option("LAB_GAMMA_REPLAY",0);
  const int portGamma=option("LAB_GAMMA_PORT",0);
  if (portGamma && (portGamma!=1 || exportGamma!=1 || emOnly!=1 || !bulk || hostOnly ||
      (scheduling!=0 && scheduling!=1 && scheduling!=6) ||
      (fused && (deviceLoop!=2 || symmetry)) || narrow==2 ||
      hydrogenFirst || actionProfile)) return 43;
  lattice_gamma::State gammaState;
  int knPort=option("LAB_KN_PORT",0);
  if (knPort && (knPort!=1 || portGamma!=1)) return 46;
  gammaState.use_kn=bool(knPort);
  int pairPort=option("LAB_PAIR_PORT",0);
  if (pairPort && (pairPort!=1 || knPort!=1)) return 48;
  gammaState.use_pair=bool(pairPort);
  lattice_urban::State urbanState;
  const int useUrban=option("LAB_URBAN_PORT",0);
  const int finishMode=option("LAB_FINISH_MODE",0);
  if(finishMode<0 || finishMode>2 || (finishMode && (deviceLoop!=2 || !useUrban ||
      lattice.side==0 || symmetry || option("LAB_FACTOR_MODEL",0)))) return 59;
  urbanState.finish_mode=finishMode;
  std::cout<<"finish_mode="<<finishMode<<"\n";
  const int verifyUrban=option("LAB_URBAN_REPLAY",0);
  if ((useUrban && (useUrban!=1 || !pairPort || narrow || emTest)) ||
      (verifyUrban && (verifyUrban!=1 || !useUrban))) return 50;
  int photonOptions=option("LAB_PHOTON_SPEED",0);
  if (photonOptions<0 || photonOptions>15 || (photonOptions && (!knPort || verifyGamma || narrow)))
    return 49;
  gammaState.options=static_cast<unsigned>(photonOptions);
  // Only standard CT transport may reuse the exact cross-section table.
  if (auto requested=std::getenv("LAB_CT_FLIGHT_CACHE")) {
    if (std::strcmp(requested,"0")!=0) {
      if ((std::strcmp(requested,"1") && std::strcmp(requested,"2")) ||
          !generalized_ct || !primary || mt || hostOnly || !portGamma || !useUrban ||
          deviceLoop!=2 || sourceEngine!=2 || photonOptions!=7 || packet!=50 ||
          option("LAB_WOODCOCK",0) || option("LAB_FACTOR_MODEL",0))
        throw std::runtime_error("Flight cache requires standard native CT GPU scoring");
      gammaState.flight_cache=requested[0]=='1' ? lattice_gamma::FlightCache::reuse
                                              : lattice_gamma::FlightCache::verify;
    }
  }
  int reactionMask=option("LAB_REACTION_MASK",0);
  int slotAudit=option("LAB_SLOT_AUDIT",0);
  int scorePath=option("LAB_SCORE_PATH",0);
  // The 300^3 / 1 mm unit-grid fast path is only valid for the legacy cube
  // (water or legacy CT). Native anisotropic grids use the generic tally.
  if (generalized_ct && !studio::unit_score_grid(grid_shape)) scorePath=0;
  int chargePath=option("LAB_CHARGE_PATH",0);
  int combined=option("LAB_COMBINE_PATHS",0);
  if(combined!=int((reactionMask!=0)+(scorePath!=0)+(chargePath!=0)>1)) return 68;
  if(chargePath<0 || chargePath>6 || (chargePath && slots%32)) return 67;
  if(combined) std::cout<<"combined_paths=1 reaction="<<reactionMask<<" score="<<scorePath<<" charge="<<chargePath<<'\n';
  urbanState.lane_mode=chargePath;
  urbanState.lane_slots=static_cast<unsigned>(slots);
  if(scorePath<0 || scorePath>5 || (scorePath && (n!=300 ||
      !scores.gpu.split || !cached || !scores.gpu.shards || !emOnly))) return 66;
  scores.gpu.score_path=scorePath;
  if(slotAudit<0 || slotAudit>1 || reactionMask<0 || reactionMask>255 || ((reactionMask || slotAudit || scorePath || chargePath) &&
      (deviceLoop!=2 || sourceEngine!=2 || !useUrban || !pairPort || photonOptions!=7 ||
       scheduling!=6 || option("LAB_FACTOR_MODEL",0) || !cached || finishMode || fused ||
       verifyUrban || symmetry || emTest || narrow || hostOnly))) return 65;
  scores.gpu.reaction_mask=static_cast<unsigned>(reactionMask);
  scores.gpu.slot_audit=slotAudit!=0;
  const int factorModel=option("LAB_FACTOR_MODEL",0);
  // 0 is off. 1..4 select the reference, distance, choice, and joint
  // diagnostic actions. The upper layout bit is controlled separately.
  if (factorModel<0 || factorModel>4 || (factorModel &&
       (!portGamma || knPort || photonOptions || verifyGamma || narrow || emTest ||
        (scheduling!=1 && scheduling!=6)))) return 51;
  gammaState.factor_model=static_cast<unsigned>(factorModel);
  if (verifyGamma && (verifyGamma!=1 || !exportGamma || !bulk || hostOnly)) return 42;
  int checkPair=option("LAB_PAIR_REPLAY",0);
  int checkKN=option("LAB_KN_REPLAY",0);
  if ((checkPair && (!verifyGamma || checkPair!=1)) ||
      (checkKN && (!verifyGamma || checkKN!=1))) return 45;
  const int testLeptons=option("LAB_LEPTON_TABLES",0);
  if (testLeptons && (testLeptons!=1 || !bulk || hostOnly || emTest!=2 || portGamma
      || exportGamma || !emOnly || actionProfile || fused)) return 47;
  if (emOnly<0 || emOnly>1 || exportGamma<0 || exportGamma>1 ||
      (emOnly && ((emTest && !testLeptons) || (!mt && !bulk))) || (exportGamma && !emOnly)) return 41;
  int cut_um=option("LAB_CUT_UM",700);
  if(auto count=std::getenv("LAB_REPEAT_COUNT")) {
    if(mode!="pipeline" || !bulk || cpu || hostOnly || !direct || n!=300 || slots!=65536 ||
       deviceLoop!=2 || sourceEngine!=2 || packet!=50 || !useUrban || !pairPort || photonOptions!=7 ||
       scheduling!=6 || !cached || finishMode || factorModel || fused || orbitBp>=0 || midBp<0 ||
       lattice.side!=0 || !scores.gpu.point_set || !emOnly || emTest || narrow || sourceReplay ||
       attenuation || actionProfile || focus || symmetry || voxelRse || verifyGamma || verifyUrban ||
       cut_um!=700 || batches>lattice_limits::max_blocks || !trace::rows.empty()) return 69;
    replicates=lattice_repeat::read(count,sourceSeed,seed,output=="grid");
  }
  G4VModularPhysicsList* physics=nullptr;
  if (emOnly) physics=new ElectromagneticOnly;
  else if (emTest==4) physics=new NoMscControl;
  else physics=new FTFP_BERT(0);
  std::cout<<"em_only="<<emOnly<<" export_gamma="<<exportGamma<<'\n';
  auto* em=G4EmParameters::Instance();
  // Numerical sensitivity study only. The standard energy table resolution
  // is retained unless a paired convergence experiment requests otherwise.
  int emBins=option("LAB_EM_BINS",7);
  if (emBins!=7 && emBins!=14 && emBins!=28 && emBins!=56) return 36;
  if (emBins!=7) em->SetNumberOfBinsPerDecade(emBins);
  if (rejectSB) em->SetEnableSamplingTable(false);
  std::cout<<"h_first="<<hydrogenFirst<<" cubic="<<cubic
           <<" reject_sb="<<rejectSB<<" g4_sb_tables="<<int(em->EnableSamplingTable())<<'\n';
  if (emTest & 1) em->SetLateralDisplacement(false);
  if (emTest & 2) em->SetLossFluctuations(false);
  if (cut_um!=700 && cut_um!=100 && cut_um!=300) return 15;
  if (cut_um!=700) physics->SetDefaultCutValue(cut_um*0.001*mm);
  BulkRun* batchRun = nullptr;
  const bool session=option("LAB_CT_SESSION",0)==1;
  auto const queues=lattice_queue::policy();
  // Research bundles retain their fixed geometry. The desktop driver has
  // its own whitelist and records a separate marker in every segment.
  int pool=option("LAB_CT_POOL",0), history=option("LAB_CT_HISTORY",0);
  const auto* study=std::getenv("LAB_CT_LARGE");
  const auto* release=std::getenv("LAB_CT_ACCEL");
  const auto* bundle=release ? release : study;
  if(bundle) {
    const std::string trial(bundle);
    const bool fixed=study && trial=="fixed";
    const bool packed=release ? trial=="fast" : (fixed || trial=="combined");
    const bool grouped=release && trial=="fast-grouped";
    const bool hybrid=grouped || (release && trial=="fast-hybrid");
    urbanState.grouped=grouped;
    if (grouped && primary && generalized_ct && grid_shape.same(material_shape)) {
      auto const& mesh=scores.gpu.independent;
      // read_dose_grid has already checked the declared full/native flags.
      bool full=mesh.shape.same(grid_shape);
      for (int a=0;a<3;++a)
        full=full && mesh.lo[a]==-grid_shape.half(a) && mesh.hi[a]==grid_shape.half(a);
      if (full && lattice_gamma::OpticalPolicy::supports_pitch(grid_shape)) {
        gammaState.native_grid=grid_shape;
        urbanState.direct=true;
      }
    }
    const bool wood=hybrid || trial==(release ? "fast-major" : "major");
    const bool walk=trial==(release ? "fast-walk" : "walk");
    const auto* path=std::getenv("LAB_CT_FLIGHT_TEST");
    const int capacity=option("LAB_CT_CAPACITY",0);
    const bool size_ok=release
        ? (!study && batches>=2 && batches<=capacity && capacity<=3 && photons>0 &&
           (slots==98304 || slots==131072))
        : (batches==2 && capacity==2 && photons==10296 && slots==(fixed ? 65536 : 131072));
    if((!packed && !wood && !walk) || !size_ok ||
       !session || !primary || !generalized_ct ||
       queues!=lattice_queue::Policy::separate || !path ||
       std::strcmp(path,hybrid ? "hybrid" : packed ? "packed" : wood ? "major" : "walk") ||
       option("LAB_WOODCOCK",0)!=int(wood) || option("LAB_CT_FLIGHT_CACHE",0)!=int(packed) ||
       pool!=int(!fixed) || history!=pool ||
       chargePath!=(fixed ? 4 : 6) || std::getenv("LAB_CT_TAIL") || slotAudit ||
       packet!=50 || cut_um!=700 || emBins!=7 || precisionBp)
      throw std::runtime_error("Invalid native CT transport configuration");
    std::cout<<(release ? "ct_accel=" : "ct_large=")<<trial<<std::endl;
  }
  if(queues!=lattice_queue::Policy::baseline) {
    if(!session || !generalized_ct || !primary || reactionMask!=255 ||
       (!bundle && option("LAB_WOODCOCK",0)) || scheduling!=6 || photonOptions!=7)
      throw std::runtime_error("Queue trial requires standard resident CT GPU transport");
    std::cout<<"ct_queue_policy="<<std::getenv("LAB_CT_QUEUE")<<" blocks=";
    for(unsigned g=0;g<8;++g)
      std::cout<<(g?",":"")<<lattice_queue::launch_blocks(queues,g,slots)
               <<"x"<<lattice_queue::launch_threads(queues,g);
    if (lattice_queue::wide_queues(queues)) std::cout<<" layout=2";
    std::cout<<std::endl;
  }
  if(session) {
    scores.gpu.ct_capacity=option("LAB_CT_CAPACITY",batches);
    if(scores.gpu.ct_capacity<batches || scores.gpu.ct_capacity>lattice_limits::max_blocks)
      return 74;
  }
  if(chargePath==6 && !(pool && history)) return 67;
  if(pool || history || std::getenv("LAB_CT_TAIL")) {
    if(!session || !primary || !generalized_ct || packet!=50 || precisionBp ||
       reactionMask!=255 || scheduling!=6 || photonOptions!=7 ||
       (!bundle && (option("LAB_WOODCOCK",0) || queues!=lattice_queue::Policy::baseline ||
                    std::getenv("LAB_CT_FLIGHT_CACHE") || std::getenv("LAB_CT_FLIGHT_TEST"))) ||
       pool<0 || pool>1 || history<0 || history>1 ||
       batches<2 || scores.gpu.ct_capacity>3 || photons<=0 ||
       1LL*photons*packet*3>1000000000)
      throw std::runtime_error("Pool study requires standard resident native CT with 2-3 blocks");
    scores.gpu.pool_primaries=pool ? packet*photons : 0;
    scores.gpu.history_rng=history;
    std::cout<<"ct_pool="<<pool<<" history_rng="<<history<<" slots="<<slots<<std::endl;
  }
  if(session && (!primary || !bulk || !direct || mt || hostOnly || deviceLoop!=2 ||
     sourceEngine!=2 || !portGamma || !useUrban || sourceReplay || replicates || fused ||
     packet!=50 || actionProfile || !trace::rows.empty())) return 74;
  if (!cpu) {
    auto* integration = bulk ? nullptr : &celeritas::TrackingManagerIntegration::Instance();
    if (!bulk) physics->RegisterPhysics(new celeritas::TrackingManagerConstructor(integration));
    celeritas::SetupOptions o;
    if(studio::is_ct()) {
      if (!direct || !bulk || hostOnly || fused || lattice.side!=0)
        throw std::runtime_error("CT requires the direct device point source");
#ifdef STUDIO_CT_NAV
      studio_ct_nav::require_libraries();
#else
      throw std::runtime_error("CT GPU requires the verified navigation overlay");
#endif
      o.geometry_file="phantom.json";
    }
    if (cubic) o.interpolation.type=celeritas::InterpolationType::cubic_spline;
    o.action_times=bool(actionProfile);
    // 0 preserves the historical policies: native uses the Celeritas
    // default, while the original photon port forces plain initialization.
    using Order=celeritas::TrackOrder;
    if (portGamma) o.track_order=Order::none;
    if (scheduling==1) o.track_order=Order::none;
    if (scheduling==2) o.track_order=Order::reindex_both_action;
    if (scheduling==3) o.track_order=Order::reindex_along_step_action;
    if (scheduling==4) o.track_order=Order::reindex_step_limit_action;
    if (scheduling==5) o.track_order=Order::reindex_particle_type;
    if (scheduling==6) o.track_order=Order::init_charge;
    o.max_num_tracks = slots;
    // One submission per event: never refill a partially transported shower
    // based on host/device timing. Original benchmark uses one small packet.
    if (packet > 1) o.auto_flush = photons*packet;
    o.initializer_capacity = std::max(262144, (pool ? scores.gpu.ct_capacity+1 : 2)*photons*packet + slots);
    o.ignore_processes = {"CoulombScat"};
    o.make_along_step = celeritas::UniformAlongStepFactory();
    o.sd.enabled = false;
    o.add_user_actions = [&scores,emTest,exportGamma,portGamma,&gammaState](celeritas::CoreParams const& core) {
      auto actionBegin=Clock::now();
      auto const& reg=*core.action_reg();
      auto actual=core.init()->track_order();
      if (scheduling==0 || scheduling==1 || scheduling==6) {
        const bool grouped=(scheduling==6 || (!scheduling && !hostOnly && !portGamma));
        if (actual!=(grouped ? celeritas::TrackOrder::init_charge : celeritas::TrackOrder::none))
          throw std::runtime_error("Unexpected track initialization order");
        std::cout<<"charge_layout="<<int(grouped)<<" factor_model="<<gammaState.factor_model<<'\n';
      }
      if (hostOnly && !trace::rows.empty()) {
        auto brem=reg.find_action("brems-sb");
        if (!brem) throw std::runtime_error("Missing SB model");
        trace::brems=int(brem.get());
      }
      auto act=reg.find_action("along-step-general-linear");
      if (!act) throw std::runtime_error("No linear along-step transport");
      auto* lin=dynamic_cast<celeritas::AlongStepGeneralLinearAction const*>(reg.action(act).get());
      if (!lin) throw std::runtime_error("Unexpected charged-particle transport action");
      const bool hasMsc=lin->has_msc();
      const bool fluctuates=lin->has_fluct();
      bool lateral=core.physics()->host_ref().scalars.light.displaced;
      std::cout<<(hostOnly ? "host_msc=" : "gpu_msc=")<<int(hasMsc)<<" lateral="<<int(lateral)
               <<" fluctuations="<<int(fluctuates)<<"\n";
      if (hasMsc!=(emTest!=4) || lateral!=!(emTest&1)
          || fluctuates!=!(emTest&2))
        throw std::runtime_error("Unexpected GPU settings");
      if(studio::is_ct()) check_ct_geometry(core);
      report_gpu_cuts(core);
      int expect=option("LAB_CHECK_LOSS",-1);
      if (expect!=-1 && expect!=int(lattice_el::has_loss_splines(core)))
        throw std::runtime_error("Energy-loss interpolation differs from requested method");
      if (exportGamma) {
        auto tableBegin=Clock::now();
        lattice_gamma::export_reference();
        lattice_gamma::load(gammaState,&core);
        if (portGamma) lattice_gamma::install(gammaState,core);
        scores.timing.photon_tables=std::chrono::duration<double>(Clock::now()-tableBegin).count();
      }
      if (option("LAB_GEOMETRY_AUDIT",0)) check_geometry(core);
      if (option("LAB_LEPTON_TABLES",0)) lattice_el::verify(core);
      if (option("LAB_PHOTON_TABLES",0))
        probe_celer_photons(core,option("LAB_DEVICE_TABLES",0)!=0);
      install_score(core, &scores.gpu);
      scores.timing.actions=std::chrono::duration<double>(Clock::now()-actionBegin).count();
    };
    o.output_file = session ? "" : "diagnostics.json";
    if (bulk) {
      run->SetUserInitialization(physics);
      batchRun = new BulkRun(scores, std::move(o),gammaState,useUrban?&urbanState:nullptr);
    }
    else integration->SetOptions(std::move(o));
  }
  if (!bulk) run->SetUserInitialization(physics);
  run->SetUserInitialization(new Actions(scores,batchRun));
  run->Initialize();
  if (em->NumberOfBinsPerDecade()!=emBins || em->MscEnergyLimit()/MeV<=10.) {
    std::cerr<<"Unexpected EM table resolution or single scattering threshold\n";
    return 37;
  }
  const double mscLimit=em->MscEnergyLimit()/MeV;
  std::cout<<"em_test="<<emTest<<" lateral="<<int(em->LateralDisplacement())
           <<" fluctuations="<<int(em->LossFluctuation())<<"\n";
  if (em->LateralDisplacement() != !(emTest & 1) ||
      em->LossFluctuation() != !(emTest & 2)) return 22;
  auto const job_root=std::filesystem::current_path().parent_path().parent_path().parent_path();
  if(session) {
    batchRun->persistent=true;
    batchRun->initial_seed=seed;
    batchRun->field_seed=seed;
  }
  // Only fields of this job can share an initialization. The supervising
  // driver validates identical geometry, plan, spectrum and physics first.
  std::future<void> writer;
  auto lastBeam=Clock::time_point{};
  do {
  scores.begin = Clock::now();
  if(session && lastBeam!=Clock::time_point{})
    std::cout<<"session_gap_s="<<std::chrono::duration<double>(scores.begin-lastBeam).count()<<'\n';
  if (precisionBp && mt) {
    // Between barriers all workers have joined and the 3D grid contains exactly
    // this prefix. Never stop in the middle of concurrent event updates.
    while (scores.finished<batches) {
      firstEvent=scores.finished;
      int count=firstEvent ? 100 : 600;
      run->BeamOn(count);
      if (scores.finished!=firstEvent+count) return 24;
      if (scores.reached()) break;
    }
  } else {
    run->BeamOn(deviceLoop==2 ? 1 : batches);
  }
  auto beamEnd = Clock::now();
  lastBeam=beamEnd;
  int overlap_write=0;
  if (symmetry) lattice_symmetry::project(scores.gpu.energy,n);
  if (session) {
    // Wait only if saving the previous grid took longer than transport.
    // Check the writer before reading the next command so I/O errors cannot
    // deadlock the driver waiting for the previous receipt.
    if(writer.valid())writer.get();
    auto previous=Clock::now();
    scores.independent.resize(scores.gpu.independent.entries());
    scores.gpu.independent_host=scores.independent.data();
    std::string line,tag;
    std::size_t free{};
    if (!std::getline(std::cin,line)) throw std::runtime_error("Missing GPU memory report");
    std::istringstream report(line);
    if (!(report>>tag>>free>>overlap_write) || tag!="VRAM" || !report.eof()
        || (overlap_write!=0 && overlap_write!=1))
      throw std::runtime_error("Invalid GPU memory report");
    auto copyStart=Clock::now();
    scores.packed_values=snapshot_ct_grid(scores.gpu,free);
    std::cout<<"ct_wait_writer_s="<<std::chrono::duration<double>(previous-beamEnd).count()
             <<" host_ready_s="<<std::chrono::duration<double>(copyStart-previous).count()
             <<" snapshot_s="<<std::chrono::duration<double>(Clock::now()-copyStart).count()<<'\n';
  }
  else if (direct && !hostOnly && !replicates) download_score(&scores.gpu,
                                         (primary || scores.gpu.ct_mode==1) ? nullptr : scores.energy.data(),
                                         sourceEngine==2 ? nullptr : scores.batch.data());
  auto end = Clock::now();
  if (attenuation) {
    std::ofstream file("transmission.csv");
    std::ofstream branches("first-process.csv");
    branches<<"batch,phot,compt,conv,rayl,other\n";
    file<<"batch,entry,at10,at20,exit\n";
    for (int i=0;i<batches;++i) {
      auto const& v=scores.transmission[i];
      if (v.entry!=static_cast<unsigned>(photons*packet) ||
          v.exit>v.at20 || v.at20>v.at10 || v.at10>v.entry) return 39;
      file<<i<<','<<v.entry<<','<<v.at10<<','<<v.at20<<','<<v.exit<<'\n';
      branches<<i;
      unsigned long long counted=v.exit;
      for (auto n:v.processes) { branches<<','<<n; counted+=n; }
      branches<<'\n';
      if (counted!=v.entry || (emOnly && v.processes[4])) return 44;
    }
    file.close();
    branches.close();
    if (!file || !branches) return 40;
  }
  if (!trace::rows.empty()) trace::save(batches*packet*photons);
  report_g4_cuts();
  if (portGamma) lattice_gamma::finish(gammaState,session);
  if (useUrban) lattice_urban::finish(urbanState,session);
  if (verifyUrban) lattice_urban::verify();
  if (mt && exportGamma) {
    lattice_gamma::export_reference();
    lattice_gamma::load(gammaState,nullptr);
  }
  if (verifyGamma) lattice_gamma::verify(gammaState);
  if (checkKN) lattice_kn::verify();
  if (checkPair) lattice_conv::verify();
  if (option("LAB_PHOTON_TABLES",0)) probe_geant_photons();
  if(!session) run.reset();
  if(replicates) {
    std::cout<<"repeat_complete="<<replicates.pairs.size()<<" initializations=1"
             <<" em_bins="<<emBins<<" cut_um="<<cut_um<<" slots="<<slots
             <<" photon_count="<<photons<<" score_grid="<<n<<" planned="<<batches*packet
             <<" energy_kev="<<energyKev<<" spectrum_bins="<<spectrum.size()
             <<" source_engine="<<sourceEngine<<" graph_mode="<<deviceLoop<<'\n';
    return 0;
  }
  if((pointSet.planned || (mt && rtWater.active())) && sourceEngine==1) {
    auto count=auditedPlanPrimaries.load(std::memory_order_relaxed);
    if(count!=std::uint64_t(photons)*batches*packet)
      throw std::runtime_error("Incomplete Geant4 primary audit");
    std::cout<<"geant4_checked_primaries="<<count<<'\n';
  }
  FieldTotal totals;
  if(int code=write_field(scores,batches,focus,output=="grid",totals,
                          overlap_write ? &writer : nullptr)) return code;
  if(sourceEngine && indexed) {
    if (packetHash.size()!=std::size_t(batches)*packet) return 12;
    std::ofstream hashes("packet-hashes.csv");
    hashes<<"packet,source_hash\n";
    for(std::size_t i=0;i<packetHash.size();++i)
      hashes<<i+1<<','<<packetHash[i]<<'\n';
    hashes.close();
    if(!hashes) return 12;
  }
  auto total=totals.sum;
  auto hits=totals.hits;
  auto inputKev=totals.input;
  auto seconds = [](auto a, auto b) {return std::chrono::duration<double>(b-a).count();};
#ifdef LATTICE_TRACE_KERNELS
  lattice_trace::finish();
#endif
  std::cout << std::setprecision(16) << "mode=" << mode
            << " energy_kev=" << energyKev
            << " spectrum_bins=" << spectrum.size() << " input_kev=" << inputKev
            << " em_bins=" << emBins << " msc_limit_mev=" << mscLimit
            << " attenuation=" << int(attenuation)
            << " h_first=" << hydrogenFirst << " cubic=" << cubic << " reject_sb=" << rejectSB
            << " profile=" << actionProfile << " schedule=" << scheduling
            << " shards=" << scores.gpu.shards
            << " cache_regions=" << int(scores.gpu.cache_regions)
            << " fused=" << int(scores.gpu.fused)
            << (narrow==2 ? " electrons=" : " photons=") << photons*batches*packet
            << " side=" << lattice.side << " lattice_spacing_mm=" << lattice.spacing
            << " beam_mm=" << lattice.beam_diameter << " roi_mm=" << lattice.roi_diameter
            << " narrow=" << int(narrow) << " cut_um=" << cut_um << " chord=" << scores.gpu.split << " packet=" << packet << " slots=" << slots << " threads=" << threads
            << " source_hash=" << sourceHash << " bins=" << n << " batches=" << batches
            << " dims=" << grid_shape.nx << ',' << grid_shape.ny << ',' << grid_shape.nz
            << " spacing_mm=" << grid_shape.dx << ',' << grid_shape.dy << ',' << grid_shape.dz
            << " source_seed=" << sourceSeed << " transport_seed=" << seed
            << " hits=" << hits << " launches=" << scores.gpu.launches << " MeV=" << total
            << " beam_and_copy_s=" << seconds(scores.begin,end)
            << " copy_s=" << seconds(beamEnd,end)
            // Only one host event for the whole series. No per-batch host times.
            << " after_first_s=" << (deviceLoop==2 ? 0. : seconds(scores.first,scores.last)) << '\n';
  if(!session)break;
  std::filesystem::current_path(job_root);
  std::cerr.flush();
  std::cout<<"LMC_FIELD_DONE"<<std::endl;
  std::string line,part;
  if(!std::getline(std::cin,line)) {
    if(writer.valid())writer.get();
    release_ct_grid(scores.gpu);
    batchRun->shutdown();
    run.reset();
    break;
  }
  std::istringstream next(line);
  if(!(next>>part>>batches>>sourceSeed>>seed) || !next.eof() ||
     part.size()!=24 || part.find_first_not_of("0123456789abcdef-")!=std::string::npos ||
     batches<2 || batches>lattice_limits::max_blocks || !sourceSeed ||
     sourceSeed>1000000000u || seed<=0 || seed>INT_MAX)
    throw std::runtime_error("Invalid CT session field");
  auto dir=job_root/"staging"/part/"gpu";
  if(std::filesystem::canonical(dir)!=dir)
    throw std::runtime_error("Invalid CT session output");
  std::filesystem::current_path(dir);
  batchRun->field_seed=seed;
  spectrum.reset_counts(batches);
  prepare_ct_grid(scores.gpu,batches,scores.independent.data());
  } while(true);
}
