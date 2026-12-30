#include "Score.hh"
#ifdef STUDIO_INFLUENCE
#include <cstdio>
#include <fstream>
#endif
#include "StudioMedia.hh"
#include "UnitChord.hh"
#include <iostream>
#include <type_traits>
#include "Hcp.hh"
#include "PointSet.hh"
#include "Trace.hh"
#include "corecel/sys/Device.hh"
#include "corecel/sys/ActionRegistry.hh"
#include "corecel/sys/Stream.hh"
#include "celeritas/Units.hh"
#include "celeritas/global/CoreParams.hh"
#include "celeritas/user/StepCollector.hh"
#include "celeritas/user/StepInterface.hh"
celeritas::ParticleId gamma_id(celeritas::CoreParams const&);
celeritas::VolumeId water_volume(celeritas::CoreParams const&);
celeritas::VolumeId studio_volume(celeritas::CoreParams const&, const char*);
#include <cuda_runtime.h>
#include <cub/device/device_scan.cuh>
#include <cstdlib>
#include <string_view>
#include <stdexcept>
#include <string>
#include <memory>
#include <vector>

namespace {
using celeritas::DetectorId;
using celeritas::VolumeId;
using celeritas::Real3;
using celeritas::StepPoint;
using celeritas::StepSelection;
using celeritas::StepInterface;
using celeritas::device;
namespace units = celeritas::units;
void check(cudaError_t err) {
  if (err != cudaSuccess)
    throw std::runtime_error(std::string("GPU scoring: ")+cudaGetErrorString(err));
}
#include "SparseReturn.cuh"
#ifdef STUDIO_INFLUENCE
#include "Influence.cuh"
#endif
__global__ void cache_regions(unsigned char* out,studio::GridShape shape,Lattice lattice) {
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  if (i>=int(shape.count())) return;
  const int ny=shape.ny,nz=shape.nz;
  double x=shape.center(0,i/(ny*nz));
  double y=shape.center(1,(i/nz)%ny);
  double z=shape.center(2,i%nz);
  auto v=locate(x,y,z,shape,lattice);
  out[i]=v.index==i ? static_cast<unsigned char>(v.region) : 255;
}
__global__ void cache_hcp(unsigned char* out,studio::GridShape shape,hcp::Layout layout) {
  int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i<int(shape.count())) out[i]=hcp::classify(layout,i,shape);
}
struct PhotonModels {
  celeritas::ActionId id[4];
  celeritas::ActionId g4_compton;
  celeritas::ActionId g4_conversion;
};
__global__ void measure_transmission(int n,DetectorId const* detector,Real3 const* pre,Real3 const* post,
    celeritas::TrackId const* parent,celeritas::ParticleId const* pid,celeritas::ParticleId photon,
    double mm,Attenuation* score,celeritas::ActionId const* action,PhotonModels ids) {
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  if (i>=n || !detector[i] || parent[i] || pid[i]!=photon ||
      fabs(pre[i][2]/mm-Attenuation::start_mm)>=1e-8) return;
  double z=post[i][2]/mm;
  atomicAdd(&score->entry,1ULL);
  if (z>=Attenuation::start_mm+100.) atomicAdd(&score->at10,1ULL);
  if (z>=Attenuation::start_mm+200.) atomicAdd(&score->at20,1ULL);
  if (z>=150.-1.e-8) atomicAdd(&score->exit,1ULL);
  else {
    unsigned j=0;
    while (j<4 && action[i]!=ids.id[j]) ++j;
    if (ids.g4_compton && action[i]==ids.g4_compton) j=1;
    if (ids.g4_conversion && action[i]==ids.g4_conversion) j=2;
    atomicAdd(&score->processes[j],1ULL);
  }
}
template<bool Cached>
__global__ void tally(int count, DetectorId const* detector, Real3 const* pre,
                      Real3 const* post, units::MevEnergy const* de,
                      studio::GridShape shape, double* grid, Batch* batch, double mm_unit,
                      celeritas::ParticleId const* id, celeritas::ParticleId gamma, Lattice lattice,
                      unsigned mask, unsigned char const* regions,int const* device_event,
                      unsigned* calls) {
  int i = blockIdx.x*blockDim.x + threadIdx.x;
  // Independent execution evidence for graphs. This kernel is serialized
  // within the single transport stream. Count even a step with no detector hit.
  if(i==0 && calls) ++*calls;
  if (i >= count || !detector[i]) return;
  const double e = de[i].value();
  if (e <= 0) return;
  // The volume is unchanged. Spread the four highly contended regional
  // counters over a power-of-two number of independent per-event replicas.
  if(device_event) batch+=(*device_event)*(mask+1);
  batch += static_cast<unsigned>(i) & mask;
  if (id) {
    double p[3], q[3];
    for (int j=0;j<3;++j) {p[j]=pre[i][j]/mm_unit; q[j]=post[i][j]/mm_unit;}
    Chord line(p,q,id[i]==gamma,shape);
    Voxel v;
    double f;
    while (line.next(v,f,lattice,Cached ? regions : nullptr)) {
      if (v.index<0 || v.region>3 || !isfinite(e)) {atomicAdd(&batch->outside,1ULL); return;}
      atomicAdd(grid+v.index,e*f);
      atomicAdd(&batch->edep[v.region],e*f);
    }
    atomicAdd(&batch->hits,1ULL);
    return;
  }
  double pos[3];
  for (int j=0; j<3; ++j)
    pos[j] = 0.5*(pre[i][j]/mm_unit + post[i][j]/mm_unit);
  Voxel v = locate(pos[0],pos[1],pos[2],shape,lattice);
  if (v.index < 0 || !isfinite(e)) {
    atomicAdd(&batch->outside, 1ULL);
    return;
  }
  atomicAdd(grid+v.index, e);
  atomicAdd(&batch->edep[v.region], e);
  atomicAdd(&batch->hits, 1ULL);
}

// Per-mode entry points leave the original generic implementation intact.
// Paths 2 through 5 skip divisions when an axis cannot reach another face.
// Only paths 3 and 5 merge successive deposits in the same region. They
// always retain the full list of voxel increments.
template<int Path>
__global__ void tally_unit(int count, DetectorId const* detector, Real3 const* pre,
                 Real3 const* post, units::MevEnergy const* de, double* grid,
                 Batch* batches, celeritas::ParticleId const* id, celeritas::ParticleId gamma,
                 unsigned mask,unsigned char const* regions,int const* event,unsigned* calls) {
    static_assert(Path>=1 && Path<=5);
    constexpr bool merge=Path==3 || Path==5;
    const unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    if(!i) ++*calls;
    if(i>=count || !detector[i]) return;
    const double e=de[i].value();
    if(e<=0.) return;
    Batch* b=batches+(*event)*(mask+1)+(i&mask);
    if(!isfinite(e)) {atomicAdd(&b->outside,1ULL);return;}
    double p[3],q[3];
    for(int j=0;j<3;++j) {
        p[j]=pre[i][j]/units::millimeter.value();
        q[j]=post[i][j]/units::millimeter.value();
    }
    const bool neutral=id[i]==gamma;
    Voxel v;
    double f;
    if constexpr (Path==1) {
        Chord line(p,q,neutral,300);
        while(line.next(v,f,{},regions)) {
            if(v.index<0 || v.region>3) {atomicAdd(&b->outside,1ULL);return;}
            atomicAdd(grid+v.index,e*f);
            atomicAdd(&b->edep[v.region],e*f);
        }
    } else {
        lattice_unit::UnitChord line(p,q,neutral);
        int previous=-1;
        double sum=0.;
        while(line.next(v,f,regions)) {
            if(v.index<0 || v.region>3) {atomicAdd(&b->outside,1ULL);return;}
            const double x=e*f;
            atomicAdd(grid+v.index,x);
            if constexpr (merge) {
                if(v.region!=previous) {
                    if(previous>=0) atomicAdd(&b->edep[previous],sum);
                    previous=v.region;
                    sum=0.;
                }
                sum+=x;
            } else {
                atomicAdd(&b->edep[v.region],x);
            }
        }
        if constexpr (merge) {
            if(previous>=0) atomicAdd(&b->edep[previous],sum);
        }
    }
    atomicAdd(&b->hits,1ULL);
}

// The optional dose grid does not change the native kernel, source or transport.
template<bool Full>
__global__ void tally_independent(int count, DetectorId const* detector,
    Real3 const* pre, Real3 const* post, units::MevEnergy const* de,
    celeritas::ParticleId const* id, celeritas::ParticleId gamma, double mm,
    studio::GridShape ct, studio::DoseGrid mesh, Batch* batches,
    unsigned mask,int const* cursor,unsigned* calls,
    celeritas::PrimaryId const* primary,unsigned per_block
#ifdef STUDIO_INFLUENCE
    ,influence::Map component
#endif
    ) {
  int i=blockIdx.x*blockDim.x+threadIdx.x;
  if (mesh.blocks && !i) ++*calls;
  if (i>=count || !detector[i]) return;
  double e=de[i].value();
  if (e<=0.) return;
  double p[3],q[3];
  for (int j=0;j<3;++j) {p[j]=pre[i][j]/mm; q[j]=post[i][j]/mm;}
  std::size_t offset=0;
  if (mesh.blocks) {
    unsigned event=static_cast<unsigned>(*cursor);
    if (per_block) {
      if (!primary[i]) {atomicAdd(&batches->outside,1ULL);return;}
      event=primary[i].unchecked_get()/per_block;
    }
    if (event>=mesh.blocks) {atomicAdd(&batches->outside,1ULL);return;}
    batches+=event*(mask+1)+(static_cast<unsigned>(i)&mask);
    offset=event*mesh.stride();
    atomicAdd(&batches->edep[0],e);
    atomicAdd(&batches->hits,1ULL);
  }
  if constexpr(Full) {
    // The selected box coincides exactly with the CT box: clip() is
    // identically [0,1]. Still traverse the selected dose grid, even if
    // its resolution differs from that of the material grid.
    Chord line(p,q,id[i]==gamma,mesh.shape,true);
    Voxel item;
    double fraction;
    while(line.next(item,fraction)) {
      if(item.index<0 || !isfinite(e)) {atomicAdd(&batches->outside,1ULL);return;}
#ifdef STUDIO_INFLUENCE
      const double deposit=__dmul_rn(e,fraction);
      const double previous=atomicAdd(mesh.energy+offset+item.index,deposit);
      component.score(primary[i].unchecked_get(),item.index,deposit,previous);
#else
      atomicAdd(mesh.energy+offset+item.index,e*fraction);
#endif
    }
  } else {
    DoseChord line(p,q,id[i]==gamma,ct,mesh);
    int index;
    double fraction;
    while (line.next(index,fraction)) {
      if (index<0 || !isfinite(e)) {atomicAdd(&batches->outside,1ULL); return;}
      atomicAdd(mesh.energy+offset+index,e*fraction);
    }
  }
}

class DirectScore final : public StepInterface {
  Grid* grid_;
  std::vector<VolumeId> detectors_;
  celeritas::ParticleId gamma_;
  PhotonModels models_{};
 public:
  DirectScore(Grid* g, celeritas::CoreParams const& core,
              celeritas::ParticleId gamma,PhotonModels models={})
      : grid_(g), gamma_(gamma), models_(models) {
    for(unsigned i=1;i<studio::media_count();++i)
      detectors_.push_back(studio_volume(core,studio::volume_name(i)));
    if(studio::is_ct()) detectors_.push_back(studio_volume(core,"AirInsert"));
  }
  Filters filters() const override {
    Filters f;
    for(unsigned i=0;i<detectors_.size();++i)
      if (!detectors_[i] || !f.detectors.emplace(detectors_[i],DetectorId{i}).second)
        throw std::runtime_error("Missing CT detector id");
    f.nonzero_energy_deposition = trace::rows.empty() && !grid_->transmission;
    return f;
  }
  StepSelection selection() const override {
    StepSelection s;
    s.energy_deposition = true;
    s.primary_id = grid_->pool_primaries!=0;
    s.particle_id = grid_->split;
    s.parent_id = grid_->transmission!=nullptr;
    s.post_step_action_id = grid_->transmission!=nullptr;
    s.points[StepPoint::pre].pos = true;
    s.points[StepPoint::post].pos = true;
    if (!trace::rows.empty()) {
      s.points[StepPoint::pre].dir = s.points[StepPoint::post].dir = true;
      s.points[StepPoint::pre].energy = s.points[StepPoint::post].energy = true;
      s.track_step_count = s.step_length = s.parent_id = s.post_step_action_id = true;
    }
    return s;
  }
  void process_steps(HostStepState state) override {
    if (!grid_->host_only || state.stream_id.get()!=0 ||
        grid_->event<0 || grid_->event>=grid_->batch_count)
      throw std::runtime_error("Unexpected CPU transport");
    auto const& a=state.steps.data;
    auto& b=grid_->batches[grid_->event];
    for (std::size_t i=0;i<state.steps.size();++i) {
      if (!a.detector_id.data().get()[i]) continue;
      double e=a.energy_deposition.data().get()[i].value();
      double p[3],q[3];
      for (int j=0;j<3;++j) {
        p[j]=a.points[StepPoint::pre].pos.data().get()[i][j]/units::millimeter.value();
        q[j]=a.points[StepPoint::post].pos.data().get()[i][j]/units::millimeter.value();
      }
      if (!trace::rows.empty() && !a.parent_id.data().get()[i]) {
        auto const& pre=a.points[StepPoint::pre];
        auto const& post=a.points[StepPoint::post];
        auto action=a.post_step_action_id.data().get()[i];
        trace::sample(grid_->event, a.track_step_count.data().get()[i],
            pre.energy.data().get()[i].value(),post.energy.data().get()[i].value(),e,
            a.step_length.data().get()[i]/units::millimeter.value(),p,q,
            pre.dir.data().get()[i].data(),post.dir.data().get()[i].data(),
            action ? int(action.get()) : -1);
      }
      if (e<=0) continue;
      Chord line(p,q,a.particle_id.data().get()[i]==gamma_,grid_->shape);
      Voxel v;
      double f;
      while (line.next(v,f,grid_->lattice)) {
        if (v.index<0 || !std::isfinite(e)) throw std::runtime_error("Invalid CPU hit");
        grid_->energy[v.index]+=e*f;
        b.edep[v.region]+=e*f;
      }
      ++b.hits;
    }
    ++grid_->launches;
  }
  void process_steps(DeviceStepState state) override {
    if (grid_->host_only || state.stream_id.get() != 0 || grid_->event < 0 || grid_->event >= grid_->batch_count)
      throw std::runtime_error("Expected one stream and a valid active batch");
    auto const& a = state.steps.data;
    auto stream = device().stream(state.stream_id).get();
    int n = state.steps.size();
    if (grid_->gpu_transmission) {
      measure_transmission<<<(n+255)/256,256,0,stream>>>(n, a.detector_id.data().get(),
          a.points[StepPoint::pre].pos.data().get(),a.points[StepPoint::post].pos.data().get(),
          a.parent_id.data().get(),a.particle_id.data().get(),gamma_,units::millimeter.value(),
          grid_->gpu_transmission+grid_->event,a.post_step_action_id.data().get(),models_);
      check(cudaGetLastError());
    }
    if (grid_->independent.energy) {
      if (grid_->independent.blocks && (!grid_->device_event || !grid_->device_launches ||
          grid_->independent.blocks!=static_cast<unsigned>(grid_->batch_count) ||
          grid_->energy || grid_->regions || !grid_->split))
        throw std::runtime_error("Invalid selected-grid CUDA configuration");
      auto independent=[&](auto full) {
        tally_independent<decltype(full)::value><<<(n+255)/256,256,0,stream>>>(n,a.detector_id.data().get(),
            a.points[StepPoint::pre].pos.data().get(),a.points[StepPoint::post].pos.data().get(),
            a.energy_deposition.data().get(),a.particle_id.data().get(),gamma_,
            units::millimeter.value(),grid_->shape,grid_->independent,grid_->batches,
            static_cast<unsigned>(grid_->shards-1),grid_->device_event,grid_->device_launches,
            grid_->pool_primaries ? a.primary_id.data().get() : nullptr,grid_->pool_primaries
#ifdef STUDIO_INFLUENCE
            ,influence::active
#endif
            );
      };
      auto const& mesh=grid_->independent;
      auto mode=std::getenv("LAB_CT_ACCEL");
      bool entire=mode && std::string_view(mode)=="fast-grouped"
                  && grid_->pool_primaries && grid_->history_rng
                  && full_centered_box(grid_->shape,mesh);
      if(entire) independent(std::true_type{});
      else independent(std::false_type{});
      check(cudaGetLastError());
      if (grid_->independent.blocks) {++grid_->launches;return;}
    }
    auto launch=[&](auto use_cache) {
      tally<decltype(use_cache)::value><<<(n+255)/256,256,0,stream>>>(n, a.detector_id.data().get(),
        a.points[StepPoint::pre].pos.data().get(), a.points[StepPoint::post].pos.data().get(),
        a.energy_deposition.data().get(), grid_->shape, grid_->energy,
        grid_->batches + (grid_->device_event ? 0 : grid_->event*grid_->shards), units::millimeter.value(),
        grid_->split ? a.particle_id.data().get() : nullptr, gamma_, grid_->lattice,
        static_cast<unsigned>(grid_->shards-1),grid_->regions,grid_->device_event,grid_->device_launches);
    };
    if(grid_->score_path) {
      if(grid_->bins!=300 || !studio::unit_score_grid(grid_->shape) ||
         !grid_->regions || !grid_->device_event ||
         !grid_->device_launches || !grid_->split || grid_->gpu_transmission || !grid_->cache_regions)
        throw std::runtime_error("Unit grid mode requires a cached full-field water calculation");
      auto fast=[&](auto k) {
        constexpr int path=decltype(k)::value;
        constexpr unsigned nt=path<4?256:128;
        tally_unit<path><<<(n+nt-1)/nt,nt,0,stream>>>(n,a.detector_id.data().get(),
            a.points[StepPoint::pre].pos.data().get(),a.points[StepPoint::post].pos.data().get(),
            a.energy_deposition.data().get(),grid_->energy,grid_->batches,a.particle_id.data().get(),
            gamma_,static_cast<unsigned>(grid_->shards-1),grid_->regions,grid_->device_event,
            grid_->device_launches);
        std::cout<<"score_path="<<path<<" block="<<nt<<" length=300 merge="
                 <<int(path==3 || path==5)<<"\n";
      };
      switch(grid_->score_path) {
        case 1:fast(std::integral_constant<int,1>{});break;
        case 2:fast(std::integral_constant<int,2>{});break;
        case 3:fast(std::integral_constant<int,3>{});break;
        case 4:fast(std::integral_constant<int,4>{});break;
        case 5:fast(std::integral_constant<int,5>{});break;
        default:throw std::runtime_error("Invalid scoring path");
      }
    } else if (grid_->cache_regions) launch(std::true_type{});
    else launch(std::false_type{});
    check(cudaGetLastError());
    ++grid_->launches;
  }
};
}

void install_score(celeritas::CoreParams const& core, Grid* g) {
  if (g->host_only) {
    if (celeritas::device() || !g->energy || !g->batches) throw std::runtime_error("Invalid host arguments");
    celeritas::StepCollector::make_and_insert(core,
        {std::make_shared<DirectScore>(g,core,gamma_id(core))});
    return;
  }
  if (!celeritas::device()) throw std::runtime_error("No active Celeritas GPU");
  auto id = water_volume(core);
  if (!id || g->energy) throw std::runtime_error("Require one water volume, one run");
  const std::size_t cells = g->shape.count();
  if (!cells) throw std::runtime_error("Invalid scoring grid");
  const auto bytes = cells*sizeof(double);
  if (g->independent.energy) {
    auto& mesh=g->independent;
    g->independent_host=mesh.energy;
    // Reserve the largest single field before capturing graphs. Late CUDA
    // reallocation on WDDM can displace live geometry from local memory.
    const auto size=(g->ct_capacity ? std::size_t(g->ct_capacity)*mesh.stride()
                                    : mesh.entries())*sizeof(double);
    check(cudaMalloc(&mesh.energy,size));
    check(cudaMemset(mesh.energy,0,size));
#ifdef STUDIO_INFLUENCE
    influence::prepare(*g);
#endif
  }
  if (!g->independent.blocks) check(cudaMalloc(&g->energy, bytes));
  const std::size_t batch_bytes=std::size_t(g->ct_capacity ? g->ct_capacity : g->batch_count)*g->shards*sizeof(Batch);
  check(cudaMalloc(&g->batches, batch_bytes));
  if (!g->independent.blocks) check(cudaMemset(g->energy, 0, bytes));
  check(cudaMemset(g->batches, 0, batch_bytes));
  if (g->transmission) {
    check(cudaMalloc(&g->gpu_transmission,sizeof(Attenuation)*g->batch_count));
    check(cudaMemset(g->gpu_transmission,0,sizeof(Attenuation)*g->batch_count));
  }
  if (g->cache_regions && !g->independent.blocks) {
    check(cudaMalloc(&g->regions,cells));
    if(g->lattice.side==0) {
      if(!g->point_set) throw std::runtime_error("Invalid point geometry");
      lattice_points::validate(*g->point_set);
      // One generic host label map in physical mm; the old 300 mm, 1 mm
      // labels are reproduced bit for bit.  Upload is simpler and exact.
      std::vector<unsigned char> labels(cells,0);
      lattice_points::assign_regions(labels.data(),g->shape,*g->point_set);
      check(cudaMemcpy(g->regions,labels.data(),cells,cudaMemcpyHostToDevice));
    } else if(g->lattice.side==19) {
      auto h=hcp::make(g->lattice.spacing,g->lattice.roi_diameter);
      cache_hcp<<<(cells+255)/256,256>>>(g->regions,g->shape,h);
    } else {
      cache_regions<<<(cells+255)/256,256>>>(g->regions,g->shape,g->lattice);
    }
    check(cudaGetLastError());
  }
  check(cudaDeviceSynchronize());
  if (g->fused) {
    install_fused(core,g);
    return;
  }
  // The registered pre/post actions own the callback. No Geant4 SD is attached.
  PhotonModels models{};
  if (g->transmission) {
    char const* labels[]={"photoel-livermore","scat-klein-nishina","conv-bethe-heitler","scat-rayleigh"};
    models.g4_compton=core.action_reg()->find_action("g4-compton-scatter");
    models.g4_conversion=core.action_reg()->find_action("g4-pair-conversion");
    for (unsigned j=0;j<4;++j) {
      models.id[j]=core.action_reg()->find_action(labels[j]);
      if (!models.id[j]) throw std::runtime_error("Missing primary model");
    }
  }
  celeritas::StepCollector::make_and_insert(core,
      {std::make_shared<DirectScore>(g,core,gamma_id(core),models)});
}
namespace {
void copy_regional(Grid const& g,Batch* out,int count) {
  if (g.shards==1) {
    check(cudaMemcpy(out,g.batches,sizeof(Batch)*count,cudaMemcpyDeviceToHost));
    return;
  }
  std::vector<Batch> parts(std::size_t(count)*g.shards);
  check(cudaMemcpy(parts.data(),g.batches,parts.size()*sizeof(Batch),cudaMemcpyDeviceToHost));
  for (int j=0;j<count;++j) {
    Batch sum{};
    for (int k=0;k<g.shards;++k) {
      Batch const& part=parts[j*g.shards+k];
      sum.hits+=part.hits;
      sum.outside+=part.outside;
      for (int i=0;i<4;++i) sum.edep[i]+=part.edep[i];
    }
    out[j]=sum;
  }
}
}
void read_batches(Grid const& g, Batch* out, int count) {
  if (!g.batches || count<1 || count>g.batch_count)
    throw std::runtime_error("Invalid batch checkpoint");
  check(cudaDeviceSynchronize());
  copy_regional(g,out,count);
}
void copy_repeated_score(Grid* g,double* out,bool last) {
  if(!g || g->host_only || g->gpu_transmission || g->transmission || g->fused ||
     g->before || !g->cache_regions || !g->regions || !g->energy || !g->batches ||
     !g->launches || !out || !g->shape.count())
    throw std::runtime_error("Unsupported repeated GPU score");
  if(last) {
    download_score(g,out,nullptr);
    return;
  }
  auto cells=g->shape.count();
  check(cudaDeviceSynchronize());
  check(cudaMemcpy(out,g->energy,cells*sizeof(double),cudaMemcpyDeviceToHost));
  check(cudaMemset(g->energy,0,cells*sizeof(double)));
  check(cudaMemset(g->batches,0,std::size_t(g->batch_count)*g->shards*sizeof(Batch)));
  check(cudaDeviceSynchronize());
}
// The step collector holds the Grid, not the individual buffers. Recycle
// only after the graph has finished and released all captured pointers.
std::size_t snapshot_ct_grid(Grid& g,std::size_t physical_free) {
  if (!g.independent.blocks || !g.independent_host || !g.independent.energy ||
      !g.launches || g.energy || g.regions || !g.batches || g.device_event || g.device_launches)
    throw std::runtime_error("Incomplete resident CT score");
  check(cudaDeviceSynchronize());
#ifdef STUDIO_INFLUENCE
  influence::snapshot();
#endif
  // Probe only after the full transport graph and all geometry have been
  // allocated. Keep space for the desktop and the next graph. A second
  // double-precision tally can be cleared concurrently with readback.
  auto const bytes=std::size_t(g.ct_capacity)*g.independent.stride()*sizeof(double);
  std::size_t free{},total{};
  check(cudaMemGetInfo(&free,&total));
  auto const reserve=std::max<std::size_t>(640ull<<20,total/12);
  auto const available=std::min(free,physical_free);
  std::cout<<"ct_vram_total="<<total<<" ct_vram_free="<<free
           <<" ct_board_free="<<physical_free<<" ct_vram_reserve="<<reserve<<'\n';
  if (g.ct_spare && available<reserve) {
    check(cudaStreamDestroy(static_cast<cudaStream_t>(g.ct_clear_stream)));
    check(cudaFree(g.ct_spare));
    g.ct_spare=nullptr;
    g.ct_clear_stream=nullptr;
  }
  if (!g.ct_probed) {
    g.ct_probed=true;
    if (bytes>=(8ull<<20) && available>reserve && bytes<=available-reserve) {
      auto code=cudaMalloc(&g.ct_spare,bytes);
      if (code==cudaErrorMemoryAllocation) {
        cudaGetLastError();
        g.ct_spare=nullptr;
      } else {
        check(code);
        cudaStream_t stream{};
        check(cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking));
        g.ct_clear_stream=stream;
      }
    }
  }
  std::cout<<"ct_score_buffers="<<(g.ct_spare?2:1)<<" ct_buffer_bytes="<<bytes<<'\n';
  auto used=sparse_return::download(g);
  if(g.ct_spare)
    check(cudaMemsetAsync(g.ct_spare,0,bytes,static_cast<cudaStream_t>(g.ct_clear_stream)));
  if(!used) check(cudaMemcpy(g.independent_host,g.independent.energy,
                             g.independent.entries()*sizeof(double),cudaMemcpyDeviceToHost));
  auto n=g.independent.entries();
  auto words=used ? used+(n+63)/64 : n;
  std::cout<<"ct_snapshot_cells="<<n<<" packed_values="<<used
           <<" returned_bytes="<<words*sizeof(double)<<'\n';
  return used;
}

void release_ct_grid(Grid& g) {
  check(cudaDeviceSynchronize());
#ifdef STUDIO_INFLUENCE
  influence::release();
#endif
  if (g.ct_clear_stream) check(cudaStreamDestroy(static_cast<cudaStream_t>(g.ct_clear_stream)));
  if (g.ct_spare) check(cudaFree(g.ct_spare));
  check(cudaFree(g.independent.energy));
  check(cudaFree(g.batches));
  g.independent.energy=g.independent_host;
  g.independent_host=g.ct_spare=nullptr;
  g.ct_clear_stream=nullptr;
  g.batches=nullptr;
}

void prepare_ct_grid(Grid& g,int blocks,double* host) {
  auto& mesh=g.independent;
  if (!host || !mesh.blocks || g.device_event || g.device_launches || blocks<2 || blocks>g.ct_capacity)
    throw std::runtime_error("Invalid resident CT restart");
  auto bytes=std::size_t(blocks)*g.shards*sizeof(Batch);
  g.independent_host=host;
  mesh.blocks=blocks;
  g.batch_count=blocks;
  if(g.ct_spare) {
    check(cudaStreamSynchronize(static_cast<cudaStream_t>(g.ct_clear_stream)));
    std::swap(mesh.energy,g.ct_spare);
  } else {
    check(cudaMemset(mesh.energy,0,mesh.entries()*sizeof(double)));
  }
  check(cudaMemset(g.batches,0,bytes));
}

void download_score(Grid* g, double* out, Batch* batches) {
  bool const mesh_only=g->independent.blocks!=0;
  if (!g->launches || (mesh_only ? !g->independent_host || !g->independent.energy ||
                                    out || g->energy || g->regions : !g->energy))
    throw std::runtime_error("Missing GPU tallies");
  std::size_t cells = g->shape.count();
  check(cudaDeviceSynchronize());
  if (out) check(cudaMemcpy(out, g->energy, cells*sizeof(double), cudaMemcpyDeviceToHost));
  else if (!mesh_only && (g->ct_mode!=1 || !(g->ct_mev>0.))) throw std::runtime_error("Missing compact dose");
  // A resident run has already merged its shards and downloaded the
  // completed batch prefix in the final run action.
  if (batches) copy_regional(*g,batches,g->batch_count);
  if (g->gpu_transmission) {
    check(cudaMemcpy(g->transmission,g->gpu_transmission,g->batch_count*sizeof(Attenuation),
                     cudaMemcpyDeviceToHost));
    check(cudaFree(g->gpu_transmission));
    g->gpu_transmission=nullptr;
  }
  if (g->independent_host) {
    auto& mesh=g->independent;
    const auto size=mesh.entries()*sizeof(double);
    check(cudaMemcpy(g->independent_host,mesh.energy,size,cudaMemcpyDeviceToHost));
    check(cudaFree(mesh.energy));
    mesh.energy=g->independent_host;
    g->independent_host=nullptr;
  }
  if (g->energy) check(cudaFree(g->energy));
  check(cudaFree(g->batches));
  if (g->regions) check(cudaFree(g->regions));
  if (g->before) check(cudaFree(g->before));
  g->before=nullptr;
  g->regions=nullptr;
  g->energy = nullptr;
  g->batches = nullptr;
}
