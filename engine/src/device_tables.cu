// Controlled parity check: evaluate the same Celeritas function on the GPU
// without generating random numbers or running a particle history.
#include "corecel/data/StateDataStore.hh"
#include "corecel/sys/Device.hh"
#include "celeritas/Units.hh"
#include "celeritas/global/CoreParams.hh"
#include "celeritas/mat/MaterialView.hh"
#include "celeritas/phys/ParticleParams.hh"
#include "celeritas/phys/ParticleTrackView.hh"
#include "celeritas/phys/PhysicsParams.hh"
#include "celeritas/phys/PhysicsTrackView.hh"
#include <cuda_runtime.h>
#include <stdexcept>
#include <string>
#include <vector>

namespace lattice_probe {
using namespace celeritas;
struct PhotonRow {
  double mev;
  double partial[4];
};
struct Order { unsigned index[4]; };

void ok(cudaError_t err) {
  if (err!=cudaSuccess)
    throw std::runtime_error(std::string("Photon table probe: ")+cudaGetErrorString(err));
}

__global__ void evaluate(DeviceCRef<ParticleParamsData> pp,
                         DeviceCRef<PhysicsParamsData> hp,
                         DeviceCRef<MaterialParamsData> mp,
                         DeviceRef<ParticleStateData> ps,
                         DeviceRef<PhysicsStateData> hs, ParticleId pid,
                         PhysMatId mid,Order order,PhotonRow* rows,unsigned n) {
#if CELER_DEVICE_COMPILE
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
  if (i>=n) return;
  auto slot=id_cast<TrackSlotId>(i);
  units::MevEnergy e{rows[i].mev};
  ParticleTrackView particle(pp,ps,slot);
  particle=ParticleTrackInitializer{pid,e};
  MaterialView water(mp,mid);
  PhysicsTrackView view(hp,hs,particle,mid,slot);
  for (unsigned j=0;j<4;++j) {
    auto proc=id_cast<ParticleProcessId>(order.index[j]);
    rows[i].partial[j]=view.calc_xs(proc,water,e)*units::centimeter.value();
  }
#endif
}
}

void device_photons(celeritas::CoreParams const& core,
                    celeritas::DeviceCRef<celeritas::MaterialParamsData> const& mats,
                    celeritas::ParticleId pid,celeritas::PhysMatId mid,
                    unsigned const* processes,double const* mev,unsigned n,double* results) {
  using namespace celeritas;
  using namespace lattice_probe;
  if (!device() || n==0) throw std::runtime_error("GPU required for table comparison");
  StateDataStore<ParticleStateData,MemSpace::device> ps(core.particle()->host_ref(),n);
  StateDataStore<PhysicsStateData,MemSpace::device> hs(core.physics()->host_ref(),n);
  Order order{};
  for (unsigned i=0;i<4;++i) order.index[i]=processes[i];
  std::vector<PhotonRow> copy(n);
  for (unsigned i=0;i<n;++i) copy[i].mev=mev[i];
  auto bytes=copy.size()*sizeof(PhotonRow);
  PhotonRow* gpu=nullptr;
  ok(cudaMalloc(&gpu,bytes));
  try {
    ok(cudaMemcpy(gpu,copy.data(),bytes,cudaMemcpyHostToDevice));
    evaluate<<<(n+127)/128,128>>>(core.particle()->device_ref(),core.physics()->device_ref(),
        mats,ps.ref(),hs.ref(),pid,mid,order,gpu,n);
    ok(cudaGetLastError());
    ok(cudaMemcpy(copy.data(),gpu,bytes,cudaMemcpyDeviceToHost));
  } catch (...) {
    cudaFree(gpu);
    throw;
  }
  ok(cudaFree(gpu));
  for (unsigned i=0;i<n;++i)
    for (unsigned j=0;j<4;++j)
      results[4*i+j]=copy[i].partial[j];
}
