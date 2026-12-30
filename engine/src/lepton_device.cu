#include "Lepton.hh"
#include "StudioMedia.hh"
#include "corecel/data/StateDataStore.hh"
#include "corecel/sys/Device.hh"
#include "celeritas/global/CoreParams.hh"
#include "celeritas/phys/ParticleParams.hh"
#include "celeritas/phys/PhysicsParams.hh"
#include <cuda_runtime.h>
#include <stdexcept>
#include <string>

namespace lattice_el {
namespace {
void check(cudaError_t error) {
  if (error!=cudaSuccess)
    throw std::runtime_error(std::string("Lepton test: ")+cudaGetErrorString(error));
}
__global__ void sample(DeviceCRef<ParticleParamsData> pp,DeviceCRef<PhysicsParamsData> hp,
                       DeviceRef<ParticleStateData> ps,DeviceRef<PhysicsStateData> hs,
                       ParticleId pid,PhysMatId mid,Tables const* tab,Record* data,unsigned n) {
#if CELER_DEVICE_COMPILE
  unsigned i=threadIdx.x+blockIdx.x*blockDim.x;
  if (i>=n) return;
  auto slot=id_cast<TrackSlotId>(i);
  auto in=data[i].input;
  ParticleTrackView part(pp,ps,slot);
  part=ParticleTrackInitializer{pid,units::MevEnergy{in.mev}};
  PhysicsTrackView phys(hp,hs,part,mid,slot);
  data[i].device=current(part,phys,in,tab->stop);
  data[i].port=direct(*tab,in);
#endif
}
}

bool verify_medium(CoreParams const&, PhysMatId, unsigned);

void test_device(CoreParams const& core, ParticleId pid, PhysMatId mid,
                 Tables const& t,Record* data,unsigned n) {
  if (!device() || !n || !data || !pid || !mid || !verify_medium(core,mid,t.medium))
    throw std::runtime_error("Invalid CUDA lepton probe or mismatched material");
  StateDataStore<ParticleStateData,MemSpace::device> ps(core.particle()->host_ref(),n);
  StateDataStore<PhysicsStateData,MemSpace::device> hs(core.physics()->host_ref(),n);
  // Stage one full set of Geant4 vectors per charge and medium. Only a
  // pointer crosses the kernel argument boundary, irrespective of grid size.
  Tables* tab=nullptr;
  Record* dev=nullptr;
  auto bytes=n*sizeof(Record);
  check(cudaMalloc(&tab,sizeof(Tables)));
  try {
    check(cudaMalloc(&dev,bytes));
    check(cudaMemcpy(tab,&t,sizeof(Tables),cudaMemcpyHostToDevice));
    check(cudaMemcpy(dev,data,bytes,cudaMemcpyHostToDevice));
    sample<<<(n+127)/128,128>>>(core.particle()->device_ref(),core.physics()->device_ref(),
                                ps.ref(),hs.ref(),pid,mid,tab,dev,n);
    check(cudaGetLastError());
    check(cudaMemcpy(data,dev,bytes,cudaMemcpyDeviceToHost));
  } catch (...) {
    cudaFree(dev);
    cudaFree(tab);
    throw;
  }
  check(cudaFree(dev));
  check(cudaFree(tab));
}
}
