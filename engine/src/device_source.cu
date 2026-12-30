#include "RunLimits.hh"
#include "DeviceSource.hh"
#include "celeritas/Units.hh"
#include "corecel/sys/Device.hh"
#include "corecel/sys/Stream.hh"
#include <cuda_runtime.h>
#include <stdexcept>
#include <string>
#include <vector>
namespace lattice_source {
namespace {
void check(cudaError_t s) {
  if (s!=cudaSuccess) throw std::runtime_error(std::string("GPU source: ")+cudaGetErrorString(s));
}

__global__ void emit(Parameters const* ptr,celeritas::Primary* output,celeritas::ParticleId particle,
                     int event,int packet,u64* digests,u32* counts,int const* cursor,
                     lattice_points::Set const* pattern,u32* angles) {
  using namespace celeritas;
  Parameters const& p=*ptr;
  if(cursor) event=*cursor+blockIdx.z;
  const unsigned idx=event*packet+blockIdx.y;
  unsigned long long sum=0;
  for(unsigned i=blockIdx.x*blockDim.x+threadIdx.x;i<unsigned(p.photons);i+=gridDim.x*blockDim.x) {
    u32 ordinal=idx*p.photons+i;
    int bin=0;
    auto r=generate(p,ordinal,pattern,angles ? &bin : nullptr);
    if(angles) atomicAdd(angles+bin,1u);
    sum^=fingerprint(r,ordinal);
    if(r.bin>=0) atomicAdd(counts+event*p.nbins+r.bin,1u);
    // Reverse the whole batch just as in BulkRun::fill.
    unsigned k=packet*p.photons-1-(blockIdx.y*p.photons+i);
    Primary t{};
    t.particle_id=particle;
    t.energy=units::MevEnergy{r.kev*0.001};
    t.event_id=EventId{0};
    // One contiguous stack, popped from the back. Keep local primary order
    // and encode ownership so all descendants carry the original score ID.
    t.primary_id=id_cast<PrimaryId>(k+blockIdx.z*packet*p.photons);
    t.unique_event_id=id_cast<UniqueEventId>(event);
    const double mm=units::millimeter.value();
    t.position[0]=r.x*mm; t.position[1]=r.y*mm; t.position[2]=r.z*mm;
    t.direction[0]=r.dx; t.direction[1]=r.dy; t.direction[2]=r.dz;
    output[k+(gridDim.z-1-blockIdx.z)*packet*p.photons]=t;
  }
  // Unconditional participation, including lanes past the last valid ray.
  for(int n=16;n;n>>=1) sum^=__shfl_xor_sync(0xffffffffu,sum,n);
  if((threadIdx.x&31)==0)
    atomicXor(reinterpret_cast<unsigned long long*>(digests)+idx,sum);
}
}
Store::Store(Parameters const& p,int packet,int batches,lattice_points::Set const* pattern)
  :packet_(packet),batches_(batches),photons_(p.photons),bins_(p.nbins) {
  if(packet<1 || packet>200 || batches<1 || batches>lattice_limits::max_packets || packet*batches>100000 ||
     ((p.side==0)!=bool(pattern)) ||
     (!pattern && photons_!=9600 && photons_!=9720 && photons_!=9576))
    throw std::runtime_error("Invalid GPU source size");
  try {
    if(pattern) {
      auto ref=irregular(p.seed,*pattern,p.kev,p.cdf,p.nbins);
      if(photons_!=ref.photons || p.rays!=ref.rays || bins_!=ref.nbins || p.energy!=ref.energy)
        throw std::runtime_error("Point source size mismatch");
      host_pattern_=pattern;
      if(auto n=angle_bins(*pattern)) {
        check(cudaMalloc(&angles_,sizeof(u32)*n));
        check(cudaMemset(angles_,0,sizeof(u32)*n));
      }
      check(cudaMalloc(&pattern_,sizeof(*pattern)));
      check(cudaMemcpy(pattern_,pattern,sizeof(*pattern),cudaMemcpyHostToDevice));
    }
    check(cudaMalloc(&p_,sizeof(p)));
    check(cudaMemcpy(p_,&p,sizeof(p),cudaMemcpyHostToDevice));
    const auto h=sizeof(u64)*packet*batches;
    check(cudaMalloc(&hash_,h));
    check(cudaMemset(hash_,0,h));
    if(bins_) {
      auto n=sizeof(u32)*bins_*batches;
      check(cudaMalloc(&spectrum_,n));
      check(cudaMemset(spectrum_,0,n));
    }
    check(cudaDeviceSynchronize());
  } catch(...) {
    cudaFree(angles_);cudaFree(pattern_);cudaFree(spectrum_);cudaFree(hash_);cudaFree(p_);
    throw;
  }
}
Store::~Store() noexcept {
  if(angles_) cudaFree(angles_);
  if(pattern_) cudaFree(pattern_);
  if(spectrum_) cudaFree(spectrum_);
  cudaFree(hash_);
  cudaFree(p_);
}
void Store::fill(celeritas::Primary* dst,celeritas::ParticleId id,celeritas::StreamId stream,int event) {
  if(!dst || !id || captured_ || event!=submitted_ || event>=batches_) throw std::runtime_error("GPU source order");
  auto s=celeritas::device().stream(stream).get();
  emit<<<dim3(8,packet_),256,0,s>>>(p_,dst,id,event,packet_,hash_,spectrum_,nullptr,pattern_,angles_);
  check(cudaGetLastError());
  if(audit_) {
    // Intentionally copy back the actual storage only in the separate
    // qualification series. Check all semantically meaningful fields.
    std::vector<celeritas::Primary> host(count());
    check(cudaMemcpyAsync(host.data(),dst,count()*sizeof(celeritas::Primary),cudaMemcpyDeviceToHost,s));
    check(cudaStreamSynchronize(s));
    const double mm=celeritas::units::millimeter.value();
    for(int i=0;i<count();++i) {
      auto const& t=host[count()-1-i];
      auto a=generate(*audit_,u32(event*count()+i),host_pattern_);
      if(t.particle_id!=id || t.event_id.get()!=0 || int(t.primary_id.get())!=count()-1-i ||
          int(t.unique_event_id.get())!=event || t.time!=0 || t.weight!=1 ||
          bits(t.energy.value())!=bits(a.kev*0.001) ||
          bits(t.position[0])!=bits(a.x*mm) || bits(t.position[1])!=bits(a.y*mm) ||
          bits(t.position[2])!=bits(a.z*mm) || bits(t.direction[0])!=bits(a.dx) ||
          bits(t.direction[1])!=bits(a.dy) || bits(t.direction[2])!=bits(a.dz))
        throw std::runtime_error("Incorrect Celeritas primary at "+std::to_string(event*count()+i));
      ++checked_;
    }
  }
  ++submitted_;
}
void Store::capture(celeritas::Primary* dst,celeritas::ParticleId particle,
                    celeritas::StreamId stream,int const* event,int planned,unsigned width) {
  if(width!=1 && width!=unsigned(planned)) throw std::runtime_error("Invalid CT pool width");
  if(!dst || !particle || !event || audit_ || captured_ || submitted_ || planned!=batches_)
    throw std::runtime_error("Invalid source capture");
  auto s=celeritas::device().stream(stream).get();
  cudaStreamCaptureStatus mode{};
  check(cudaStreamIsCapturing(s,&mode));
  if(mode!=cudaStreamCaptureStatusActive) throw std::runtime_error("Expected capture stream");
  emit<<<dim3(8,packet_,width),256,0,s>>>(p_,dst,particle,0,packet_,hash_,spectrum_,event,pattern_,angles_);
  check(cudaGetLastError());
  captured_=true;
}
void Store::complete(int events) {
  if(!captured_ || submitted_ || events<=0 || events>batches_)
    throw std::runtime_error("Invalid source completion");
  submitted_=events;
}
void Store::download(int events,u64* host,u32* histogram,u32* angles) {
  if(!host || events<=0 || events!=submitted_ || (bins_ && !histogram))
    throw std::runtime_error("GPU source prefix");
  check(cudaDeviceSynchronize());
  check(cudaMemcpy(host,hash_,sizeof(u64)*packet_*events,cudaMemcpyDeviceToHost));
  if(bins_) check(cudaMemcpy(histogram,spectrum_,sizeof(u32)*bins_*events,cudaMemcpyDeviceToHost));
  if(angles_ && angles)
    check(cudaMemcpy(angles,angles_,sizeof(u32)*angle_bins(*host_pattern_),cudaMemcpyDeviceToHost));
}
} // namespace lattice_source
