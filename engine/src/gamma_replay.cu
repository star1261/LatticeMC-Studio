#include "GeneralGamma.hh"
#include "Compton.hh"
#include "Conversion.hh"
#include <cuda_runtime.h>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace lattice_gamma {
namespace {
void require_cuda(cudaError_t status) {
  if (status!=cudaSuccess)
    throw std::runtime_error(std::string("GPU replay: ")+cudaGetErrorString(status));
}
template<class T>
struct DeviceBuffer {
  static_assert(std::is_trivially_copyable<T>::value,"GPU replay requires flat records");
  T* p{};
  explicit DeviceBuffer(unsigned n) { require_cuda(cudaMalloc(&p,sizeof(T)*n)); }
  ~DeviceBuffer() { cudaFree(p); }
  DeviceBuffer(DeviceBuffer const&)=delete;
  DeviceBuffer& operator=(DeviceBuffer const&)=delete;
};
__global__ void replay(Tables const* t,Trial const* x,unsigned n,Value* y) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
  if (i<n) y[i]=evaluate(*t,x[i]);
}
struct Tape {
  double const* variates;
  unsigned used;
  unsigned limit=lattice_kn::words;
  __host__ __device__ double operator()() {
    unsigned at=used++;
    return at<limit ? variates[at] : .5;
  }
};
__global__ void kn_test(lattice_kn::Params p,lattice_kn::Case const* cases,unsigned n,
                        lattice_kn::Answer* out) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
  if (i>=n) return;
  Tape next{cases[i].tape,0};
  out[i].output=lattice_kn::sample(p,cases[i].incident,next);
  out[i].used=next.used;
}
__global__ void pair_test(lattice_conv::Data const* p,lattice_conv::Sample const* cases,
                          unsigned n,lattice_conv::Reply* out) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
  if (i>=n) return;
  Tape next{cases[i].tape,0,lattice_conv::words};
  out[i].out=lattice_conv::convert(*p,cases[i].input,next);
  out[i].used=next.used;
}
}

void check_cuda(Tables const& tables,Trial const* in,unsigned n,Value* out) {
  if (!in || !out || !n || tables.count!=studio::media_count())
    throw std::runtime_error("Invalid photon replay arguments");
  for (unsigned i=0;i<n;++i)
    if (in[i].medium>=tables.count || !Tables::inside(in[i].mev))
      throw std::runtime_error("Photon replay case outside active tables");
  // Both this diagnostic and the transport kernels take pointers to
  // global-memory tables. Never embed per-atom vectors in a kernel argument.
  DeviceBuffer<Tables> t(1);
  DeviceBuffer<Trial> x(n);
  DeviceBuffer<Value> y(n);
  require_cuda(cudaMemcpy(t.p,&tables,sizeof(Tables),cudaMemcpyHostToDevice));
  require_cuda(cudaMemcpy(x.p,in,sizeof(Trial)*n,cudaMemcpyHostToDevice));
  replay<<<(n+127)/128,128>>>(t.p,x.p,n,y.p);
  require_cuda(cudaGetLastError());
  require_cuda(cudaMemcpy(out,y.p,sizeof(Value)*n,cudaMemcpyDeviceToHost));
}
}

void lattice_kn::replay(Params p,Case const* in,Answer* out,unsigned n) {
  using namespace lattice_gamma;
  DeviceBuffer<Case> x(n);
  DeviceBuffer<Answer> y(n);
  require_cuda(cudaMemcpy(x.p,in,sizeof(Case)*n,cudaMemcpyHostToDevice));
  kn_test<<<(n+127)/128,128>>>(p,x.p,n,y.p);
  require_cuda(cudaGetLastError());
  require_cuda(cudaMemcpy(out,y.p,sizeof(Answer)*n,cudaMemcpyDeviceToHost));
}

void lattice_conv::replay(Data const& data,Sample const* in,Reply* out,unsigned n) {
  using namespace lattice_gamma;
  if (!in || !out || !n || data.count!=studio::media_count())
    throw std::runtime_error("Invalid conversion replay arguments");
  for (unsigned i=0;i<n;++i)
    if (in[i].input.medium>=data.count)
      throw std::runtime_error("Conversion replay case outside active materials");
  DeviceBuffer<Data> p(1);
  DeviceBuffer<Sample> x(n);
  DeviceBuffer<Reply> y(n);
  require_cuda(cudaMemcpy(p.p,&data,sizeof(data),cudaMemcpyHostToDevice));
  require_cuda(cudaMemcpy(x.p,in,sizeof(Sample)*n,cudaMemcpyHostToDevice));
  pair_test<<<(n+127)/128,128>>>(p.p,x.p,n,y.p);
  require_cuda(cudaGetLastError());
  require_cuda(cudaMemcpy(out,y.p,sizeof(Reply)*n,cudaMemcpyDeviceToHost));
}
