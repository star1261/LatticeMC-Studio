// Group average over the exact reflections and X/Z exchange of this
// idealized source/phantom. Never replace or modify the unsymmetrized score.
#include "Symmetry.hh"
#include <cuda_runtime.h>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <vector>
#include <stdexcept>

namespace lattice_symmetry {
namespace {
void checked(cudaError_t status) {
  if(status!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}
__global__ void gather(double const* __restrict__ raw,double* __restrict__ out,
                       int h,int columns,int size) {
  int k=blockIdx.x*blockDim.x+threadIdx.x;
  if(k>=size) return;
  int j=k/columns;
  int r=k-j*columns;
  // Each row of the triangular ( |x|, |z| ) array has length a+1.
  int a=int((sqrt(1.+8.*r)-1.)*.5);
  int b=r-a*(a+1)/2;
  int n=h*2;
  double sum=0;
#pragma unroll
  for(int q=0;q<8;++q) {
    int x=(q&1)?h+a:h-1-a;
    int y=(q&2)?h+j:h-1-j;
    int z=(q&4)?h+b:h-1-b;
    sum+=raw[(x*n+y)*n+z];
    if(a!=b) sum+=raw[(z*n+y)*n+x];
  }
  out[k]=sum*(a==b ? .125 : .0625);
}
}
void project(double const* device_energy,int bins) {
  if(!device_energy || (bins!=120 && bins!=300))
    throw std::runtime_error("Unexpected water volume for symmetry projection");
  int n=count(bins),h=bins/2;
  std::vector<double> packed(n);
  double* out=nullptr;
  checked(cudaDeviceSynchronize());
  checked(cudaMalloc(&out,n*sizeof(double)));
  cudaEvent_t begin,end;
  checked(cudaEventCreate(&begin));
  checked(cudaEventCreate(&end));
  checked(cudaEventRecord(begin));
  gather<<<(n+255)/256,256>>>(device_energy,out,h,h*(h+1)/2,n);
  checked(cudaGetLastError());
  checked(cudaEventRecord(end));
  checked(cudaMemcpy(packed.data(),out,n*sizeof(double),cudaMemcpyDeviceToHost));
  float ms=0.;
  checked(cudaEventElapsedTime(&ms,begin,end));
  checked(cudaEventDestroy(begin));
  checked(cudaEventDestroy(end));
  checked(cudaFree(out));
  std::ofstream f("symmetric.f64",std::ios::binary);
  f.write(reinterpret_cast<char const*>(packed.data()),n*sizeof(double));
  f.close();
  if(!f) throw std::runtime_error("Symmetry output failed");
  std::cout<<"symmetry_cells="<<n<<" kernel_ms="<<std::setprecision(9)<<ms<<std::endl;
}
}
