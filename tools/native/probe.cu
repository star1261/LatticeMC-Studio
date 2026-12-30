// Portable release dispatch probe. Deliberately independent of transport data.
#include <cuda_runtime.h>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <cstdint>
__global__ void check_kernel(double *out) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
  double x=double(i)+0.25;
  out[i] = x*x+2.0*x+1.0;
}
static int failed(cudaError_t err,int step) {
  std::fprintf(stderr,"cuda_probe_step_%d: %s\n",step,cudaGetErrorName(err));
  return step;
}
#define TEST(CALL) do {cudaError_t err=(CALL); if(err!=cudaSuccess)return failed(err,__LINE__);}while(0)
int main(int argc,char **argv){
  if(argc!=1)return 7;
  int n=0; TEST(cudaGetDeviceCount(&n));
  if(n!=1)return 8;
  TEST(cudaSetDevice(0));
  int dev=-1;TEST(cudaGetDevice(&dev));if(dev!=0)return 9;
  cudaDeviceProp p{}; TEST(cudaGetDeviceProperties(&p,dev));
  int arch=p.major*10+p.minor;
  if(arch!=75&&arch!=86&&arch!=89&&arch!=120)return 10;
  double *d=nullptr; double out[512];
  TEST(cudaMalloc(&d,sizeof(out)));
  check_kernel<<<2,256>>>(d);
  TEST(cudaGetLastError());TEST(cudaDeviceSynchronize());
  TEST(cudaMemcpy(out,d,sizeof(out),cudaMemcpyDeviceToHost));TEST(cudaFree(d));
  for(unsigned i=0;i<512;i++){double x=double(i)+1.25;if(out[i]!=x*x)return 11;}
  int ver=0,driver=0;size_t free=0,total=0;
  TEST(cudaRuntimeGetVersion(&ver));TEST(cudaDriverGetVersion(&driver));
  TEST(cudaMemGetInfo(&free,&total));
  std::printf("%d %d %d %zu %zu %d ",arch,ver,driver,free,total,p.multiProcessorCount);
  for(unsigned i=0;i<16;i++)std::printf("%02x",unsigned(static_cast<unsigned char>(p.uuid.bytes[i])));
  std::puts("");
  return 0;
}
