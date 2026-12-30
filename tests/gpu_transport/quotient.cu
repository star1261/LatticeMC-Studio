// CUDA-only test. No particle data, profiler or application record is required.
// Compile with --fmad=false, matching the Urban fluctuation translation unit.
#include <cuda_runtime.h>
#include <cmath>
#include <cstdio>
#include "UrbanLoss.hh"

namespace {
using U64=unsigned long long;
using namespace lattice_urban;
constexpr unsigned width=1u<<19;
constexpr unsigned count=96u*width;
constexpr unsigned cdf_count=1u<<21;
struct Stats { unsigned bad,visited,bad_cdf,visited_cdf; };

__device__ U64 mix(U64 x) {
    x^=x>>30; x*=0xbf58476d1ce4e5b9ULL;
    x^=x>>27; x*=0x94d049bb133111ebULL;
    return x^(x>>31);
}

// For each denominator, test consecutive significands adjacent to powers of
// two, values across the whole proof range, ordinary means, and the fallback.
__device__ double test_mean(unsigned k,unsigned j) {
    constexpr U64 low=(1023ULL-500)<<52, high=(1023ULL+4)<<52;
    constexpr U64 fraction=(1ULL<<52)-1;
    U64 a=mix(U64(k)+width*j+7);
    U64 bits=a&fraction;
    switch(k>>16) {
        case 0:return __longlong_as_double(low+int(k)-32768);
        case 1:return __longlong_as_double(high+int(k&65535)-32768);
        case 2:return __longlong_as_double(U64(k&65535)); // includes zero
        case 3:return __longlong_as_double((1ULL<<52)+int(k&65535)-32768);
        case 4:return __longlong_as_double((U64(523+(a>>52)%504)<<52)+bits);
        case 5:return __longlong_as_double((U64(1+(a>>52)%522)<<52)+bits);
        case 6:return __longlong_as_double((U64(1023+(k>>11)%4)<<52)+(k&2047));
        default:return double(a>>11)*0x1p-50;
    }
}
__global__ void quotients(Stats* result) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    unsigned j=i/width;
    double x=test_mean(i%width,j);
    double native=__ddiv_rn(x,double(j+1));
    double candidate=urban_div_pair_rn(x,int(j));
    if (__double_as_longlong(native)!=__double_as_longlong(candidate)) atomicAdd(&result->bad,1u);
    if (!threadIdx.x) atomicAdd(&result->visited,blockDim.x);
}

struct Draw {
    double u;
    unsigned calls{};
    __host__ __device__ double operator()() { ++calls; return u; }
};
__global__ void cdf(Stats* result) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    U64 code=mix(i+773ULL);
    double mu=double(code>>11)*0x1p-49;
    double u=double(mix(code)>>11)*0x1p-53;
    // The selection uses a strict CDF > uniform test. Exercise equal and
    // adjacent binary64 values at the native CDF boundaries explicitly.
    if(i&3u) {
        double pr=exp(-mu),c=pr;
        for(unsigned j=0;j<(i>>2)%33;++j) { pr*=__ddiv_rn(mu,double(j+1));c+=pr; }
        if(c>0. && c<1.) u=(i&3u)==1 ? c : nextafter(c,(i&3u)==2 ? 0. : 1.);
    }
    unsigned f1=0,f2=0;
    Draw a{u},b{u};
    auto left=poisson<false>(mu,a,f1);
    auto right=poisson<true>(mu,b,f2);
    if (left!=right || a.calls!=1 || b.calls!=1 || f1!=f2) atomicAdd(&result->bad_cdf,1u);
    if (!threadIdx.x) atomicAdd(&result->visited_cdf,blockDim.x);
}
}
int main() {
    Stats h{},*p=nullptr;
    if(cudaMalloc(&p,sizeof(h))!=cudaSuccess || cudaMemset(p,0,sizeof(h))!=cudaSuccess) return 2;
    quotients<<<count/256,256>>>(p);
    if(cudaGetLastError()!=cudaSuccess) return 3;
    cdf<<<cdf_count/256,256>>>(p);
    if(cudaGetLastError()!=cudaSuccess || cudaMemcpy(&h,p,sizeof(h),cudaMemcpyDeviceToHost)!=cudaSuccess) return 4;
    if(cudaFree(p)!=cudaSuccess) return 5;
    std::printf("quotients=%u errors=%u cdf=%u errors=%u\n",h.visited,h.bad,h.visited_cdf,h.bad_cdf);
    return h.visited==count && h.visited_cdf==cdf_count && !h.bad && !h.bad_cdf ? 0 : 1;
}
