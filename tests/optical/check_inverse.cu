// Boundary-focused differential test with the exact grouped CUDA recurrence.
#include <cuda_runtime.h>
#include <cmath>
#include <cstdio>
#include "UrbanLoss.hh"
#include "PoissonInverse.cuh"
namespace {
using U64=unsigned long long;
constexpr unsigned N=1u<<24;
using namespace lattice_urban;
struct Stats { U64 total,taken,fallback,mismatch; };
struct Draw {
    double u; unsigned used=0; bool accepted=false;
    __device__ int direct_count(double mu,double value,double base) {
        int k=inverse_count::certified(mu,value,base);
        accepted=k>=0;
        return k;
    }
    __host__ __device__ double operator()(){++used;return u;}
};
__device__ U64 mix(U64 x) {
    x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;
    x^=x>>27;x*=0x94d049bb133111ebULL;
    return x^(x>>31);
}
__device__ void values(unsigned i,int kind,double& m,double& u) {
    U64 code=mix(U64(i)+14342012189ULL);
    m=double(code>>11)*0x1p-50;
    u=double(mix(code)>>11)*0x1p-53;
    if (kind==1) {
        double t=exp(-m),cdf=t;
        for (int j=0;j<int((i>>2)%34);++j) {t*=urban_div_pair_rn(m,j);cdf+=t;}
        if (cdf>=0. && cdf<=1.) {
            switch (i&3u) {
              case 0:u=cdf;break;
              case 1:u=nextafter(cdf,0.);break;
              case 2:u=nextafter(cdf,1.);break;
              default:u=fmax(0.,fmin(1.,cdf+(u-.5)*0x1p-18));break;
            }
        }
    } else if (kind==2) {
        // All mean and uniform bin edges, both adjacent representable values,
        // subnormal means, q=0, q=1 and the unsupported high-mean path.
        m=double((i>>10)%129)*0x1p-4;
        u=double(i&1023u)*0x1p-10;
        unsigned t=i/(129*1024);
        if ((t%3)!=0) m=nextafter(m,t%3==1?0.:10.);
        if (((t/3)%3)!=0) u=nextafter(u,(t/3)%3==1?0.:1.);
        if ((t%9)==0) m=__longlong_as_double((code>>12)&((1ULL<<52)-1));
        if ((t%11)==0) u=1.;
        if ((t%13)==0) m=8.+m*.99;
    } else if (kind==3) {
        // High-count concentration typical of the continuous-ion channel.
        m=8.*(40.+m*91.)/(48.+m*91.);
    }
}
__global__ void verify(Stats* all,int kind) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    double m,u; values(i,kind,m,u);
    Draw a{u},b{u};
    unsigned f=0,ff=0;
    int x=poisson<true>(m,a,f);
    int y=poisson<true,true>(m,b,ff);
    unsigned match=__syncthreads_count((x!=y)||(f!=ff)||a.used!=1||b.used!=1);
    unsigned hit=__syncthreads_count(b.accepted);
    if(!threadIdx.x){
        auto& z=all[kind];
        atomicAdd(&z.mismatch,U64(match));atomicAdd(&z.total,U64(blockDim.x));
        atomicAdd(&z.taken,U64(hit));atomicAdd(&z.fallback,U64(blockDim.x-hit));
    }
}
template<bool New>
__global__ void speed(unsigned* out,int kind) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    double m,u; values(i,kind,m,u);
    unsigned status=0;
    Draw a{u};
    int k=poisson<true,New>(m,a,status);
    out[i]=unsigned(k)|(status<<8);
}
void check(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
}
int main() {
    inverse_count::upload();
    Stats h[4]{},*s=nullptr;
    check(cudaMalloc(&s,sizeof(h)));check(cudaMemset(s,0,sizeof(h)));
    for(int k=0;k<4;++k) verify<<<N/256,256>>>(s,k);
    check(cudaGetLastError());check(cudaMemcpy(h,s,sizeof(h),cudaMemcpyDeviceToHost));
    check(cudaFree(s));
    for(int k=0;k<4;++k) {
        auto z=h[k];
        printf("mode %d checked %llu inverse %llu fallback %llu mismatches %llu\n",
               k,z.total,z.taken,z.fallback,z.mismatch);
        if(z.mismatch||z.total!=N||z.taken+z.fallback!=N||!z.taken||!z.fallback)return 3;
    }
    unsigned* out{};check(cudaMalloc(&out,sizeof(unsigned)*N));
    cudaEvent_t a,b;check(cudaEventCreate(&a));check(cudaEventCreate(&b));
    for(int t: {0,3}) {
        for(int j=0;j<8;++j) {
            bool new_method=(j%4==1||j%4==2);
            check(cudaEventRecord(a));
            if (new_method) speed<true><<<N/256,256>>>(out,t);
            else speed<false><<<N/256,256>>>(out,t);
            check(cudaEventRecord(b));check(cudaEventSynchronize(b));
            float ms;check(cudaEventElapsedTime(&ms,a,b));
            printf("cost %d new %d %.6f ms\n",t,int(new_method),ms);
        }
    }
    check(cudaFree(out));check(cudaEventDestroy(a));check(cudaEventDestroy(b));
}
