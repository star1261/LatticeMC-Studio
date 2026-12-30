#pragma once
// A certified inverse of the *existing binary64 recurrence*.
// The byte table only suggests a bracket. It never decides a reaction.
#include <cuda_runtime.h>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace inverse_count {
constexpr unsigned nf=128,nu=1024,nk=40;
struct SumRow {double g[nk];};
static __device__ SumRow series[nf];
static __device__ unsigned char guess[nf][nu];

inline void upload() {
    std::vector<SumRow> table(nf);
    std::vector<unsigned char> seed(nf*nu);
    for (unsigned i=0;i<nf;++i) {
        double x=(double(i)+.5)/16.;
        // G_j(x) = sum_{l=0}^j x^l/l!, including G_{j<0}=0.
        auto& row=table[i];
        for (unsigned r=0;r<5;++r) row.g[r]=0.;
        double term=1.,s=0.;
        for (unsigned k=0;k<nk-5;++k) {
            if (k) term*=x/k;
            s+=term;
            row.g[5+k]=s;
        }
        // A poor initial guess can only activate the original recurrence.
        unsigned k=0;
        for (unsigned b=0;b<nu;++b) {
            while (k<32 && row.g[5+k]*std::exp(-x)<=(double(b)+.5)/nu) ++k;
            seed[i*nu+b]=static_cast<unsigned char>(k);
        }
    }
    if (cudaMemcpyToSymbol(series,table.data(),sizeof(series))!=cudaSuccess ||
        cudaMemcpyToSymbol(guess,seed.data(),sizeof(guess))!=cudaSuccess)
        throw std::runtime_error("Poisson inverse upload failed");
}

__device__ __forceinline__ double eval(double a,double b,double c,double d,
                                       double h,double h2,double h3,double base) {
    return __dmul_rn(base,__fma_rn(h3,d,__fma_rn(h2,c,__fma_rn(h,b,a))));
}

// -1 means a close boundary, unsupported input, or an inaccurate seed.
// exp(-mu) is *the actual rounded value* used by the original sampler.
__device__ __forceinline__ int certified(double mu,double u,double base) {
    if (!(mu>=0. && mu<8. && u>=0. && u<1. && base>=0x1p-16 && base<=1.)) return -1;
    unsigned bin=static_cast<unsigned>(mu*16.);
    unsigned col=static_cast<unsigned>(u*nu);
    int k=guess[bin][col];
    double h=mu-(double(bin)+.5)*0x1p-4;
    double h2=h*h*.5,h3=h2*h*(1./3.);
    // j=k-2,...,k+1. The fourth-order remainder relative to G_j at
    // this knot is <= exp(1/32)*(1/32)^4/24 < 4.11e-8.
    // The monotone recurrence and the table (<=34 positive terms) each
    // contribute < 1e-12 in this normalization. Reserve >2x the total.
    double const* s=series[bin].g+k;
    double v0=s[0],v1=s[1],v2=s[2],v3=s[3],v4=s[4],v5=s[5],v6=s[6];
    double err=__fma_rn(0x1p-23,base*v6,0x1p-40);
    double lo=u-err,hi=u+err;
    double l=eval(v4,v3,v2,v1,h,h2,h3,base);
    double r=eval(v5,v4,v3,v2,h,h2,h3,base);
    if (r>hi && (k==0 || l<lo)) return k;
    double left=eval(v3,v2,v1,v0,h,h2,h3,base);
    double right=eval(v6,v5,v4,v3,h,h2,h3,base);
    if (k>0 && l>hi && (k==1 || left<lo)) return k-1;
    if (r<lo && right>hi) return k+1;
    return -1;
}
} // namespace inverse_count
