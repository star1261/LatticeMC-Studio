// Independent primary stream replay: compare every field, before transport.
// nvcc -std=c++17 --fmad=false -Isrc tests/beam_device.cu -o beam_device
#include "CounterSource.hh"
#include <cuda_runtime.h>
#include <array>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <vector>

namespace {
using namespace lattice_source;
void check(cudaError_t err) {
    if (err!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(err));
}
__global__ void draw(Parameters p,lattice_points::Set const* s,Ray* rays,int* bins,int n,u32 offset) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n) {
        int bin=-1;
        rays[i]=generate(p,offset+i,s,&bin);
        bins[i]=bin;
    }
}
void run(char const* name, Parameters p,lattice_points::Set const& s,u32 offset) {
    constexpr int count=960000;
    constexpr int size=32768;
    std::vector<Ray> rays(size);
    std::vector<int> bins(size);
    int* angles{};
    check(cudaMalloc(&angles,size*sizeof(int)));
    Ray* out{};
    lattice_points::Set* device{};
    check(cudaMalloc(&out,size*sizeof(Ray)));
    check(cudaMalloc(&device,sizeof(s)));
    check(cudaMemcpy(device,&s,sizeof(s),cudaMemcpyHostToDevice));
    for (int b=0;b<count;b+=size) {
        int n=std::min(count-b,size);
        draw<<<(n+255)/256,256>>>(p,device,out,angles,n,b+offset);
        check(cudaGetLastError());
        check(cudaMemcpy(rays.data(),out,n*sizeof(Ray),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(bins.data(),angles,n*sizeof(int),cudaMemcpyDeviceToHost));
        for (int i=0;i<n;++i) {
            int bin=-1;
            auto a=generate(p,b+offset+i,&s,&bin);
            auto const& r=rays[i];
            if (bits(a.x)!=bits(r.x) || bits(a.y)!=bits(r.y) || bits(a.z)!=bits(r.z)
                || bits(a.dx)!=bits(r.dx) || bits(a.dy)!=bits(r.dy) || bits(a.dz)!=bits(r.dz)
                || a.kev!=r.kev || a.bin!=r.bin || bins[i]!=bin) {
                std::cerr<<name<<" ray "<<b+offset+i<<"\n";
                throw std::runtime_error("CPU/GPU source mismatch");
            }
        }
    }
    check(cudaFree(angles));
    check(cudaFree(out));
    check(cudaFree(device));
    std::cout<<"PASS "<<name<<" rays="<<count<<" offset="<<offset<<"\n";
}
}
int main() {
    using namespace lattice_source;
    lattice_points::Set s{};
    s.size=2;
    s.p[0]={-4.,-6.33,9.6};
    s.p[1]={41.13,9.,-7.};
    s.sx=200.; s.sy=214.5; s.sz=226.;
    u32 energies[]={25,500,2000,6000,10000};
    u32 cdf[]={1,6,19,21,25};
    auto p=irregular(10385241,s,energies,cdf,5);
    run("original",p,s,0);
    auto load=[&](char const* table){
        std::ofstream("source.txt")<<table;
        lattice_points::load_apertures(s,"source.txt");
    };
    load("8 6 1\n12 16 1\n0 0 0\n");
    run("linked-preset",p,s,175);
    load("8 6.5 1\n12 16 3\n1 720 -13.63\n");
    run("arc-720",p,s,1234567890u);
    load("8 6.5 1\n12 16 3\n2 4 0\n0 1 0 1\n0 -1 0 2\n1 2 3 5\n-4.7 3 23.56 9\n");
    run("weighted-vectors",p,s,4200100000u);
    load("8 6.5 1\n12 16 3\n3 3 0\n0 7.5 360 -48 48 3\n1 170 -240 0 0 5\n2 -20 71.5 -90 42 7\n");
    run("continuous-multi-arc",p,s,4200100000u);
    load("8 6.5 1\n12 16 1\n3 1 0\n0 0 360 -90 90 1\n");
    run("full-solid-angle",p,s,0);
    load("8 6.5 1\n12 16 3\n4 3 0\n0 0 60 0 0 1 30 0\n0 120 60 0 0 3 30 0\n1 15 -360 -45 45 4 -40 73\n");
    run("tilted-weighted",p,s,1234567890u);
}
