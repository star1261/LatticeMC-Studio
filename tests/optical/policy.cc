// Standalone host oracle for native face counting and threshold selection.
// c++ -std=c++17 -O2 -I src tests/optical/policy.cc -o .../policy
#include "OpticalPolicy.hh"
#include <cassert>
#include <iostream>
#include <random>
#include <vector>
#ifdef NDEBUG
#error Assertions are required for this test
#endif
int main() {
    using lattice_gamma::OpticalPolicy;
    using studio::GridShape;
    auto invalid=OpticalPolicy::classify(GridShape{0,0,0},nullptr,12);
    assert(!invalid.integral() && !invalid.adjacent && !invalid.mixed);
    assert(OpticalPolicy::supports_pitch(GridShape{1,1,1,.1,2.25,3.}));
    assert(!OpticalPolicy::supports_pitch(GridShape{1,1,1,6.,8.,10.}));
    for(double d : {0.,std::nextafter(3.,4.),-1.}) {
        assert(!OpticalPolicy::supports_pitch(GridShape{1,1,1,d,2.,3.}));
        assert(!OpticalPolicy::supports_pitch(GridShape{1,1,1,1.,d,3.}));
        assert(!OpticalPolicy::supports_pitch(GridShape{1,1,1,1.,1.,d}));
    }
    for (int n: {16,17,18}) {
        auto g=GridShape{1,1,n};
        std::vector<unsigned char> labels(g.count(),101);
        labels.back()=255;
        auto p=OpticalPolicy::classify(g,labels.data(),labels.size());
        assert(p.adjacent==std::uint64_t(n-1) && p.mixed==1);
        assert(p.integral()==(n<=17));
    }
    std::mt19937 rng{290802021};
    int tested=0;
    for (int nx: {1,2,3,19}) for (int ny: {1,2,12}) for (int nz: {1,2,17,33}) {
        GridShape g{nx,ny,nz};
        for(int nclass: {1,2,5,35,256}) {
            std::vector<unsigned char> labels(g.count());
            for(auto& m:labels) m=static_cast<unsigned char>(rng()%nclass);
            auto v=[&](int i,int j,int k) { return labels.at((i*ny+j)*nz+k); };
            int count=0,different=0;
            for(int i=0;i<nx;++i) for(int j=0;j<ny;++j) for(int k=0;k<nz;++k) {
                auto m=v(i,j,k);
                if(i){++count;different+=(m!=v(i-1,j,k));}
                if(j){++count;different+=(m!=v(i,j-1,k));}
                if(k){++count;different+=(m!=v(i,j,k-1));}
            }
            auto p=OpticalPolicy::classify(g,labels.data(),labels.size());
            assert(p.adjacent==std::uint64_t(count) && p.mixed==std::uint64_t(different));
            assert(p.integral()==(count>0 && 16*different>=count));
            bool rejected=false;
            try { (void)OpticalPolicy::classify(g,labels.data(),labels.size()-1); }
            catch(std::runtime_error const&) { rejected=true; }
            assert(rejected);
            ++tested;
        }
    }
    std::cout<<tested<<" layouts plus threshold cases passed\n";
}
