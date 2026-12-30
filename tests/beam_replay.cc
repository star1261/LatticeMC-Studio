// Replay primary records only. No Geant4, dose transport, CUDA or GPU.
#include "CounterSource.hh"
#include "Spectrum.hh"
#include <iostream>
#include <vector>
int main(int argc,char** argv) {
    using namespace lattice_source;
    if(argc!=7) return 2;
    auto pattern=lattice_points::parse("centers.txt",std::stoi(argv[1]));
    for(int i=0;i<3;++i)pattern.limit[i]=std::stod(argv[2+i]);
    pattern.sx=pattern.limit[0]+75.;
    pattern.sy=pattern.limit[1]+75.;
    pattern.sz=pattern.limit[2]+75.;
    lattice_points::load_apertures(pattern,"apertures.txt");
    Spectrum spectrum;
    if(std::ifstream("spectrum.csv"))spectrum.load("spectrum.csv",1);
    auto p=irregular(std::stoul(argv[5]),pattern,spectrum.energies(),spectrum.cumulative(),spectrum.size());
    const int packets=std::stoi(argv[6]);
    if(packets<1||packets>100000) return 3;
    std::vector<u32> bins(angle_bins(pattern));
    for(int i=0;i<packets;++i){
        u64 digest=0;
        for(int j=0;j<p.photons;++j){
            const u32 ordinal=i*p.photons+j;
            int bin=-1;
            auto r=generate(p,ordinal,&pattern,&bin);
            digest^=fingerprint(r,ordinal);
            ++bins.at(bin);
        }
        std::cout<<digest<<'\n';
    }
    std::cout<<"counts";
    for(auto n:bins)std::cout<<' '<<n;
    std::cout<<'\n';
}
