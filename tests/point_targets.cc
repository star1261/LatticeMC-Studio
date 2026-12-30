// Run only from an empty temporary directory. Exercises the shared CPU/GPU
// midpoint layout and the host event accumulator without a transport run.
#include "HostSites.hh"
#include <cassert>
#include <filesystem>
#include <iostream>
#include <sstream>

namespace {
void owners(std::string const& data) {
    std::ofstream out("point-targets.txt");
    out << data;
    out.close();
    assert(out.good());
}
std::string line(std::string const& file, int n) {
    std::ifstream in(file);
    std::string text;
    while(n-- > 0) if(!std::getline(in,text)) return "";
    return text;
}
}

int main() {
    namespace ls=lattice_sites;
    if(!std::filesystem::is_empty("."))
        throw std::runtime_error("Use an empty temporary directory");
    Lattice spec{0,26.,10.,10.,0};
    auto shape=studio::GridShape::make(121,41,41,1.,1.,1.);
    lattice_points::Set p{};
    p.size=4;
    for(int i=0;i<p.size;++i) p.p[i]={-45.+30.*i,0.,0.};
    auto edges=[&] {
        auto layout=ls::shells(shape,spec,p);
        return ls::append_midpoints(layout,p,shape);
    };
    unsetenv("LAB_POINT_TARGETS");
    assert(edges().size()==3);
    setenv("LAB_POINT_TARGETS","1",1);
    owners("0\n0\n1\n1\n");
    auto e=edges();
    assert(e.size()==2 && e[0].a==1 && e[0].b==2 && e[1].a==3 && e[1].b==4);
    for(auto text:{"0 0 1","0 -1 1 2","0 0 1 1 2","0 0 1 1 garbage"}) {
        owners(text);
        bool failed=false;
        try { edges(); } catch(std::runtime_error const&) { failed=true; }
        assert(failed);
    }
    owners("0 1 2 3");
    assert(edges().empty());
    {
        ls::HostSites sites(shape,spec,100,0,-1,&p,0);
        sites.write(100);
        assert(line("midpoint-control.csv",2)=="0,2,2,0,0,0");
        assert(line("midpoint-blocks.csv",2).empty());
    }
    // GTV A flanks GTV B. Its unique geometric midpoint is also B's
    // central core. Each must receive the sample without sharing a sum.
    p.size=3;
    for(int i=0;i<p.size;++i) p.p[i]={-30.+30.*i,0.,0.};
    owners("0 1 0");
    e=edges();
    assert(e.size()==1 && e[0].a==1 && e[0].b==3 && e[0].mutual);
    ls::HostSites sites(shape,spec,100,0,-1,&p,0);
    const int voxel=(60*41+20)*41+20;
    for(int i=0;i<100;++i) sites.add(i,Voxel{voxel,1},.25);
    sites.write(100);
    assert(line("midpoint-blocks.csv",3)=="2,1,1,3,1,515,25,0");
    assert(line("site-blocks.csv",12)=="2,2,1,515,25,0");
    std::cout<<"Target membership, singleton and shared core handling passed\n";
}
