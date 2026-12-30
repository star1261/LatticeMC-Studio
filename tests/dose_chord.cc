// Same step geometry on host and GPU. Compile with -std=c++17 -Isrc.
#include "Score.hh"
#include "DoseGridIO.hh"
#include "CtGeometry.hh"
#include <cassert>
#include <iostream>
#include <sstream>
#include <vector>

using namespace studio;

DoseGrid box(GridShape s, double const* lo, double const* extent) {
    DoseGrid m;
    m.shape = s;
    for (int i=0;i<3;++i) {
        m.lo[i] = lo[i];
        m.hi[i] = lo[i] + extent[i];
        m.center[i] = lo[i] + s.half(i);
    }
    return m;
}

std::vector<double> deposit(GridShape const& ct, DoseGrid const& m,
                            double const* p, double const* q, bool neutral=false) {
    std::vector<double> result(m.shape.count()+1);
    DoseChord line(p,q,neutral,ct,m);
    double f, sum=0.;
    int index;
    while(line.next(index,f)) {
        assert(index>=0 && std::size_t(index)<result.size() && f>0 && f<=1.);
        result[index]+=f;
        sum+=f;
    }
    assert(std::abs(sum-1.)<1.e-12);
    return result;
}

void check_ct() {
    using json = nlohmann::json;
    json g = json::parse(R"({"kind":"ct-native","units":"mm","coord":"LPS","order":"xyz-z-fastest",
        "shape":[10,20,30],"spacing_mm":[0.1,0.2,0.3],"center_mm":[5,8,-2],
        "first_center_mm":[4.55,6.1,-6.35],"voxel_volume_mm3":0.006,
        "world_half_mm":[150.5,152,154.5],"source_square_half_mm":[75.5,79.5],
        "direction":{"tilted":false,"axis_vectors":[[1,0,0],[0,1,0],[0,0,1]],"dicom_iop":[1,0,0,0,1,0]}})");
    for (auto key: {"shape","spacing_mm","first_center_mm"})
        g["dose"][key]=g["material"][key]=g.at(key);
    g["material"]["repeat"]={1,1,1};
    assert(parse_ct_geometry(g).grid.count()==6000);
    auto reject = [](json const& fixture) {
        try {parse_ct_geometry(fixture); assert(false);}
        catch (std::runtime_error const&) {}
    };
    for (auto bad: {json(0),json(-1),json(1.5),json(true),json(1000001)}) {
        json j=g;
        j["material"]["shape"][1]=bad;
        reject(j);
        j=g;
        j["shape"][2]=bad;
        reject(j);
    }
    json wrong=g;
    wrong["material"]["shape"]={20,10,30};
    reject(wrong);
    wrong=g;
    wrong["voxel_volume_mm3"]=1.;
    reject(wrong);
    wrong=g;
    wrong["direction"]["tilted"]=true;
    reject(wrong);
}

int main() {
    check_ct();
    auto ct = GridShape::make(10,10,10,1.,1.,1.);
    double const lo[]={-2.,-1.,-1.}, extent[]={5.,2.,2.};
    auto m=box(GridShape::make(3,1,1,2.,2.,2.),lo,extent);
    double a[]={-5.,0.,0.}, b[]={5.,0.,0.};
    for (bool reverse : {false,true}) {
        auto data=deposit(ct,m,reverse?b:a,reverse?a:b);
        const double expected[]={.2,.2,.1,.5};
        for(int i=0;i<4;++i) assert(std::abs(data[i]-expected[i])<1.e-14);
    }
    double const c[]={-2.,0.,0.}, d[]={3.,0.,0.}, e[]={1.5,0.,0.};
    assert(deposit(ct,m,a,b,true)[3]==1.);
    assert(deposit(ct,m,a,c,true)[0]==1.);
    assert(deposit(ct,m,a,d,true)[3]==1.);
    assert(deposit(ct,m,a,e,true)[1]==1.);
    assert(deposit(ct,m,c,c)[0]==1.);
    double neg[]={-.5,-.5,-.5}, pos[]={.5,.5,.5}, size[]={1.,1.,1.};
    auto fine=box(GridShape::make(10,10,10,.1,.1,.1),neg,size);
    auto samples=deposit(ct,fine,neg,pos);
    for(int i=0;i<10;++i) assert(std::abs(samples[i*111]-.1)<1.e-13);
    assert(samples.back()==0.);
    double edge[]={-5.,-5.,-5.}, full[]={10.,10.,10.};
    auto aligned=box(ct,edge,full);
    // Identical native grid must assign all steps to the exact same indices.
    for(int i=0;i<2000;++i) {
        double p[3],q[3];
        for(int j=0;j<3;++j) {
            p[j]=5.*std::sin(i*1.3+j*17.);
            q[j]=5.*std::cos(i*.71+j*3.);
        }
        auto x=deposit(ct,aligned,p,q,i%3==0);
        Chord original(p,q,i%3==0,ct);
        Voxel v;
        double f;
        while (original.next(v,f)) x.at(v.index)-=f;
        for (double value:x) assert(std::abs(value)<1.e-13);
    }
    const char* json=R"({"schema":1,"coord":"LPS","units":"mm","order":"xyz-z-fastest",
        "shape":[3,1,1],"spacing_mm":[2,2,2],"bounds_rel_mm":[[-2,3],[-1,1],[-1,1]],
        "center_rel_mm":[1,0,0],"full":false,"native":false})";
    std::istringstream input(json);
    auto parsed=read_dose_grid(input,ct);
    assert(parsed.shape.same(m.shape));
    for(auto bad : {"-1","0","3.1","1000000000"}) {
        std::string value(json);
        value.replace(value.find("[3,1,1]")+1,1,bad);
        std::istringstream broken(value);
        try {read_dose_grid(broken,ct); assert(false);}
        catch(std::runtime_error const&) {}
    }
    std::cout<<"PASS independent whole/cropped grids, edge clipping, neutral points and native identity\n";
}
