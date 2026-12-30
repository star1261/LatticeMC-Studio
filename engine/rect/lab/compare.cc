// Independent host comparison of ORANGE and Geant4 solids. No physics setup.
#include "corecel/data/StateDataStore.hh"
#include "corecel/sys/Device.hh"
#include "geocel/VolumeParams.hh"
#include "geocel/inp/Model.hh"
#include "orange/OrangeParams.hh"
#include "orange/OrangeTrackView.hh"
#include "G4Box.hh"
#include "G4SystemOfUnits.hh"
#include "box_safety.hh"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>

namespace {
using namespace celeritas;
using Json=nlohmann::json;
constexpr double tol=1.e-9; // cm
constexpr Real3 ex{1.,0.,0.};
constexpr VolumeId air{0}; // only the external World in this fixture

void require(bool ok,char const* msg) {
    if (!ok) throw std::runtime_error(msg);
}

std::shared_ptr<VolumeParams> model() {
    inp::Volumes v;
    char const* names[]={"World","AirInsert","Water","LungInsert","SoftInsert","BoneInsert"};
    v.world=air;
    v.volumes.resize(6);
    v.volume_instances.resize(6);
    for (unsigned i=0;i<6;++i) {
        auto& vol=v.volumes[i];
        vol.label=Label{names[i]};
        vol.material=GeoMatId{i?i-1:0};
        auto& vi=v.volume_instances[i];
        vi.label=vol.label;
        vi.volume=VolumeId{i};
        if (i) v.volumes[i==2?0:2].children.push_back(VolumeInstanceId{i});
    }
    return std::make_shared<VolumeParams>(v);
}

G4ThreeVector g4point(Real3 p) {return {p[0]*cm,p[1]*cm,p[2]*cm};}

// Use Geant4 itself for both the isotropic lower bound and directional steps.
struct Boxes {
    G4Box world{"World",30*cm,30*cm,30*cm};
    G4Box ct{"CT",15*cm,15*cm,15*cm};
    double scalar(Real3 p) const {
        auto v=g4point(p);
        return std::min(world.DistanceToOut(v),ct.DistanceToIn(v))/cm;
    }
    double ray(Real3 p, Real3 d) const {
        auto v=g4point(p);
        G4ThreeVector u{d[0],d[1],d[2]};
        return std::min(world.DistanceToOut(v,u),ct.DistanceToIn(v,u))/cm;
    }
};

struct Stats {
    int points{}, zero{}, low{}, below_g4{}, above_g4{};
    double worst_low{}, worst_above_g4{}, worst_below_g4{}, adapter_error{};
    Json examples=Json::array();
    void sample(OrangeTrackView& t,Boxes const& boxes,bool example=false) {
        require(!t.failed() && !t.is_outside() && !t.is_on_boundary()
                && t.volume_id()==air && t.volume_instance_id()==VolumeInstanceId{0},
                "external air lookup failed");
        auto p=t.pos();
        double m=0.,d2=0.;
        for (int i=0;i<3;++i) {
            double a=std::abs(p[i]);
            m=std::max(m,a);
            double gap=std::max(0.,a-15.);
            d2+=gap*gap;
        }
        double truth=std::min(30.-m,std::sqrt(d2));
        double g=boxes.scalar(p), got=t.find_safety(65.);
        require(truth>0. && g>0. && g<=truth+tol && got>=0. && got<=truth+tol,
                "invalid or excessive shell safety");
        for (double limit : {65.,g*.37,g*1.19}) {
            double v=studio_air_lab::g4box_safety(t,air,limit);
            double error=std::abs(v-std::min(g,limit));
            require(error<tol,"adapter vs G4Box");
            adapter_error=std::max(error,adapter_error);
            require(std::abs(t.find_safety(limit)-std::min(got,limit))<tol,"shell cap");
        }
        ++points;
        zero+=got==0.;
        low+=truth-got>tol;
        below_g4+=g-got>tol;
        above_g4+=got-g>tol;
        worst_low=std::max(worst_low,truth-got);
        worst_below_g4=std::max(worst_below_g4,g-got);
        worst_above_g4=std::max(worst_above_g4,got-g);
        if (example) examples.push_back({{"xyz_mm",{10*p[0],10*p[1],10*p[2]}},
            {"orange_mm",10*got},{"g4_mm",10*g},{"euclidean_mm",10*truth},
            {"adapter_mm",10*studio_air_lab::g4box_safety(t,air,65.)}});
    }
    Json result() const {
        return {{"points",points},{"zero",zero},{"below_truth",low},
                {"max_shortfall_mm",10*worst_low},{"below_g4",below_g4},
                {"above_g4",above_g4},{"max_below_g4_mm",10*worst_below_g4},
                {"max_above_g4_mm",10*worst_above_g4},
                {"max_adapter_error_mm",10*adapter_error},{"examples",examples}};
    }
};

// Reproduce the original 28,710 shell samples first. Approach the plane
// extension from an interior air position, not by initializing on a surface.
void extension(OrangeTrackView& t,Real3 p,int h,double sign) {
    Real3 d{};
    d[h]=sign;
    p[h]-=sign;
    t=GeoTrackInitializer{p,d};
    require(!t.failed() && !t.is_on_boundary(),"extended plane start");
    auto step=t.find_next_step(65.);
    require(step.boundary && step.distance>1.,"spurious crossing before extension");
    t.move_internal(1.);
}

Json shell(OrangeTrackView& t,Boxes const& boxes,int n) {
    Stats base,edges,extensions;
    auto axis=[](int i){return (i-15.5)*60./32.;};
    for(int i=0;i<32;++i) for(int j=0;j<32;++j) for(int k=0;k<32;++k) {
        Real3 p{axis(i),axis(j),axis(k)};
        if (std::max({std::abs(p[0]),std::abs(p[1]),std::abs(p[2])})<15.) continue;
        t=GeoTrackInitializer{p,ex};
        base.sample(t,boxes);
    }
    double pitch=30./n;
    for(int a=0;a<3;++a) for(int s : {-1,1}) for(double f : {1.e-6,.01,.49}) {
        Real3 p{};
        p[(a+1)%3]=.5*pitch;
        p[(a+2)%3]=-2.5*pitch;
        for(double q : {15.+pitch*f,30.-pitch*f}) {
            p[a]=s*q;
            t=GeoTrackInitializer{p,ex};
            base.sample(t,boxes);
        }
    }
    extension(t,{15.,22.,0.},0,1.);
    base.sample(t,boxes,true);
    t=GeoTrackInitializer{{18.,19.,0.},ex};
    base.sample(t,boxes,true);
    require(base.points==28710,"incorrect v1 comparison set");

    // Signed permutations cover all faces, edges and corners. Distances are
    // chosen to include points within the ORANGE expanded bounding box.
    for(int mask=1;mask<8;++mask) for(int signs=0;signs<8;++signs)
        for(double offset : {1.e-8,1.e-7,1.e-6,1.e-5,.001,.01,.25,1.,4.,7.,14.99999}) {
            Real3 p{};
            for(int h=0;h<3;++h)
                p[h]=((signs>>h)&1?1.:-1.)*(((mask>>h)&1)?15.+offset:1.257+h);
            t=GeoTrackInitializer{p,ex};
            edges.sample(t,boxes,mask==7 && signs==7 && offset==4.);
        }
    for(int h=0;h<3;++h) for(int s : {-1,1}) for(int b : {-1,1})
        for(double delta : {1.e-8,1.e-7,1.e-6,1.e-5,.001,.25,2.,7.,14.99999}) {
            Real3 p{};
            p[h]=s*15.;
            p[(h+1)%3]=b*(15.+delta);
            extension(t,p,h,s);
            extensions.sample(t,boxes,h==0 && s==1 && b==1);
        }
    return {{"original_points",base.result()},{"face_edge_corner",edges.result()},
            {"plane_extensions",extensions.result()}};
}

int medium(int x,int y,int z) {return (2*x+3*y+z+x/4+y*z/13)%5;}
VolumeId expected(Real3 p,int n) {
    int q[3];
    for (int a=0;a<3;++a) {
        q[a]=static_cast<int>(std::floor((p[a]+15.)*n/30.));
        require(q[a]>=0 && q[a]<n,"expected internal sample");
    }
    return id_cast<VolumeId>(1+medium(q[0],q[1],q[2]));
}

Json inside(OrangeTrackView& t,int n) {
    double pitch=30./n,half=.5*pitch;
    G4Box cell("cell",half*cm,half*cm,half*cm);
    double worst=0.;
    std::array<int,5> count{};
    for(int h=0;h<3;++h) for(int j=0;j<n;++j) for(int k=1;k<n;++k)
        for(double f : {1.e-6,.01,.49}) for(int s : {-1,1}) {
            Real3 p{},rel{};
            p[h]=-15.+pitch*(k+s*f);
            p[(h+1)%3]=-15.+pitch*(j+.5);
            p[(h+2)%3]=-15.+pitch*((7*j+3*k+h)%n+.5);
            rel[h]=s*(pitch*f-half);
            t=GeoTrackInitializer{p,ex};
            auto id=expected(p,n);
            require(!t.failed() && !t.is_on_boundary() && t.volume_id()==id,
                    "changed voxel material");
            ++count[id.get()-1];
            double ref=cell.DistanceToOut(g4point(rel))/cm;
            for (double cap : {65.,.37*ref}) {
                double got=t.find_safety(cap);
                require(got>0. && got==studio_air_lab::g4box_safety(t,air,cap),
                        "adapter changed an internal point");
                worst=std::max(worst,std::abs(got-std::min(cap,ref)));
            }
        }
    require(worst<tol,"voxel vs G4Box");
    return {{"points_by_medium",count},{"max_vs_g4_mm",10*worst}};
}

struct Rays {
    int tested{},bad_first{},bad_state{},bad_segment{},bad_exit{};
    int bad_medium{},bad_entry_distance{},bad_entry_cross{};
    std::string outcome;
    double worst_cell_distance{};
    // The global first intersection is compared with real Geant4 solids.
    // Subsequent cells use independent sorted plane intersections. Coalesce
    // simultaneous crossings to test edge/corner ties as a separate group.
    void trace(OrangeTrackView& t,Boxes const& boxes,G4Box const& cell,int n,Real3 p,Real3 d) {
        ++tested;
        outcome+='P';
        double first=boxes.ray(p,d);
        double last=boxes.world.DistanceToOut(g4point(p),{d[0],d[1],d[2]})/cm;
        t=GeoTrackInitializer{p,d};
        if (t.failed() || t.is_on_boundary() || t.volume_id()!=air) {
            ++bad_state;
            outcome.back()='S';
            return;
        }
        bool wrong_distance=false;
        auto cross=[&](double dist) {
            auto step=t.find_next_step(125.);
            wrong_distance=t.failed() || !step.boundary || !(std::abs(step.distance-dist)<tol);
            if (wrong_distance) return false;
            t.move_to_boundary(step.distance);
            t.cross_boundary();
            return !t.failed();
        };
        if (!cross(first)) {
            ++bad_first;
            if (wrong_distance) ++bad_entry_distance;
            else ++bad_entry_cross;
            outcome.back()=wrong_distance?'D':'C';
            return;
        }
        if (std::abs(first-last)<tol) {
            if (!t.is_outside()) {++bad_exit;outcome.back()='X';}
            return;
        }
        double leave=last;
        for (int a=0;a<3;++a) if (d[a]!=0.)
            leave=std::min(leave,((d[a]>0.?15.:-15.)-p[a])/d[a]);
        require(leave>first+tol,"invalid G4 box interval");
        std::vector<double> cuts{first,leave};
        for (int a=0;a<3;++a) if (d[a]!=0.) for (int k=1;k<n;++k) {
            double u=(-15.+k*30./n-p[a])/d[a];
            if (first+tol<u && u<leave-tol) cuts.push_back(u);
        }
        std::sort(cuts.begin(),cuts.end());
        double start=first;
        for(double end : cuts) {
            if (end-start<tol) continue;
            Real3 mid{},relative{};
            for (int i=0;i<3;++i) {
                mid[i]=p[i]+.5*(start+end)*d[i];
                double k=std::floor((mid[i]+15.)*n/30.);
                relative[i]=mid[i]+15.-(k+.5)*30./n;
            }
            double exit=cell.DistanceToOut(g4point(relative),{d[0],d[1],d[2]})/cm;
            double delta=std::abs(exit-.5*(end-start));
            require(delta<tol,"G4Box directional cell reference mismatch");
            worst_cell_distance=std::max(worst_cell_distance,delta);
            bool wrong=t.is_outside() || t.volume_id()!=expected(mid,n);
            if (wrong || !cross(end-start)) {
                ++bad_segment;
                bad_medium+=wrong;
                outcome.back()=wrong?'M':'I';
                return;
            }
            start=end;
        }
        if (t.is_outside() || t.volume_id()!=air || !cross(last-leave) || !t.is_outside()) {
            ++bad_exit;outcome.back()='X';
        }
    }
    Json result() const {
        return {{"tested",tested},{"first",bad_first},{"initial_state",bad_state},
                {"interior",bad_segment},{"exit",bad_exit},
                {"entry_distance",bad_entry_distance},{"entry_cross",bad_entry_cross},
                {"wrong_interior_medium",bad_medium},{"sequence",outcome},
                {"max_g4_cell_ray_reference_error_mm",10*worst_cell_distance},
                {"passed",tested-bad_first-bad_state-bad_segment-bad_exit}};
    }
};

Json rays(OrangeTrackView& t, Boxes const& boxes, int n) {
    Rays usual,exact;
    double half=15.*cm/n;
    G4Box cell("ray_cell",half,half,half);
    for(int i=0;i<24;++i) {
        double phi=(i+.5)*(2*std::acos(-1.)/24.);
        Real3 d{std::sin(phi),0.,std::cos(phi)};
        usual.trace(t,boxes,cell,n,{.415-26.*d[0],.143,.319-26.*d[2]},d);
    }
    for(int h=0;h<3;++h) for(int s : {-1,1}) for(int b : {-1,1})
        for(double dy : {-1.e-5,1.e-5,-.25,.25}) {
            Real3 p{},d{};
            p[h]=23.*s;
            p[(h+1)%3]=b*(15.+dy);
            p[(h+2)%3]=.127;
            d[h]=-s;
            usual.trace(t,boxes,cell,n,p,d);
        }
    for (int mask : {3,5,6,7}) for (int signs=0;signs<8;++signs)
        for (double skew : {0.,1.e-5,.003}) {
            Real3 p{},d{};
            for(int h=0;h<3;++h) {
                double s=((signs>>h)&1)?1.:-1.;
                if ((mask>>h)&1) {
                    p[h]=s*(23.+skew*h);
                    d[h]=-s/std::sqrt(mask==7?3.:2.);
                } else p[h]=s*1.217;
            }
            (skew==0.?exact:usual).trace(t,boxes,cell,n,p,d);
        }
    return {{"ordinary_and_near_edges",usual.result()},{"exact_edge_corner_ties",exact.result()}};
}

Json compare(char const* file,int n,bool implicit,Boxes const& boxes) {
    auto geo=OrangeParams::from_json(file,model());
    auto const& p=geo->host_ref();
    auto const& root=p.simple_units[SimpleUnitId{0}];
    require(p.rect_arrays.size()==1 && p.simple_units.size()==6
            && p.volume_ids.size()==unsigned(n*n*n+13) && !geo->supports_safety(),
            "unexpected geometry");
    require(implicit ? root.background==LocalVolumeId{2}: !root.background,
            "unexpected world background");
    StateDataStore<OrangeStateData,MemSpace::host> state(p,1);
    OrangeTrackView t(p,state.ref(),TrackSlotId{0});
    return {{"n",n},{"implicit",implicit},{"supports_safety",geo->supports_safety()},
            {"root_simple_safety",root.simple_safety},{"shell",shell(t,boxes,n)},
            {"inside",inside(t,n)},{"navigation",rays(t,boxes,n)}};
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==5,"expected n, original.json, candidate.json and library");
    require(!celeritas::device(),"GPU must be inactive");
    std::ifstream maps("/proc/self/maps");
    bool found=false;
    for(std::string line;std::getline(maps,line);) if(line.find("liborange.so")!=std::string::npos) {
        require(line.substr(line.find_last_of(' ')+1)==argv[4],"wrong ORANGE library");
        found=true;
    }
    require(found,"no ORANGE loaded");
    int n=std::stoi(argv[1]);
    require(n==50||n==100,"fixture shape");
    Boxes boxes;
    auto a=compare(argv[2],n,false,boxes);
    auto b=compare(argv[3],n,true,boxes);
    std::cout<<"COMPARED "<<Json::array({a,b}).dump()<<std::endl;
} catch (std::exception const& err) {
    std::cerr<<"comparison failed: "<<err.what()<<std::endl;
    return 1;
}
