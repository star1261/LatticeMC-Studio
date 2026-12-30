// Host geometry only. Read the immutable v1 synthetic fixtures.
#include "corecel/data/StateDataStore.hh"
#include "corecel/sys/Device.hh"
#include "geocel/VolumeParams.hh"
#include "geocel/inp/Model.hh"
#include "orange/OrangeParams.hh"
#include "orange/OrangeTrackView.hh"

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
using Json = nlohmann::json;
using Cell = std::array<int, 3>;
constexpr double tol = 1.e-10; // Native cm
constexpr Real3 ex{1., 0., 0.};

void require(bool ok, char const* why) {
    if (!ok) throw std::runtime_error(why);
}

void close(double x, double y, char const* what) {
    if (!(std::abs(x-y) <= tol))
        throw std::runtime_error(std::string(what) + " got " + std::to_string(x)
                                 + " expected " + std::to_string(y));
}

// Volume zero is external air. IDs 1..5 are the phantom material code plus one.
std::shared_ptr<VolumeParams> model() {
    inp::Volumes v;
    char const* name[] = {"World","AirInsert","Water","LungInsert","SoftInsert","BoneInsert"};
    v.world=VolumeId{0};
    v.volumes.resize(6);
    v.volume_instances.resize(6);
    for (unsigned i=0;i<6;++i) {
        auto& vol=v.volumes[i];
        vol.label=Label{name[i]};
        vol.material=GeoMatId{i?i-1:0};
        auto& vi=v.volume_instances[i];
        vi.label=vol.label;
        vi.volume=VolumeId{i};
        if (i) v.volumes[i==2?0:2].children.push_back(VolumeInstanceId{i});
    }
    return std::make_shared<VolumeParams>(v);
}

int medium(Cell q) {
    return (2*q[0]+3*q[1]+q[2]+q[0]/4+q[1]*q[2]/13)%5;
}

void interior(OrangeTrackView const& view,unsigned id) {
    require(!view.failed() && !view.is_outside() && !view.is_on_boundary()
            && view.volume_id()==VolumeId{id} && view.volume_instance_id()==VolumeInstanceId{id},
            "unexpected volume, instance or geometry state");
}

struct VoxelCheck {
    int n;
    std::array<int,5> counts{};
    double max_error{};

    void operator()(OrangeTrackView& view,Real3 const& p) {
        Cell q{};
        double dist=65.;
        for (int a=0;a<3;++a) {
            close(view.pos()[a],p[a],"position");
            q[a]=static_cast<int>(std::floor((p[a]+15.)*n/30.));
            require(q[a]>=0 && q[a]<n,"expected an internal point");
            double lo=-15.+30.*q[a]/n, hi=-15.+30.*(q[a]+1)/n;
            dist=std::min({dist,p[a]-lo,hi-p[a]});
        }
        require(dist>tol,"test point on a voxel face");
        unsigned code=medium(q);
        interior(view,code+1);
        ++counts[code];
        for (double limit : {65.,dist*0.37,dist*1.19}) {
            double ref=std::min(limit,dist);
            double got=view.find_safety(limit);
            require(got>0.,"zero safety at a voxel interior point");
            close(got,ref,"capped voxel safety");
            max_error=std::max(max_error,std::abs(ref-got));
        }
    }
};

// Shell truth is Euclidean distance to the finite inner and outer boxes.
// The explicit ORANGE shell instead uses all twelve infinite planes.
struct ShellCheck {
    int count{},low{},zero{};
    double worst{};
    Json operator()(OrangeTrackView& view,Real3 const& p,bool save=false) {
        interior(view,0);
        double m=0., d2=0., plane=65.;
        for (int a=0;a<3;++a) {
            close(view.pos()[a],p[a],"shell position");
            double q=std::abs(p[a]), gap=std::max(0.,q-15.);
            m=std::max(m,q);
            d2+=gap*gap;
            plane=std::min({plane,30.-q,std::abs(q-15.)});
        }
        double truth=std::min(30.-m,std::sqrt(d2));
        double g4box=std::min(30.-m,m-15.);
        double got=view.find_safety(65.);
        require(truth>0. && got>=0. && got<=truth+tol,"shell safety overestimate");
        close(got,plane,"explicit shell safety");
        close(view.find_safety(.37*truth),std::min(plane,.37*truth),"capped shell safety");
        ++count;
        low+=got<truth-tol;
        zero+=got==0.;
        worst=std::max(worst,truth-got);
        if (!save) return {};
        return {{"xyz_mm",{10*p[0],10*p[1],10*p[2]}},{"orange_mm",10*got},
                {"euclidean_mm",10*truth},{"g4box_formula_mm",10*g4box}};
    }
};

int angles(OrangeTrackView& t, VoxelCheck& check) {
    int samples=0;
    for(int i=0;i<24;++i) {
        double phi=(i+.5)*(2*std::acos(-1.)/24.);
        Real3 d{std::sin(phi),0.,std::cos(phi)};
        Real3 a{.415-26.*d[0],.143,.319-26.*d[2]};
        double begin=0.,end=65.;
        for (int h : {0,2}) {
            double t1=(-15.-a[h])/d[h], t2=(15.-a[h])/d[h];
            begin=std::max(begin,std::min(t1,t2));
            end=std::min(end,std::max(t1,t2));
        }
        require(begin>0. && begin<end,"invalid reference ray");
        std::vector<double> cuts{begin,end};
        for (int h : {0,2}) for (int k=1;k<check.n;++k) {
            double u=(-15.+30.*k/check.n-a[h])/d[h];
            if (u>begin && u<end) cuts.push_back(u);
        }
        std::sort(cuts.begin(),cuts.end());
        t=GeoTrackInitializer{a,d};
        interior(t,0);
        auto cross=[&](double expected) {
            auto step=t.find_next_step(65.);
            require(step.boundary && !t.failed(),"expected a boundary");
            close(step.distance,expected,"crossing distance");
            t.move_to_boundary(step.distance);
            t.cross_boundary();
            require(!t.failed() && t.is_on_boundary(),"crossing state");
        };
        cross(begin);
        for (std::size_t j=1;j<cuts.size();++j) {
            double length=cuts[j]-cuts[j-1], mid=(cuts[j]+cuts[j-1])*.5;
            auto step=t.find_next_step(65.);
            require(step.boundary && !t.failed(),"expected a voxel exit");
            close(step.distance,length,"length through voxel");
            t.move_internal(step.distance*.5);
            check(t,{a[0]+mid*d[0],a[1],a[2]+mid*d[2]});
            ++samples;
            cross(length*.5);
        }
        require(t.volume_id()==VolumeId{0},"missed return to external air");
    }
    return samples;
}

Json run(char const* file,int n) {
    auto geo=OrangeParams::from_json(file,model());
    auto const& p=geo->host_ref();
    require(!geo->supports_safety() && p.rect_arrays.size()==1 && p.simple_units.size()==6
            && p.volume_ids.size()==unsigned(n*n*n+13),"unexpected geometry");
    StateDataStore<OrangeStateData,MemSpace::host> state(p,1);
    OrangeTrackView t(p,state.ref(),TrackSlotId{0});
    VoxelCheck check{n};
    ShellCheck shell;
    double pitch=30./n;
    int same=0, other=0;
    // Off-center points and close approaches to a corner, with no exact ties.
    for (int j=0;j<n;++j) for (int k=0;k<n;++k) {
        Cell q{j,k,(17*j+11*k)%n};
        for (Real3 f : {Real3{.23,.41,.83}, Real3{.999999,.000003,.000002}}) {
            Real3 pos{};
            for (int h=0;h<3;++h) pos[h]=-15.+(q[h]+f[h])*pitch;
            t=GeoTrackInitializer{pos,ex};
            check(t,pos);
        }
    }
    for (int h=0;h<3;++h) {
        int a=(h+1)%3,b=(h+2)%3;
        for (int j=0;j<n;++j) for (int k=1;k<n;++k) {
            Cell q{};
            q[h]=k; q[a]=j; q[b]=(7*j+3*k+h)%n;
            int code=medium(q);
            --q[h];
            if (medium(q)==code) ++same;
            else ++other;
            Real3 pos{};
            pos[a]=-15.+(q[a]+.5)*pitch;
            pos[b]=-15.+(q[b]+.5)*pitch;
            for (double f : {1.e-6,.01,.49}) for (int sign : {-1,1}) {
                pos[h]=-15.+(k+sign*f)*pitch;
                t=GeoTrackInitializer{pos,ex};
                check(t,pos);
            }
        }
        // Both sides of the phantom edge and inside the world edge.
        for (int sign : {-1,1}) for (double f : {1.e-6,.01,.49}) {
            Real3 pos{};
            pos[a]=.5*pitch;
            pos[b]=-2.5*pitch;
            pos[h]=sign*(15.-pitch*f);
            t=GeoTrackInitializer{pos,ex};
            check(t,pos);
            for (double x : {15.+pitch*f,30.-pitch*f}) {
                pos[h]=sign*x;
                t=GeoTrackInitializer{pos,ex};
                shell(t,pos);
            }
        }
    }
    require(same && other,"missing boundary type");
    int angular=angles(t,check);
    for (int c : check.counts) require(c>0,"unprobed material");
    auto axis=[](int i){return (i-15.5)*60./32.;};
    for (int i=0;i<32;++i) for (int j=0;j<32;++j) for (int k=0;k<32;++k) {
        Real3 pos{axis(i),axis(j),axis(k)};
        if (std::max({std::abs(pos[0]),std::abs(pos[1]),std::abs(pos[2])})<15.) continue;
        t=GeoTrackInitializer{pos,ex};
        shell(t,pos);
    }
    // Reach the extension of a phantom plane by a valid internal step.
    // The particle remains in world air and is not on a logical boundary.
    t=GeoTrackInitializer{{14.,22.,0.},ex};
    auto exit=t.find_next_step(65.);
    require(exit.boundary && !t.failed(),"missing world exit");
    close(exit.distance,16.,"world exit");
    t.move_internal(1.);
    auto witness=shell(t,{15.,22.,0.},true);
    require(shell.zero==1 && shell.low>1,"expected a conservative shell bias");
    t=GeoTrackInitializer{{18.,19.,0.},ex};
    auto corner=shell(t,{18.,19.,0.},true);
    return {{"n",n},{"supports_safety",geo->supports_safety()},
            {"interior_points_per_material",check.counts},
            {"max_abs_voxel_error_mm",10*check.max_error},
            {"same_medium_faces",same},{"different_medium_faces",other},
            {"angle_count",24},{"angle_midpoints",angular},
            {"shell_points",shell.count},{"shell_underestimates",shell.low},
            {"shell_zero",shell.zero},{"shell_max_shortfall_mm",10*shell.worst},
            {"shell_examples",{witness,corner}}};
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==4,"expected paths for 50, 100 and library");
    require(!celeritas::device(),"host geometry check requires inactive GPU");
    std::ifstream maps("/proc/self/maps");
    bool found=false;
    for (std::string line;std::getline(maps,line);)
        if (line.find("liborange.so")!=std::string::npos) {
            require(line.substr(line.find_last_of(' ')+1)==argv[3],"wrong ORANGE library");
            found=true;
        }
    require(found,"no ORANGE loaded");
    Json rows=Json::array();
    rows.push_back(run(argv[1],50));
    rows.push_back(run(argv[2],100));
    std::cout<<"SAFETY_RESULT "<<rows.dump()<<std::endl;
} catch(std::exception const& err) {
    std::cerr<<"Safety check failed: "<<err.what()<<std::endl;
    return 1;
}
