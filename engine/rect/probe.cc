// Synthetic host geometry checks only. Exercise the same ORANGE data and
// inline geometry functions as the device build, without running physics.
#include "corecel/data/StateDataStore.hh"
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

namespace {
using namespace celeritas;
using Index = std::array<int, 3>;
constexpr int world = 3;
constexpr int water = 2;
constexpr int volume_codes[5] = {4, 2, 5, 0, 1};

void check(bool result, std::string const& reason) {
    if (!result) throw std::runtime_error(reason);
}

void near(double a, double b, char const* key) {
    if (!(std::abs(a - b) <= 2e-9))
        throw std::runtime_error(std::string(key) + " " + std::to_string(a)
                                 + " expected " + std::to_string(b));
}

VolumeId volume(int i) { return id_cast<VolumeId>(i); }
VolumeInstanceId instance(int i) { return id_cast<VolumeInstanceId>(5-i); }

// Intentionally use distinct permutations for volume and instance IDs,
// neither equal to the material numbers in the input label array.
std::shared_ptr<VolumeParams> canonical() {
    inp::Volumes in;
    char const* names[] = {"SoftInsert", "BoneInsert", "Water", "World", "AirInsert", "LungInsert"};
    int const media[] = {3,4,1,0,0,2};
    in.world=volume(world);
    in.volumes.resize(6);
    in.volume_instances.resize(6);
    for (int i=0;i<6;++i) {
        auto& v=in.volumes[i];
        v.label=Label{names[i]};
        v.material=id_cast<GeoMatId>(media[i]);
        auto& vi=in.volume_instances[instance(i).get()];
        vi.label=Label{names[i]};
        vi.volume=volume(i);
        if (i!=world) in.volumes[i==water ? world : water].children.push_back(instance(i));
    }
    return std::make_shared<VolumeParams>(in);
}

int expected(Index q) {
    int x=q[0],y=q[1],z=q[2];
    return volume_codes[(2*x+3*y+z+x/4+(y*z)/13)%5];
}

void lookup(OrangeTrackView const& view, int i) {
    if (view.failed() || view.is_outside() || view.volume_id()!=volume(i)
        || view.volume_instance_id()!=instance(i))
        throw std::runtime_error("canonical lookup failed for volume " + std::to_string(i));
}

void boundary(OrangeTrackView& view, double length) {
    auto step=view.find_next_step(65.);
    if (!step.boundary || view.failed()) throw std::runtime_error("missing boundary");
    near(step.distance,length,"step");
    view.move_to_boundary(step.distance);
    view.cross_boundary();
    if (view.failed()) throw std::runtime_error("boundary crossing failed");
}

// A separate plane-intersection calculation in the global frame. Exercise
// all 24 incident directions, plus off-axis rays with nonzero y components.
std::size_t oblique(OrangeTrackView& view,int n) {
    constexpr double pi=3.14159265358979323846;
    std::size_t count=0;
    for (int i=0;i<24;++i) for (int j=0;j<8;++j) {
        double phi=(i+.5)*(2*pi/24);
        double c=j ? (j-3.55)*.157 : 0.;
        double r=std::sqrt(1-c*c);
        Real3 d{r*std::sin(phi),c,r*std::cos(phi)};
        Real3 a{.3371+.017*j,.1439-.123*j,-.2387-.19*j};
        double enter=-100.,leave=100.;
        for (int h=0;h<3;++h) {
            // Start beyond the phantom's space diagonal even for the most
            // oblique directions. The source still lies inside the world.
            a[h]-=28*d[h];
            if (d[h]==0.) continue;
            double t1=(-15.-a[h])/d[h], t2=(15.-a[h])/d[h];
            enter=std::max(enter,std::min(t1,t2));
            leave=std::min(leave,std::max(t1,t2));
        }
        check(0.<enter && enter<leave,"oblique reference geometry");
        std::vector<double> cuts{enter,leave};
        for (int h=0;h<3;++h) if (d[h]!=0.) {
            for (int k=1;k<n;++k) {
                double t=((-15.+30.*k/n)-a[h])/d[h];
                if (t>enter && t<leave) cuts.push_back(t);
            }
        }
        std::sort(cuts.begin(),cuts.end());
        view=GeoTrackInitializer{a,d};
        lookup(view,world);
        boundary(view,enter);
        ++count;
        for (std::size_t k=1;k<cuts.size();++k) {
            double mid=.5*(cuts[k]+cuts[k-1]);
            Index q{};
            for (int h=0;h<3;++h) {
                q[h]=int(std::floor((a[h]+mid*d[h]+15.)*n/30.));
                check(q[h]>=0 && q[h]<n,"oblique cell outside box");
            }
            lookup(view,expected(q));
            boundary(view,cuts[k]-cuts[k-1]);
            ++count;
        }
        lookup(view,world);
    }
    return count;
}

void verify(char const* filename,int n) {
    auto geo=OrangeParams::from_json(filename,canonical());
    auto const& p=geo->host_ref();
    unsigned size=n*n*n;
    check(geo->num_univ_levels()==3 && p.rect_arrays.size()==1 &&
          p.simple_units.size()==6 && geo->impl_volumes().size()==size+13,
          "wrong geometry size");
    check(p.volume_ids.size()==geo->impl_volumes().size() &&
          p.volume_instance_ids.size()==geo->impl_volumes().size(),
          "incomplete canonical ID mapping");
    for (unsigned i=0;i<size;++i) {
        auto impl=id_cast<ImplVolumeId>(i+3);
        if (geo->volume_id(impl) || geo->volume_instance_id(impl))
            throw std::runtime_error("structural cell was assigned a material");
    }
    for (unsigned i=0;i<5;++i) {
        auto impl=id_cast<ImplVolumeId>(size+4+2*i);
        check(geo->volume_id(impl)==volume(volume_codes[i]) &&
              geo->volume_instance_id(impl)==instance(volume_codes[i]),"leaf mapping");
    }
    StateDataStore<OrangeStateData,MemSpace::host> states(p,1);
    OrangeTrackView t(p,states.ref(),TrackSlotId{0});
    auto pitch=30./n;
    auto center=[n](int i){return (2*i+1-n)*15./n;};
    // Locate every voxel independently and check its nearest boundary.
    for (int x=0;x<n;++x) for (int y=0;y<n;++y) for (int z=0;z<n;++z) {
        t=GeoTrackInitializer{{center(x),center(y),center(z)},{1.,0.,0.}};
        lookup(t,expected({x,y,z}));
        near(t.find_safety(65.),.5*pitch,"safety");
        auto stop=t.find_next_step(.25*pitch);
        if (stop.boundary || t.failed()) throw std::runtime_error("interior step truncated");
        near(stop.distance,.25*pitch,"interior step");
    }
    // Bring rays in from world air. Check all directed internal crossings,
    // including boundaries separating two cells filled by the same medium.
    std::size_t crossed=0;
    for (int axis=0;axis<3;++axis) for(int sign : {-1,1}) {
        int j=(axis+1)%3,k=(axis+2)%3;
        Real3 dir{};
        dir[axis]=sign;
        for (int a=0;a<n;++a) for (int b=0;b<n;++b) {
            Real3 pos{};
            pos[axis]=-sign*20.;
            pos[j]=center(a);
            pos[k]=center(b);
            t=GeoTrackInitializer{pos,dir};
            lookup(t,world);
            boundary(t,5.);
            ++crossed;
            Index xyz{};
            xyz[j]=a;
            xyz[k]=b;
            for (int r=0;r<n;++r) {
                xyz[axis]=sign>0?r:n-r-1;
                lookup(t,expected(xyz));
                boundary(t,pitch);
                ++crossed;
            }
            lookup(t,world);
            boundary(t,15.);
            ++crossed;
            if (!t.is_outside()) throw std::runtime_error("world exit");
        }
    }
    auto diagonal=oblique(t,n);
    std::cout<<"Verified "<<size<<" centers, 5 material leaves, "<<crossed
             <<" axial and "<<diagonal<<" oblique boundary transitions"<<std::endl;
}
} // namespace

int main(int argc,char** argv) try {
    check(argc==4,"probe geometry.json n absolute_library_path");
    int n=std::stoi(argv[2]);
    check(n==50 || n==100,"unknown fixture size");
    std::ifstream maps("/proc/self/maps");
    bool loaded=false;
    for (std::string row;std::getline(maps,row);)
        if (row.find("liborange.so")!=std::string::npos) {
            check(row.substr(row.find_last_of(' ')+1)==argv[3],"wrong liborange.so");
            loaded=true;
        }
    check(loaded,"no ORANGE library found");
    verify(argv[1],n);
    return 0;
} catch (std::exception const& e) {
    std::cerr<<"Geometry probe failure: "<<e.what()<<std::endl;
    return 1;
}
