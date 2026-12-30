// Reference navigation and comparison only. No run manager or physics list.
#include "lab_oracle.hh"
#include "WaterPhantom.hh"
#include "Guard.hh"
#include "probe.hh"
#include "G4GeometryManager.hh"
#include "G4Navigator.hh"
#include <sstream>

namespace {
using namespace ct_device;
constexpr double tol_mm=1.e-7;
constexpr int counts[]={136,32,26};
char const* group_names[]={"ordinary","simultaneous","center"};

struct Collector {
    std::vector<Ray>& rays;
    void trace(Real3 p,Real3 d) { rays.push_back({p,d}); }
};

std::vector<Ray> corpus() {
    std::vector<Ray> a,b,c;
    Collector ordinary{a},exact{b},center{c};
    // Extracted verbatim from the checksum-locked host reference at build time.
#include "rays.inc"
    require(a.size()==counts[0] && b.size()==counts[1] && c.size()==counts[2],
            "G4 reference ray groups changed");
    a.insert(a.end(),b.begin(),b.end());
    a.insert(a.end(),c.begin(),c.end());
    return a;
}

struct Errors {
    double length{},position{},initial{},midpoint{},capped{};
    void check(double& high,double delta,char const* field) {
        double mm_error=std::abs(delta)/mm;
        if (!(mm_error<=tol_mm)) {
            std::ostringstream os;
            os << field << " error " << mm_error << " mm exceeds " << tol_mm;
            throw std::runtime_error(os.str());
        }
        high=std::max(high,mm_error);
    }
    Json report() const {
        return {{"length",length},{"endpoint",position},{"initial_safety",initial},
                {"midpoint_safety",midpoint},{"capped_safety",capped}};
    }
};

void check_cell(Cell const& got,int copy,int n) {
    int x=0,y=0,z=0,flat=-1,med=0,vol=0,impl=2,depth=0;
    if (copy>=0) {
        require(copy<n*n*n,"G4 copy outside grid");
        x=copy%n;
        y=(copy/n)%n;
        z=copy/(n*n);
        flat=(x*n+y)*n+z;
        med=medium(x,y,z);
        vol=med+1;
        impl=n*n*n+4+2*med;
        depth=vol==2?1:2;
    }
    if (got.flat!=flat || got.volume!=vol || got.instance!=vol || got.impl!=impl
        || got.material!=4-med || got.depth!=depth) {
        throw std::runtime_error("cell mismatch, [flat,volume,instance,impl,material,depth] "
            +Json::array({got.flat,got.volume,got.instance,got.impl,got.material,got.depth}).dump()
            +" vs "+Json::array({flat,vol,vol,impl,4-med,depth}).dump());
    }
}

struct Compare {
    G4Navigator& nav;
    Boxes& boxes;
    G4Box& voxel;
    int n;
    int passed{},steps{},cells{},initial{},same_medium{},zero{};
    std::array<int,5> visits{};
    Errors errors;

    void trace(Ray const& ray,Result const& row,Step const* segments,int i,bool centered) {
        int k=0;
        try {
            if (row.failed_line || row.done!=done_token || row.steps<=0 || row.steps>max_steps(n))
                throw std::runtime_error("device check failed at probe.cu:"
                        +std::to_string(row.failed_line)+" after "+std::to_string(row.steps)+" steps");
            G4ThreeVector p=g4point(ray.pos),d{ray.dir[0],ray.dir[1],ray.dir[2]};
            auto* vol=nav.LocateGlobalPointAndSetup(p,&d,false,false);
            int prev=-1;
            for (; k<row.steps; ++k) {
                require(vol,"G4 exited world earlier");
                auto const& s=segments[k];
                int copy=-1;
                G4ThreeVector center;
                if (vol->GetName()=="CTVoxel") {
                    copy=vol->GetCopyNo();
                    require(copy>=0 && copy<n*n*n,"bad G4 copy number");
                    int x=copy%n,y=(copy/n)%n,z=copy/(n*n);
                    int med=medium(x,y,z);
                    auto* scanner=vol->GetParameterisation()->GetMaterialScanner();
                    require(scanner && scanner->GetMaterial(med)==vol->GetLogicalVolume()->GetMaterial(),
                            "G4 material mismatch");
                    ++visits[med];
                    ++cells;
                    if (prev==med) ++same_medium;
                    prev=med;
                    auto coord=[&](int q){return ((q+.5)*(300./n)-150.)*mm;};
                    center={coord(x),coord(y),coord(z)};
                } else {
                    require(vol->GetName()=="World","G4 entered an intermediate volume");
                    prev=-1;
                }
                check_cell(s.cell,copy,n);
                double safety=0.;
                double length=nav.ComputeStep(p,d,2000.*mm,safety);
                require(length>0. && length<2000.*mm,"invalid G4 reference length");
                errors.check(errors.length,s.length*cm-length,"step");
                if (k==0 && !centered) {
                    errors.check(errors.initial,s.initial_safety*cm-safety,"initial safety");
                    ++initial;
                } else require(s.initial_safety==-1.,"unexpected initial safety");
                G4ThreeVector mid=p+.5*length*d;
                auto actual=copy<0?std::min(boxes.world.DistanceToOut(mid),boxes.ct.DistanceToIn(mid))
                                  :voxel.DistanceToOut(mid-center);
                errors.check(errors.midpoint,s.midpoint_safety*cm-actual,"midpoint safety");
                errors.check(errors.capped,s.capped_safety*cm-std::min(actual,safety_cap*cm),
                             "capped safety");
                if (s.midpoint_safety==0.) ++zero;
                p+=length*d;
                errors.check(errors.position,(p-g4point(s.endpoint)).mag(),"endpoint");
                nav.SetGeometricallyLimitedStep();
                vol=nav.LocateGlobalPointAndSetup(p,&d,true,false);
                ++steps;
            }
            require(!vol,"device exited world earlier");
            ++passed;
        } catch (std::exception const& e) {
            throw std::runtime_error("ray "+std::to_string(i)+" segment "+std::to_string(k)
                                     +": "+e.what());
        }
    }

    Json report() const {
        return {{"passed",passed},{"segments",steps},{"cells",cells},
                {"voxel_visits_by_material",visits},{"same_material_crossings",same_medium},
                {"initial_safety_checks",initial},{"midpoint_safety_checks",steps},
                {"capped_midpoint_checks",steps},{"midpoint_exact_zeros",zero},
                {"max_error_mm",errors.report()}};
    }
};

Json check_turns(Boxes& boxes,int n,std::vector<Ray> const& rays,Output const& out) {
    G4PhantomParameterisation g4;
    double pitch=30./n;
    g4.SetVoxelDimensions(.5*pitch*cm,.5*pitch*cm,.5*pitch*cm);
    g4.SetNoVoxels(n,n,n);
    g4.SetSkipEqualMaterials(false);
    g4.BuildContainerSolid(&boxes.ct);
    Errors errors;
    require(out.turns.size()==turn_count,"incomplete turns");
    auto at_origin=[&](Real3 const& d) {
        auto copy=g4.GetReplicaNo({0.,0.,0.},{d[0],d[1],d[2]});
        require(copy>=0 && copy<n*n*n,"invalid replica at origin");
        return copy;
    };
    for (int i=0;i<turn_count;++i) {
        auto const& t=out.turns[i];
        if (t.status.done!=done_token || t.status.failed_line)
            throw std::runtime_error("turn "+std::to_string(i)+" failed at probe.cu:"
                                     +std::to_string(t.status.failed_line));
        Real3 incoming;
        for (int a=0;a<3;++a) incoming[a]=((i>>a)&1 ? 1. : -1.)/std::sqrt(3.);
        int dest=at_origin(rays[rays.size()-26+i/8].dir);
        check_cell(t.changed,dest,n);
        check_cell(t.child,at_origin(incoming),n);
        check_cell(t.reused,dest,n);
        errors.check(errors.length,(t.length-.4*pitch)*cm,"corner step");
    }
    return {{"passed",turn_count},{"secondary_initializations",2*turn_count},
            {"max_length_error_mm",errors.length}};
}

Json run(int n) {
    require(studio::is_ct(),"requires LAB_PHANTOM=ct");
    auto labels=studio::ct_reference::read_input();
    require(labels.n==unsigned(n),"wrong synthetic geometry size");
    for (int x=0;x<n;++x) for (int y=0;y<n;++y) for (int z=0;z<n;++z)
        require(labels.xyz[(x*n+y)*n+z]==medium(x,y,z),"synthetic material map required");
    studio_ct_nav::require_libraries();
    activate_device();
    require(bool(device()),"no active CUDA device");
    auto geo=OrangeParams::from_json("tagged.json",model());
    studio_ct_nav::validate_geometry(*geo);
    auto rays=corpus();
    std::vector<Real3> shell{{14.,22.,0.},{18.,19.,0.},{15.,22.5,0.},{15.,-16.,-13.},
                             {-22.5,22.5,22.5},{-29.99,15.,15.},{15.00001,2.,1.}};
    auto out=launch(*geo,n,rays,shell);
    require(out.results.size()==rays.size() && out.shell.size()==shell.size(),"missing results");
    // Build the independent G4 navigator only after all CUDA results are back.
    WaterPhantom detector(true);
    auto* world=detector.Construct();
    auto* manager=G4GeometryManager::GetInstance();
    manager->CloseGeometry();
    G4Navigator nav;
    nav.SetWorldVolume(world);
    Boxes boxes;
    G4Box voxel("single-reference-voxel",150.*mm/n,150.*mm/n,150.*mm/n);
    Json report{{"device",device().name()},{"n",n},{"tolerance_mm",tol_mm}};
    int idx=0;
    for (int group=0;group<3;++group) {
        Compare compare{nav,boxes,voxel,n};
        for (int j=0;j<counts[group];++j,++idx)
            compare.trace(rays[idx],out.results[idx],&out.segments[idx*max_steps(n)],idx,group==2);
        report[group_names[group]]=compare.report();
    }
    report["turns"]=check_turns(boxes,n,rays,out);
    Errors errors;
    Json values=Json::array();
    for (unsigned i=0;i<shell.size();++i) {
        auto const& w=out.shell[i];
        require(w.done==done_token,"external air device lookup failed");
        double expected=boxes.scalar(shell[i]);
        errors.check(errors.position,(g4point(w.pos)-g4point(shell[i])).mag(),"air position");
        errors.check(errors.midpoint,(w.safety-expected)*cm,"air safety");
        errors.check(errors.capped,(w.cap-std::min(expected,safety_cap))*cm,"air cap");
        values.push_back({{"g4_mm",expected*cm/mm},{"cuda_mm",w.safety*cm/mm}});
    }
    report["external_air"]=values;
    manager->OpenGeometry();
    return report;
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==2,"expected n");
    int n=std::stoi(argv[1]);
    require(n==50 || n==100,"unsupported synthetic grid");
    auto result=run(n);
    std::cout<<"DEVICE_NAV "<<result.dump()<<std::endl;
} catch(std::exception const& e) {
    std::cerr<<"Device CT geometry comparison failed: "<<e.what()<<std::endl;
    return 1;
}
