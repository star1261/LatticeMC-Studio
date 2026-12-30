// Geometric ray comparison only. No Geant4 run manager or physics list.
#include "lab_oracle.hh"
#include "WaterPhantom.hh"
#include "Guard.hh"
#include "celeritas/field/LinearPropagator.hh"
#include "celeritas/geo/CoreGeoTrackView.hh"
#include "G4GeometryManager.hh"
#include "G4Navigator.hh"

namespace {
constexpr double mm_tolerance=1.e-7;
struct Reference {
    G4Navigator& nav;
    CoreGeoTrackView& view;
    int n;
    int rays{},passed{},steps{},cells{},initial_safeties{},zero{};
    double step_error{},position_error{},safety_error{};
    Json failures=Json::array();

    void trace(Real3 start,Real3 dir) {
        int ray=rays++;
        G4ThreeVector p=g4point(start),d{dir[0],dir[1],dir[2]};
        auto* vol=nav.LocateGlobalPointAndSetup(p,&d,false,false);
        view=GeoTrackInitializer{start,dir};
        auto mismatch=[&](char const* reason,double g4,double orange) {
            failures.push_back({{"ray",ray},{"reason",reason},{"g4",g4},{"orange",orange},
                                {"pos_mm",{p.x(),p.y(),p.z()}}});
        };
        for (int k=0;k<3*n+10;++k) {
            require(!view.failed(),"ORANGE geometry failure");
            if (!vol || view.is_outside()) {
                if (!vol && view.is_outside()) ++passed;
                else mismatch("outside",!vol,view.is_outside());
                return;
            }
            auto delta=(p-g4point(view.pos())).mag()/mm;
            position_error=std::max(position_error,delta);
            if (delta>mm_tolerance) {mismatch("position",delta,0);return;}
            if (vol->GetName()=="World") {
                if (view.volume_id()!=air) {mismatch("world",0,view.volume_id().get());return;}
            } else if (vol->GetName()=="CTVoxel") {
                if (view.univ_level()!=UnivLevelId{2}) {mismatch("hierarchy",2,view.univ_level().get());return;}
                int copy=vol->GetCopyNo(),x=copy%n,y=(copy/n)%n,z=copy/(n*n);
                int flat=(x*n+y)*n+z;
                int other=view.make_lsa(UnivLevelId{1}).vol().get();
                if (flat!=other) {mismatch("cell",flat,other);return;}
                auto* scanner=vol->GetParameterisation()->GetMaterialScanner();
                int material=medium(x,y,z);
                require(scanner && scanner->GetMaterial(material)==vol->GetLogicalVolume()->GetMaterial(),
                        "G4 scanner material mismatch");
                if (int(view.volume_id().get())!=material+1) {
                    mismatch("material",material+1,view.volume_id().get());return;
                }
                ++cells;
            } else {mismatch("unexpected G4 intermediate volume",vol->GetCopyNo(),0);return;}
            double safety=0.;
            auto length=nav.ComputeStep(p,d,2000.*mm,safety);
            if (length==0.) ++zero;
            if (k==0 && !view.is_on_boundary()) {
                double other=view.find_safety(200.)*cm;
                safety_error=std::max(safety_error,std::abs(safety-other)/mm);
                ++initial_safeties;
                if (std::abs(safety-other)>mm_tolerance*mm) {
                    mismatch("initial safety mm",safety/mm,other/mm);return;
                }
            }
            auto prop=LinearPropagator{view}(200.);
            auto orange=prop.distance*cm;
            if (!prop.boundary || std::abs(length-orange)>mm_tolerance*mm) {
                mismatch("step mm",length/mm,orange/mm);return;
            }
            step_error=std::max(step_error,std::abs(length-orange)/mm);
            ++steps;
            p+=length*d;
            nav.SetGeometricallyLimitedStep();
            vol=nav.LocateGlobalPointAndSetup(p,&d,true,false);
            view.cross_boundary();
        }
        mismatch("too many steps",0,0);
    }
    Json report() const {
        return {{"rays",rays},{"passed",passed},{"g4_zero_steps",zero},{"matched_steps",steps},
                {"matched_cells",cells},{"initial_safety_checks",initial_safeties},
                {"max_position_error_mm",position_error},{"max_matched_step_error_mm",step_error},
                {"max_initial_safety_error_mm",safety_error},{"failures",failures}};
    }
};

Json run(char const* file,int n) {
    require(studio::is_ct() && !celeritas::device(),"expected host CT only");
    auto input=studio::ct_reference::read_input();
    require(input.n==unsigned(n),"wrong synthetic input size");
    for (int x=0;x<n;++x) for(int y=0;y<n;++y) for(int z=0;z<n;++z)
        require(input.xyz[(x*n+y)*n+z]==medium(x,y,z),"synthetic input required");
    WaterPhantom detector(true);
    auto* world=detector.Construct();
    auto* manager=G4GeometryManager::GetInstance();
    manager->CloseGeometry();
    G4Navigator nav;
    nav.SetWorldVolume(world);
    auto geo=OrangeParams::from_json(file,model());
    studio_ct_nav::validate_geometry(*geo);
    auto const& data=geo->host_ref();
    StateDataStore<OrangeStateData,MemSpace::host> state(data,1);
    CoreGeoTrackView t(data,state.ref(),TrackSlotId{0});
    Reference ordinary{nav,t,n},exact{nav,t,n},center{nav,t,n};
    for (int i=0;i<24;++i) {
        double phi=(i+.5)*(2*std::acos(-1.)/24.);
        Real3 d{std::sin(phi),0.,std::cos(phi)};
        ordinary.trace({.415-26.*d[0],.143,.319-26.*d[2]},d);
    }
    for(int h=0;h<3;++h) for(int s : {-1,1}) for(int b : {-1,1})
        for(double dy : {-1.e-5,1.e-5,-.25,.25}) {
            Real3 p{},d{};
            p[h]=23.*s;
            p[(h+1)%3]=b*(15.+dy);
            p[(h+2)%3]=.127;
            d[h]=-s;
            ordinary.trace(p,d);
        }
    for(int mask : {3,5,6,7}) for(int signs=0;signs<8;++signs)
        for(double skew : {0.,1.e-5,.003}) {
            Real3 p{},d{};
            for(int h=0;h<3;++h) {
                double s=((signs>>h)&1)?1.:-1.;
                if ((mask>>h)&1) {
                    p[h]=s*(23.+skew*h);
                    d[h]=-s/std::sqrt(mask==7?3.:2.);
                } else p[h]=s*1.217;
            }
            (skew==0.?exact:ordinary).trace(p,d);
        }
    for(int x=-1;x<=1;++x) for(int y=-1;y<=1;++y) for(int z=-1;z<=1;++z) {
        if (!(x||y||z)) continue;
        double unit=1./std::sqrt(x*x+y*y+z*z);
        center.trace({0.,0.,0.},{x*unit,y*unit,z*unit});
    }
    manager->OpenGeometry();
    return {{"ordinary",ordinary.report()},{"simultaneous",exact.report()},{"center",center.report()}};
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==3,"expected n and tagged.json");
    int n=std::stoi(argv[1]);
    require(n==50 || n==100,"unsupported synthetic width");
    auto result=run(argv[2],n);
    std::cout<<"REFERENCE "<<result.dump()<<std::endl;
} catch(std::exception const& error) {
    std::cerr<<"G4 reference check failed: "<<error.what()<<std::endl;
    return 1;
}
