// Host-only Geant4 navigator test. Build and run with reference_geometry.py.
// The historical 50/100 cubic fixtures keep their old arithmetic and output.
// With LAB_CT_GEOMETRY set the grid, spacing and world come from the shared
// geometry and any rectangular anisotropic fixture can be checked.
#include "WaterPhantom.hh"
#include "GridShape.hh"
#include "G4Element.hh"
#include "G4GeometryManager.hh"
#include "G4Navigator.hh"
#include "G4Region.hh"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Cell = std::array<int,3>;
using Vec = G4ThreeVector;
constexpr char const* names[] = {"G4_AIR","G4_WATER","StudioLung030",
                                 "G4_TISSUE_SOFT_ICRP","G4_BONE_CORTICAL_ICRP"};
constexpr double rho[] = {.00120479,1.,.30,1.03,1.92}; // g/cm^3
constexpr double excitation[] = {85.7,78.,75.3,72.3,110.}; // eV
constexpr double half = 150.*mm; // historical cubic fixture only
constexpr double tol = 1.e-8*mm;

void require(bool ok, char const* why) {
    if (!ok) throw std::runtime_error(why);
}

struct Probe {
    studio::GridShape shape;
    bool water;
    bool generic;
    std::array<double,3> world_half;
    G4Navigator nav;
    std::array<G4Material*,5> materials{};
    std::array<int,5> centers{};
    int same{}, different{}, entries{}, exits{}, angular{}, off_center{};
    double max_safety_error{}, max_step_error{}, max_column_error{};
    double pitch; // historical cubic width; only for old output/compat
    Vec last_locate_point{};

    Probe(studio::GridShape s, bool uniform, bool generic_grid,
          std::array<double,3> world, G4VPhysicalVolume* world_vol, G4Region& region)
        : shape(s), water(uniform), generic(generic_grid), world_half(world),
          pitch(300.*mm/s.nx) {
        nav.SetWorldVolume(world_vol);
        auto* grid = world_vol->GetLogicalVolume()->GetDaughter(0)->GetLogicalVolume()->GetDaughter(0);
        auto* param = dynamic_cast<G4PhantomParameterisation*>(grid->GetParameterisation());
        require(param && !param->SkipEqualMaterials(), "missing individual voxel boundaries");
        auto* scanner = param->GetMaterialScanner();
        require(scanner && scanner->GetNumberOfMaterials()==5 && region.GetNumberOfMaterials()==5,
                "material scanner or region is incomplete");
        auto first = region.GetMaterialIterator();
        for (int i=0;i<5;++i) {
            auto* mat = materials[i] = scanner->GetMaterial(i);
            require(mat && mat->GetName()==names[i] && std::find(first,first+5,mat)!=first+5,
                    "wrong material name or missing region material");
            require(std::abs(mat->GetDensity()/(g/cm3)-rho[i]) < 1.e-12, "wrong mass density");
            require(std::abs(mat->GetIonisation()->GetMeanExcitationEnergy()/eV-excitation[i])
                    < 1.e-8, "wrong mean excitation energy");
        }
        // Check the study lung model against the independent NIST ICRP mixture.
        auto* base = G4NistManager::Instance()->FindOrBuildMaterial("G4_LUNG_ICRP");
        auto* lung = materials[2];
        require(base && base->GetNumberOfElements()==9 && lung->GetNumberOfElements()==9,
                "wrong lung element count");
        for (std::size_t i=0;i<9;++i)
            require(base->GetElement(i)->GetZ()==lung->GetElement(i)->GetZ()
                    && std::abs(base->GetFractionVector()[i]-lung->GetFractionVector()[i])<1.e-12,
                    "wrong lung elemental mass fractions");
    }

    int dim(int a) const { return shape.dim(a); }
    double spacing(int a) const { return shape.spacing(a)*mm; }
    double half_mm(int a) const { return shape.half(a)*mm; }

    int code(Cell q) const {
        if (water) return 1;
        return (2*q[0]+3*q[1]+q[2]+q[0]/4+q[1]*q[2]/13)%5;
    }

    Vec center(Cell q) const {
        Vec p;
        for (int a=0;a<3;++a) p[a]=-half_mm(a)+(q[a]+.5)*spacing(a);
        return p;
    }

    G4VPhysicalVolume* locate(Vec const& p, Vec const& d, bool crossing) {
        last_locate_point=p;
        if (crossing) nav.SetGeometricallyLimitedStep();
        return nav.LocateGlobalPointAndSetup(p,&d,crossing,false);
    }

    int cell(G4VPhysicalVolume* pv, Cell q) const {
        int const expected=q[0]+dim(0)*(q[1]+dim(1)*q[2]);
        int const id=code(q);
        if (!pv || pv->GetName()!="CTVoxel" || pv->GetRegularStructureId()!=1
            || pv->GetCopyNo()!=expected || (pv->GetTranslation()-center(q)).mag()>tol
            || pv->GetLogicalVolume()->GetMaterial()!=materials[id]) {
            std::cerr<<"Expected cell "<<q[0]<<','<<q[1]<<','<<q[2]<<" copy "<<expected
                     <<" material "<<names[id];
            if (pv) std::cerr<<", got "<<pv->GetName()<<' '<<pv->GetCopyNo()<<' '
                             <<pv->GetLogicalVolume()->GetMaterial()->GetName();
            std::cerr<<'\n';
            throw std::runtime_error("cell position, order or material mismatch");
        }
        return id;
    }

    void air(G4VPhysicalVolume* pv) const {
        if (!(pv && pv->GetName()=="World" && pv->GetLogicalVolume()->GetMaterial()==materials[0])) {
            std::cerr<<"air check at "<<last_locate_point/mm<<" mm: got "
                     <<(pv ? pv->GetName() : "null")<<'\n';
            throw std::runtime_error("expected world air outside the CT");
        }
    }

    double step(Vec& p, Vec const& d, double expected) {
        double safety=0;
        double const limit=(generic ? 4.*std::max({world_half[0],world_half[1],world_half[2]})
                                    : 650./mm)*mm;
        double length=nav.ComputeStep(p,d,limit,safety);
        double error=std::abs(length-expected);
        if (!(length>0 && error<=tol)) {
            std::cerr<<"At "<<p<<" going "<<d<<" expected "<<expected/mm
                     <<" mm, got "<<length/mm<<" mm\n";
            throw std::runtime_error("wrong boundary distance");
        }
        max_step_error=std::max(max_step_error,error);
        p+=length*d;
        return length;
    }

    void interior(Cell q, Vec const& p, Vec const& d, double distance) {
        cell(locate(p,d,false),q);
        double error=std::abs(nav.ComputeSafety(p)-distance);
        require(error<=1.e-9*mm, "wrong off-center voxel safety");
        max_safety_error=std::max(max_safety_error,error);
        ++off_center;
    }

    void interiors() {
        Vec d(1.,0.,0.);
        int const nx=dim(0),ny=dim(1),nz=dim(2);
        for (int x=0;x<nx;++x) for (int y=0;y<ny;++y) for (int z=0;z<nz;++z) {
            Cell q{x,y,z};
            auto p=center(q);
            ++centers[cell(locate(p,d,false),q)];
            double const nearest=0.5*std::min({spacing(0),spacing(1),spacing(2)});
            require(std::abs(nav.ComputeSafety(p)-nearest)<=tol, "wrong cell-center safety");
        }
        for (int i=0;i<5;++i)
            require(centers[i]>0 || (water && i!=1), "missing center material");

        // Off-axis points, nearly at corners, and both sides of sampled
        // faces. Avoid ambiguous ties by staying well beyond surface tolerance.
        for (int j=0;j<nx;++j) for (int k=0;k<ny;++k) {
            Cell q{j,k,(17*j+11*k)%nz};
            for (auto f : {Vec(.23,.41,.83),Vec(.999999,.000003,.000002)}) {
                auto p=center(q);
                double dist=spacing(0);
                for (int a=0;a<3;++a) {
                    p[a]+=(f[a]-.5)*spacing(a);
                    dist=std::min(dist,std::min(f[a],1.-f[a])*spacing(a));
                }
                interior(q,p,d,dist);
            }
        }
        for (int a=0;a<3;++a) {
            int const da=dim(a),db=dim((a+1)%3),dc=dim((a+2)%3);
            double const inset=1.e-6*spacing(a);
            for (int j=0;j<db;++j) for (int k=0;k<=da;++k) {
                Cell q{};
                q[(a+1)%3]=j;
                q[(a+2)%3]=(7*j+3*k+a)%dc;
                for (int sign : {-1,1}) {
                    Vec dir;
                    dir[a]=-sign;
                    auto p=center(q);
                    p[a]=-half_mm(a)+k*spacing(a)+sign*inset;
                    q[a]=k-(sign<0);
                    if (q[a]<0 || q[a]>=da) air(locate(p,dir,false));
                    else interior(q,p,dir,inset);
                }
            }
        }
        unsigned long long const expected=2ULL*nx*ny
            +2ULL*(static_cast<unsigned long long>(nx)*ny
                   +static_cast<unsigned long long>(ny)*nz
                   +static_cast<unsigned long long>(nz)*nx);
        require(static_cast<unsigned long long>(off_center)==expected,
                "missing off-center points");
    }

    // Every column in both directions. Include entrance from world air and
    // exit to it, even if the boundary voxel is also filled with air.
    void columns() {
        int const nx=dim(0),ny=dim(1),nz=dim(2);
        unsigned long long expected_entries=0,expected_transitions=0;
        for (int a=0;a<3;++a) {
            unsigned long long const db=dim((a+1)%3),dc=dim((a+2)%3);
            expected_entries+=2ULL*db*dc;
            expected_transitions+=2ULL*db*dc*(dim(a)-1);
        }
        for (int a=0;a<3;++a) for (int sign : {-1,1}) {
            int const da=dim(a),db=dim((a+1)%3),dc=dim((a+2)%3);
            for (int j=0;j<db;++j) for (int k=0;k<dc;++k) {
                Cell q{};
                q[(a+1)%3]=j;
                q[(a+2)%3]=k;
                Vec d, p=center(q);
                d[a]=sign;
                p[a]=-sign*(half_mm(a)+mm);
                air(locate(p,d,false));
                step(p,d,mm);
                ++entries;
                int previous=-1;
                for (int i=0;i<da;++i) {
                    q[a]=sign>0 ? i : da-1-i;
                    int id=cell(locate(p,d,true),q);
                    if (i) {
                        if (id==previous) ++same;
                        else ++different;
                    }
                    previous=id;
                    step(p,d,spacing(a));
                }
                air(locate(p,d,true));
                ++exits;
                step(p,d,(world_half[a]-shape.half(a))*mm);
                require(!locate(p,d,true), "missed world exit");
            }
        }
        require(static_cast<unsigned long long>(entries)==expected_entries
                && exits==entries && same+different==static_cast<int>(expected_transitions)
                && same>0 && (water ? different==0 : different>0), "missing face coverage");
    }

    // Same angles and offset as rect/safety_probe.cc. Construct the analytic
    // intersections separately from Geant4, in physical millimetres.
    void rays() {
        double const worldmax=std::max({world_half[0],world_half[1],world_half[2]});
        for (int i=0;i<24;++i) {
            double angle=(i+.5)*std::acos(-1.)/12.;
            Vec d(std::sin(angle),0.,std::cos(angle));
            Vec const base(4.15*mm,1.43*mm,3.19*mm);
            double travel;
            if (generic) {
                travel=1.e30;
                for (int a : {0,2})
                    if (d[a]!=0.)
                        travel=std::min(travel,
                                        (world_half[a]-mm-std::abs(base[a]))/std::abs(d[a]));
            } else {
                travel=260.*mm;
            }
            Vec start=base-travel*d;
            double begin=0., end=generic ? (4.*worldmax+20.*mm) : 650.*mm;
            for (int a : {0,2}) {
                double const lo=-half_mm(a), hi=half_mm(a);
                double u=(lo-start[a])/d[a], v=(hi-start[a])/d[a];
                begin=std::max(begin,std::min(u,v));
                end=std::min(end,std::max(u,v));
            }
            require(begin>0. && end>begin, "invalid reference ray");
            std::vector<double> cuts{begin,end};
            for (int a : {0,2}) for (int j=1;j<dim(a);++j) {
                double t=(-half_mm(a)+j*spacing(a)-start[a])/d[a];
                if (t>begin && t<end) cuts.push_back(t);
            }
            std::sort(cuts.begin(),cuts.end());
            Vec p=start;
            air(locate(p,d,false));
            step(p,d,begin);
            double actual=0, expected=0;
            for (std::size_t j=1;j<cuts.size();++j) {
                Vec mid=start+(.5*(cuts[j]+cuts[j-1]))*d;
                Cell q{};
                for (int a=0;a<3;++a)
                    q[a]=static_cast<int>(std::floor((mid[a]+half_mm(a))/spacing(a)));
                auto* pv=locate(p,d,true);
                cell(pv,q);
                double density=pv->GetLogicalVolume()->GetMaterial()->GetDensity()/(g/cm3);
                double length=cuts[j]-cuts[j-1];
                actual+=density*step(p,d,length)/cm;
                expected+=rho[code(q)]*length/cm;
                ++angular;
            }
            air(locate(p,d,true));
            require(std::abs(actual-expected)<1.e-9, "wrong integrated column density");
            max_column_error=std::max(max_column_error,std::abs(actual-expected));
        }
        if (!generic)
            require(angular==(shape.nx==50 ? 1726 : 3452), "incomplete angle coverage");
        else
            require(angular>0, "incomplete angle coverage");
    }

    void run() {
        interiors();
        columns();
        rays();
        std::cout<<"REFERENCE ";
        if (generic)
            std::cout<<"nx="<<dim(0)<<" ny="<<dim(1)<<" nz="<<dim(2)
                     <<" spacing_mm="<<shape.dx<<","<<shape.dy<<","<<shape.dz;
        else
            std::cout<<"n="<<dim(0);
        std::cout<<" fixture="<<(water ? "water" : "mixed")<<" centers=";
        for (int i=0;i<5;++i) std::cout<<(i ? "," : "")<<centers[i];
        std::cout<<" off_center="<<off_center<<" same="<<same<<" different="<<different
                 <<" entries="<<entries
                 <<" exits="<<exits<<" ray_segments="<<angular<<std::setprecision(8)
                 <<" max_safety_error_mm="<<max_safety_error/mm
                 <<" max_step_error_mm="<<max_step_error/mm
                 <<" max_column_error_g_cm2="<<max_column_error<<'\n';
    }
};
} // namespace

int main(int argc, char** argv) try {
    require(studio::is_ct(), "use reference_geometry.py");
    auto const& geo=studio::geometry();
    bool const generic=studio::has_ct_geometry_file() && geo.native;
    std::string kind;
    studio::GridShape shape;
    std::array<double,3> world_half{300.,300.,300.};
    if (generic) {
        require(argc==2, "use reference_geometry.py (native)");
        kind=argv[1];
        require(kind=="mixed" || kind=="water", "unsupported fixture");
        shape=geo.grid;
        for (int a=0;a<3;++a) world_half[a]=geo.world_half[a];
    } else {
        require(argc==3, "use reference_geometry.py");
        int const n=std::stoi(argv[1]);
        kind=argv[2];
        require((n==50 || n==100) && (kind=="mixed" || kind=="water"), "unsupported fixture");
        shape=studio::GridShape::cubic(n);
    }
    WaterPhantom detector(true);
    auto* world=detector.Construct();
    G4Region region("SyntheticReference");
    region.AddRootLogicalVolume(world->GetLogicalVolume());
    region.UpdateMaterialList();
    auto* geometry=G4GeometryManager::GetInstance();
    geometry->CloseGeometry();
    Probe(shape,kind=="water",generic,world_half,world,region).run();
    geometry->OpenGeometry();
    region.RemoveRootLogicalVolume(world->GetLogicalVolume());
    return 0;
} catch(std::exception const& error) {
    std::cerr<<"CPU CT geometry failure: "<<error.what()<<'\n';
    return 1;
}
