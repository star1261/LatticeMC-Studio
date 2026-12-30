// Reuses the frozen lab oracle so the rejected v1 rays stay identical.
#include "lab_oracle.hh"
#include "celeritas/geo/CoreGeoTrackView.hh"
#include "celeritas/field/LinearPropagator.hh"
#include "Guard.hh"
#include "G4PhantomParameterisation.hh"
#include <type_traits>
#include <iomanip>

namespace {
static_assert(std::is_same_v<CoreGeoTrackView,OrangeTrackView>);

void require_near(double x,double y,char const* why) {
    if (!(std::abs(x-y)<tol))
        throw std::runtime_error(std::string(why)+" got "+std::to_string(x)
                                 +" expected "+std::to_string(y));
}

void check_path(CoreGeoTrackView const& t) {
    // In this oracle the canonical volume IDs equal the placement IDs.
    // The separate full regression uses unrelated volume/placement IDs.
    unsigned id=t.volume_id().get();
    unsigned depth=id==0?0:id==2?1:2;
    require(t.volume_level().get()==depth,"canonical depth");
    unsigned levels=0;
    t.foreach_volume_path([&](VolumeLevelId level,VolumeInstanceId vi) {
        unsigned expected=level.get()==0?0:level.get()==1?2:id;
        require(level.get()==depth-levels && vi.get()==expected,"canonical ancestry");
        ++levels;
    });
    require(levels==depth+1,"missing ancestor");
}

void check_cell(CoreGeoTrackView const& t,G4PhantomParameterisation& g4,int n) {
    require(!t.failed() && !t.is_outside() && t.univ_level()==UnivLevelId{2},
            "missing voxel hierarchy");
    auto d=t.dir();
    int copy=g4.GetReplicaNo(g4point(t.pos()),{d[0],d[1],d[2]});
    int x=copy%n,y=copy/n%n,z=copy/(n*n);
    int flat=(x*n+y)*n+z; // G4 copies are x-fastest, ORANGE cells z-fastest.
    require(t.make_lsa(UnivLevelId{1}).vol()==id_cast<LocalVolumeId>(flat),
            "wrong voxel relative to G4PhantomParameterisation");
    unsigned code=medium(x,y,z);
    require(t.volume_id()==VolumeId{code+1} &&
            t.volume_instance_id()==VolumeInstanceId{code+1} &&
            t.impl_volume_id()==id_cast<ImplVolumeId>(n*n*n+4+2*code),
            "wrong terminal material mapping");
    check_path(t);
}

// This is the actual field-free propagator used by Celeritas. It advances
// position and surface status but leaves the old material until crossing.
void boundary(CoreGeoTrackView& t, double expected) {
    auto old=t.impl_volume_id();
    auto result=LinearPropagator{t}(125.);
    require(result.boundary && t.geo_status()==GeoStatus::boundary_inc
            && old==t.impl_volume_id() && t.impl_surface_id(),"entering boundary state");
    require_near(result.distance,expected,"boundary distance");
    auto normal=t.normal();
    require(dot_product(normal,t.dir())>0.,"incident normal");
}

void cross(CoreGeoTrackView& t) {
    t.cross_boundary();
    require(!t.failed() && t.geo_status()==GeoStatus::boundary_out
            && t.impl_surface_id(),"post-crossing state");
}

Real3 unit(int a,int b,int c) {
    double length=std::sqrt(a*a+b*b+c*c);
    return {a/length,b/length,c/length};
}

Json states(CoreGeoTrackView& t,CoreGeoTrackView& secondary,Boxes& boxes,int n) {
    G4PhantomParameterisation g4;
    double pitch=30./n;
    g4.SetVoxelDimensions(.5*pitch*cm,.5*pitch*cm,.5*pitch*cm);
    g4.SetNoVoxels(n,n,n);
    g4.SetSkipEqualMaterials(false);
    g4.BuildContainerSolid(&boxes.ct);
    int centers=0,turns=0,copies=0,full=0,outer=0,capped=0;
    double inv=1./std::sqrt(3.);
    // 26 exact initial directions, including tangential components on the
    // grid planes. Reorient a track at a three-plane corner before crossing.
    for (int a=-1;a<=1;++a) for (int b=-1;b<=1;++b) for (int c=-1;c<=1;++c) {
        if (!(a||b||c)) continue;
        auto d=unit(a,b,c);
        t=GeoTrackInitializer{{0.,0.,0.},d};
        require(t.geo_status()==GeoStatus::boundary_out,"exact-face initialization");
        check_cell(t,g4,n);
        ++centers;
        for (int mask=0;mask<8;++mask) {
            Real3 start{},dir{};
            for (int i=0;i<3;++i) {
                dir[i]=((mask>>i)&1)?inv:-inv;
                start[i]=-.4*pitch*dir[i];
            }
            t=GeoTrackInitializer{start,dir};
            auto old=t.make_lsa(UnivLevelId{1}).vol();
            boundary(t,.4*pitch);
            t.set_dir(d);
            require(t.make_lsa(UnivLevelId{1}).vol()==old,"changed material prematurely");
            cross(t);
            check_cell(t,g4,n);
            ++turns;
            secondary=GeoTrackInitializer{t.pos(),dir,TrackSlotId{0}};
            check_cell(secondary,g4,n);
            check_cell(t,g4,n);
            // A killed parent's first secondary may reuse this same slot.
            secondary=GeoTrackInitializer{secondary.pos(),d,TrackSlotId{1}};
            check_cell(secondary,g4,n);
            copies+=2;
            auto short_step=LinearPropagator{t}(.25*pitch);
            require(!short_step.boundary && !t.is_on_boundary(),"short step after turn");
            check_cell(t,g4,n);
        }
    }
    // Full diagonal transits. Compare every implementation cell after
    // crossing directly against Geant4's parameterisation, not only its ID.
    for (int axes : {3,5,6,7}) for (int signs=0;signs<8;++signs) {
        Real3 p{},d{};
        double factor=std::sqrt(axes==7?3.:2.);
        for (int i=0;i<3;++i) {
            double s=((signs>>i)&1)?1.:-1.;
            if ((axes>>i)&1) {p[i]=s*23.;d[i]=-s/factor;}
            else p[i]=s*1.217;
        }
        t=GeoTrackInitializer{p,d};
        require(t.volume_id()==air,"initial air");
        check_path(t);
        boundary(t,8.*factor);
        cross(t);
        for (int i=0;i<n;++i) {
            check_cell(t,g4,n);
            boundary(t,pitch*factor);
            cross(t);
            ++full;
        }
        require(t.volume_id()==air,"missing air after CT exit");
        check_path(t);
        boundary(t,15.*factor);
        cross(t);
        require(t.is_outside(),"missing world exit");
    }
    // Outer corner direction changes, ranging from full reflection to a
    // partial turn. The post-step velocity determines CT vs external air.
    for (int m=0;m<8;++m) for (int j=0;j<8;++j) {
        Real3 p{},d{},newdir{};
        for (int i=0;i<3;++i) {
            double s=((m>>i)&1)?1.:-1.;
            p[i]=s*23.;
            d[i]=-s*inv;
            newdir[i]=((j>>i)&1)?inv:-inv;
        }
        t=GeoTrackInitializer{p,d};
        boundary(t,8./inv);
        t.set_dir(newdir);
        cross(t);
        if ((m^j)==7) check_cell(t,g4,n);
        else require(t.volume_id()==air,"entered CT despite outward component");
        auto move=LinearPropagator{t}(.001);
        require(!move.boundary && !t.failed(),"zero step at outer corner");
        ++outer;
    }
    // A cap equal to the intersection must keep the boundary flag; a
    // shorter cap must not. A displacement changes every stored position.
    for (int k=1;k<n;++k) {
        Real3 p{(k-.5)*pitch-15.,.375*pitch,.25*pitch};
        t=GeoTrackInitializer{p,ex};
        double dist=t.find_next_step(1.).distance;
        auto shorter=t.find_next_step(.5*dist);
        require(!shorter.boundary && !t.next_impl_surface_id(),"truncated step on boundary");
        auto equal=t.find_next_step(dist);
        require(equal.boundary && t.next_impl_surface_id(),"lost boundary at exact cap");
        t.move_internal(.25*dist);
        auto moved=t.pos();
        moved[2]+=.02*pitch;
        t.move_internal(moved);
        for (unsigned h=0;h<3;++h)
            require(t.make_lsa(UnivLevelId{h}).pos()==moved,"displacement transform");
        boundary(t,.75*dist);
        t.set_dir({-1.,0.,0.});
        require(t.geo_status()==GeoStatus::boundary_out,"reflection status");
        cross(t);
        check_cell(t,g4,n);
        ++capped;
    }
    // These miss the box, including an exact tangent and a corner touch.
    for (int sign : {-1,1}) {
        Real3 p{-23.,sign*15.,.125};
        t=GeoTrackInitializer{p,ex};
        require(!t.is_on_boundary() && t.volume_id()==air,"tangent start");
        boundary(t,boxes.ray(p,ex));
        cross(t);
        require(t.is_outside(),"false tangent entry");
        p={-23.,sign*7.,.125};
        auto d=unit(1,sign,0);
        t=GeoTrackInitializer{p,d};
        boundary(t,boxes.ray(p,d));
        cross(t);
        require(t.is_outside(),"false corner touch");
    }
    return {{"initial_directions",centers},{"corner_turns",turns},{"secondary_copies",copies},
            {"diagonal_cell_checks",full},{"outer_corner_turns",outer},
            {"caps_and_reflections",capped},{"tangencies",4}};
}

Json inspect(char const* file,int n,bool enabled,Boxes& boxes) {
    auto geo=OrangeParams::from_json(file,model());
    auto const& p=geo->host_ref();
    require(p.rect_arrays.size()==1 && p.simple_units.size()==6
            && p.volume_ids.size()==unsigned(n*n*n+13) && !geo->supports_safety(),
            "geometry changed");
    StateDataStore<OrangeStateData,MemSpace::host> state(p,2);
    CoreGeoTrackView t(p,state.ref(),TrackSlotId{0});
    CoreGeoTrackView secondary(p,state.ref(),TrackSlotId{1});
    require(t.studio_ct_exact()==enabled,"wrong navigator dispatch");
    Json result={{"n",n},{"enabled",enabled},{"shell",shell(t,boxes,n)},
                 {"inside",inside(t,n)},{"navigation",rays(t,boxes,n)}};
    if (enabled) result["state_checks"]=states(t,secondary,boxes,n);
    return result;
}

// Native-grid host checks: independent per-axis geometry, anisotropy,
// non-cubic world/phantom, exact faces and oblique rays.  The old 50/100
// checks above remain the archived byte-level regression.
void near_native(double a,double b,double tol,char const* why) {
    if (!(std::abs(a-b)<=tol))
        throw std::runtime_error(std::string(why)+" got "+std::to_string(a)
                                 +" expected "+std::to_string(b));
}

std::shared_ptr<VolumeParams> density_model(unsigned count) {
    require(count>=5 && count<=256,"density fixture count");
    inp::Volumes v;
    char const* names[]={"World","AirInsert","Water","LungInsert","SoftInsert","BoneInsert"};
    v.world=air;
    v.volumes.resize(count+1);
    v.volume_instances.resize(count+1);
    for(unsigned i=0;i<=count;++i) {
        auto& vol=v.volumes[i];
        std::string name=i<6 ? names[i] : "DensityCell"+std::to_string(i-1);
        vol.label=Label{name};
        vol.material=GeoMatId{i?i-1:0};
        auto& vi=v.volume_instances[i];
        vi.label=vol.label;
        vi.volume=VolumeId{i};
        if(i) v.volumes[i==2?0:2].children.push_back(VolumeInstanceId{i});
    }
    return std::make_shared<VolumeParams>(v);
}

Json native_check(char const* file,int nx,int ny,int nz,
                  double sx_mm,double sy_mm,double sz_mm,unsigned count=5) {
    using Nav=detail::StudioCtNav;
    auto geo=OrangeParams::from_json(file,count==5?model():density_model(count));
    auto medium=[=](int x,int y,int z)->unsigned {
        if(count==5) return (2*x+3*y+z+x/4+y*z/13)%5;
        return (x*ny*nz+y*nz+z)%count;
    };
    auto const& p=geo->host_ref();
    std::size_t const N=std::size_t(nx)*std::size_t(ny)*std::size_t(nz);
    require(p.rect_arrays.size()==1 && p.simple_units.size()==count+1
            && geo->impl_volumes().size()==N+3+2*count && !geo->supports_safety(),
            "native geometry shape");
    studio_ct_nav::validate_geometry(*geo);
    require(studio_ct_nav::is_generic(*geo),"native GENERIC marker");
    StateDataStore<OrangeStateData,MemSpace::host> state(p,1);
    CoreGeoTrackView t(p,state.ref(),TrackSlotId{0});
    require(t.studio_ct_exact(),"native exact dispatch");
    Nav nav{t};
    int dim[3]={nx,ny,nz};
    double half[3]={nx*sx_mm/20.0,ny*sy_mm/20.0,nz*sz_mm/20.0};
    double spacing[3]={2*half[0]/nx,2*half[1]/ny,2*half[2]/nz};
    double world[3]={half[0]+15.,half[1]+15.,half[2]+15.};
    double edge_error=0.;
    for (int a=0;a<3;++a) {
        require(nav.dim(a)==dim[a],"native dim accessor");
        near_native(nav.half(a),half[a],1.e-12,"native half accessor");
        for (int k=0;k<=dim[a];++k) {
            double expected=double(2*k-dim[a])*half[a]/dim[a];
            edge_error=std::max(edge_error,std::abs(nav.edge(a,k)-expected));
        }
    }
    require(edge_error<1.e-13,"native edge accessor");

    int centers=0; double safety_error=0.;
    for (int x=0;x<nx;++x) for (int y=0;y<ny;++y) for (int z=0;z<nz;++z) {
        Real3 c{-half[0]+(x+.5)*spacing[0],-half[1]+(y+.5)*spacing[1],
                -half[2]+(z+.5)*spacing[2]};
        t=GeoTrackInitializer{c,ex};
        require(!t.failed() && t.univ_level()==UnivLevelId{2},"native centre hierarchy");
        unsigned flat=unsigned((x*ny+y)*nz+z);
        require(t.make_lsa(UnivLevelId{1}).vol()==id_cast<LocalVolumeId>(flat),
                "native centre cell");
        unsigned code=medium(x,y,z);
        require(t.volume_id()==VolumeId{code+1}
                && t.volume_instance_id()==VolumeInstanceId{code+1}
                && t.impl_volume_id()==id_cast<ImplVolumeId>(N+4+2*code),
                "native terminal material");
        check_path(t);
        double expect=.5*std::min(spacing[0],std::min(spacing[1],spacing[2]));
        safety_error=std::max(safety_error,std::abs(t.find_safety(65.)-expect));
        ++centers;
    }
    require(safety_error<1.e-9,"native centre safety");

    // Full columns from external air, through every x/y/z cell and out.
    int columns=0; double step_error=0.;
    auto mid=[](int n,double h,double s){return -h+(n/2+.5)*s;};
    for (int a=0;a<3;++a) {
        int b=(a+1)%3,c=(a+2)%3;
        Real3 start{},dir{};
        start[a]=-world[a]+1.;
        start[b]=mid(dim[b],half[b],spacing[b]);
        start[c]=mid(dim[c],half[c],spacing[c]);
        dir[a]=1.;
        t=GeoTrackInitializer{start,dir};
        require(!t.failed() && !t.is_outside() && t.volume_id()==air,
                "native column start");
        auto step=t.find_next_step(125.);
        double enter=world[a]-1.-half[a];
        require(step.boundary,"native column entry boundary");
        step_error=std::max(step_error,std::abs(step.distance-enter));
        t.move_to_boundary(step.distance); t.cross_boundary();
        for (int i=0;i<dim[a];++i) {
            int ijk[3]{}; ijk[a]=i; ijk[b]=dim[b]/2; ijk[c]=dim[c]/2;
            unsigned flat=unsigned((ijk[0]*ny+ijk[1])*nz+ijk[2]);
            if(t.univ_level()!=UnivLevelId{2} ||
                    t.make_lsa(UnivLevelId{1}).vol()!=id_cast<LocalVolumeId>(flat)) {
                std::cerr << std::setprecision(17) << "axis=" << a << " i=" << i
                          << " expected=" << flat << " level=" << t.univ_level().get()
                          << " position=" << t.pos()[a] << " edge=" << nav.edge(a,0)
                          << " half=" << nav.half(a);
                if(t.univ_level()==UnivLevelId{2})
                    std::cerr << " actual=" << t.make_lsa(UnivLevelId{1}).vol().unchecked_get();
                std::cerr << std::endl;
                throw std::runtime_error("native column cell");
            }
            unsigned code=medium(ijk[0],ijk[1],ijk[2]);
            require(t.volume_id()==VolumeId{code+1}
                    && t.impl_volume_id()==id_cast<ImplVolumeId>(N+4+2*code),
                    "native column material");
            step=t.find_next_step(125.);
            require(step.boundary,"native column cell boundary");
            step_error=std::max(step_error,std::abs(step.distance-spacing[a]));
            t.move_to_boundary(step.distance); t.cross_boundary();
        }
        require(!t.is_outside() && t.volume_id()==air,"native column external air");
        step=t.find_next_step(125.);
        step_error=std::max(step_error,std::abs(step.distance-(world[a]-half[a])));
        require(step.boundary,"native column world boundary");
        t.move_to_boundary(step.distance); t.cross_boundary();
        require(t.is_outside(),"native column world exit");
        ++columns;
    }
    require(step_error<1.e-9,"native column steps");

    // Exact internal-face initialisation picks the direction-selected cell.
    int faces=0;
    for (int a=0;a<3;++a) {
        int b=(a+1)%3,c=(a+2)%3;
        Real3 base{};
        base[b]=mid(dim[b],half[b],spacing[b]);
        base[c]=mid(dim[c],half[c],spacing[c]);
        base[a]=(2*1-dim[a])*half[a]/dim[a];
        for (int sign : {-1,1}) {
            Real3 d{}; d[a]=sign;
            t=GeoTrackInitializer{base,d};
            require(t.univ_level()==UnivLevelId{2},"native face hierarchy");
            int ijk[3]{}; ijk[b]=dim[b]/2; ijk[c]=dim[c]/2;
            ijk[a]=sign>0?1:0;
            unsigned flat=unsigned((ijk[0]*ny+ijk[1])*nz+ijk[2]);
            require(t.make_lsa(UnivLevelId{1}).vol()==id_cast<LocalVolumeId>(flat),
                    "native face direction");
            ++faces;
        }
    }

    // Oblique rays in both XZ/YZ-like planes (all components nonzero), using
    // independent analytic plane intersections. No simultaneous ties here.
    int oblique=0; double oblique_error=0.;
    for (int signs=0;signs<8;++signs) {
        Real3 u{((signs&1)?1.:-1.)*1.0,((signs&2)?1.:-1.)*.83,
                ((signs&4)?1.:-1.)*1.3};
        double len=std::sqrt(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]);
        Real3 d{u[0]/len,u[1]/len,u[2]/len};
        // Start inside the world but outside the (possibly large) phantom.
        double reach=1.e30;
        for (int a=0;a<3;++a)
            reach=std::min(reach,(world[a]-.5)/std::fabs(d[a]));
        double start_along=.95*reach;
        // Preserve the archived reference rays when they fit. For very small
        // CTs, keep the offset point inside the central half of every axis.
        // Otherwise a fixed 2.3 mm offset can miss the whole phantom.
        double scale=std::min({1.,half[0]/.26,half[1]/.34,half[2]/.46});
        Real3 p{-start_along*d[0]+.13*scale,-start_along*d[1]-.17*scale,
                -start_along*d[2]+.23*scale};
        double lo=0.,hi=1.e30;
        for (int a=0;a<3;++a) {
            double t1=(-half[a]-p[a])/d[a],t2=(half[a]-p[a])/d[a];
            lo=std::max(lo,std::min(t1,t2)); hi=std::min(hi,std::max(t1,t2));
        }
        double world_exit=1.e30;
        for (int a=0;a<3;++a)
            world_exit=std::min(world_exit,
                ((d[a]>0.?world[a]:-world[a])-p[a])/d[a]);
        require(0.<lo && lo<hi && hi<world_exit,"native oblique reference empty");
        t=GeoTrackInitializer{p,d};
        require(!t.failed() && !t.is_outside() && t.volume_id()==air,
                "native oblique start");
        std::vector<double> cuts{lo,hi};
        for (int a=0;a<3;++a) for (int k=1;k<dim[a];++k) {
            double tcut=(((2.*k-dim[a])*half[a]/dim[a])-p[a])/d[a];
            if (tcut>lo+1.e-10 && tcut<hi-1.e-10) cuts.push_back(tcut);
        }
        std::sort(cuts.begin(),cuts.end());
        auto cross_to=[&](double dist) {
            auto step=t.find_next_step(125.);
            if (!step.boundary || !(std::abs(step.distance-dist)<1.e-8))
                throw std::runtime_error("native oblique step");
            oblique_error=std::max(oblique_error,std::abs(step.distance-dist));
            t.move_to_boundary(step.distance); t.cross_boundary();
        };
        auto step=t.find_next_step(125.);
        if (!step.boundary || std::abs(step.distance-lo)>1.e-8)
            throw std::runtime_error("native oblique entry");
        oblique_error=std::max(oblique_error,std::abs(step.distance-lo));
        t.move_to_boundary(step.distance); t.cross_boundary();
        for (std::size_t j=1;j<cuts.size();++j) {
            double m=.5*(cuts[j-1]+cuts[j]);
            int ijk[3]; bool ok=true;
            for (int a=0;a<3;++a) {
                double q=p[a]+m*d[a];
                ijk[a]=int(std::floor((q+half[a])/spacing[a]));
                ok=ok && ijk[a]>=0 && ijk[a]<dim[a];
            }
            require(ok,"native oblique reference cell");
            unsigned flat=unsigned((ijk[0]*ny+ijk[1])*nz+ijk[2]);
            unsigned code=medium(ijk[0],ijk[1],ijk[2]);
            require(t.univ_level()==UnivLevelId{2}
                    && t.make_lsa(UnivLevelId{1}).vol()==id_cast<LocalVolumeId>(flat)
                    && t.volume_id()==VolumeId{code+1},
                    "native oblique cell");
            cross_to(cuts[j]-cuts[j-1]);
        }
        require(!t.is_outside() && t.volume_id()==air,"native oblique exit air");
        auto last=t.find_next_step(125.);
        require(last.boundary && std::abs(last.distance-(world_exit-hi))<1.e-8,
                "native oblique world exit distance");
        t.move_to_boundary(last.distance); t.cross_boundary();
        require(t.is_outside(),"native oblique world exit");
        ++oblique;
    }
    return {{"shape",{nx,ny,nz}},{"spacing_mm",{sx_mm,sy_mm,sz_mm}},
            {"centres",centers},{"columns",columns},{"face_ties",faces},
            {"oblique",oblique},{"max_edge_error_cm",edge_error},
            {"max_safety_error_cm",safety_error},
            {"max_step_error_cm",std::max(step_error,oblique_error)},
            {"max_oblique_extra_error_cm",oblique_error}};
}
} // namespace

int main(int argc,char** argv) try {
    if ((argc==10 || argc==11) && std::string(argv[1])=="native") {
        require(!celeritas::device(),"expected host only");
        std::ifstream maps("/proc/self/maps");
        bool found=false;
        for(std::string line;std::getline(maps,line);) if(line.find("liborange.so")!=std::string::npos) {
            require(line.substr(line.find_last_of(' ')+1)==argv[9],"wrong ORANGE library");
            found=true;
        }
        require(found,"missing ORANGE");
        auto result=native_check(argv[8],std::stoi(argv[2]),std::stoi(argv[3]),
                                 std::stoi(argv[4]),std::stod(argv[5]),
                                 std::stod(argv[6]),std::stod(argv[7]),argc==11 ? std::stoul(argv[10]) : 5u);
        std::cout<<"NATIVE_RESULT "<<result.dump()<<std::endl;
        return 0;
    }
    require(argc==5,"expected n, original, tagged, liborange.so");
    require(!celeritas::device(),"expected host only");
    std::ifstream maps("/proc/self/maps");
    bool found=false;
    for(std::string line;std::getline(maps,line);) if(line.find("liborange.so")!=std::string::npos) {
        require(line.substr(line.find_last_of(' ')+1)==argv[4],"wrong ORANGE library");
        found=true;
    }
    require(found,"missing ORANGE");
    int n=std::stoi(argv[1]);
    require(n==50||n==100,"fixture shape");
    Boxes boxes;
    auto old=inspect(argv[2],n,false,boxes);
    auto trial=inspect(argv[3],n,true,boxes);
    std::cout<<"NAV_RESULT "<<Json::array({old,trial}).dump()<<std::endl;
} catch(std::exception const& err) {
    std::cerr<<"Geometry check failed: "<<err.what()<<std::endl;
    return 1;
}
