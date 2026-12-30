// Included inside namespace celeritas, after the real OrangeTrackView declaration.
// Studio's specialized, opt-in CT navigator. Its state lives entirely in
// OrangeStateData, including the canonical daughter/volume mapping.
//
// The historical 50^3 / 100^3 cubic geometry (root flags 0x5a15) keeps the
// original arithmetic below bit for bit.  The native writer sets the extra
// GENERIC marker bit (root flags 0x5b15); that branch reads each axis' half
// extent from the authored world surfaces and its cell count from the
// rectarray, so non-cubic grids use independent x/y/z edges and a non-cubic
// world.  All geometry values below are native Celeritas centimetres.
namespace detail {
struct StudioCtNav {
    using View = OrangeTrackView;
    using Level = UnivLevelId;
    using Local = LocalVolumeId;
    using Surface = LocalSurfaceId;
    using Params = View::ParamsRef;
    static constexpr logic_int marker = 0x5a10;
    static constexpr logic_int generic_marker = 0x100;
    static constexpr real_type phantom = 15.; // native cm (historical cubic)
    static constexpr real_type world = 30.;
    static constexpr real_type roundoff = 64 * 2.2204460492503131e-16;
    static_assert(sizeof(real_type)==8, "CT navigation requires double precision");

    View& v;
    RectArrayRecord const& grid;
    int n;                    // historical cubic width (also kept for old API users)
    bool generic;
    int dims_[3];
    real_type half_[3];       // phantom half extent per axis, cm
    real_type world_[3];      // world half extent per axis, cm

    static inline CELER_FUNCTION logic_int root_flags(Params const& p) {
        auto const& root=p.simple_units[SimpleUnitId{0}];
        return p.volume_records[root.volumes[Local{0}]].flags;
    }

    static inline CELER_FUNCTION bool active(Params const& p) {
        if (p.rect_arrays.size()!=1 || p.simple_units.size()!=6
            || p.volume_records.size()!=13 || p.scalars.num_univ_levels!=3) return false;
        auto const& root=p.simple_units[SimpleUnitId{0}];
        if (root.volumes.size()!=3) return false;
        auto const& r=p.rect_arrays[RectArrayId{0}];
        auto flags=root_flags(p);
        if (flags==(marker|0x5)) {
            auto width=r.dims[0];
            return (width==50 || width==100)
                && r.dims[1]==width && r.dims[2]==width
                && r.daughters.size()==width*width*width;
        }
        if (flags==(marker|generic_marker|0x5)) {
            unsigned long long total=1;
            for (int a=0;a<3;++a) {
                auto count=r.dims[a];
                if (count<3 || count>1000000u) return false;
                total*=count;
                if (total>2000000000ull) return false;
            }
            return r.daughters.size()==total
                && p.volume_instance_ids.size()==total+13
                && p.volume_ids.size()==total+13;
        }
        return false;
    }

    explicit inline CELER_FUNCTION StudioCtNav(View& view)
        : v(view),grid(view.params_.rect_arrays[RectArrayId{0}]),
          n(int(grid.dims[0])),generic((root_flags(view.params_)&generic_marker)!=0) {
        for (int a=0;a<3;++a) dims_[a]=int(grid.dims[a]);
        if (generic) {
            for (int a=0;a<3;++a) {
                half_[a]=surface_coord(7+2*a);
                world_[a]=surface_coord(1+2*a);
            }
        } else {
            for (int a=0;a<3;++a) {half_[a]=phantom; world_[a]=world;}
        }
    }

    // Positive authored phantom/world plane coordinates (cm), read from the
    // root SimpleUnit: local surfaces 0..5 are World, 6..11 are the phantom.
    inline CELER_FUNCTION real_type surface_coord(int sid) const {
        auto const& p=v.params_;
        auto const& s=p.simple_units[SimpleUnitId{0}].surfaces;
        return p.reals[p.real_ids[s.data_offsets[id_cast<Surface>(sid)]]];
    }

    // Public geometry accessors used by the generic callers (Woodcock etc.).
    // All values are in cm; edge(a,0)=-half(a), edge(a,dim(a))=+half(a).
    inline CELER_FUNCTION int dim(int a) const { return dims_[a]; }
    inline CELER_FUNCTION real_type half(int a) const { return half_[a]; }
    inline CELER_FUNCTION real_type spacing(int a) const { return 2*half_[a]/dims_[a]; }
    inline CELER_FUNCTION real_type edge(int a,int k) const {
        if (!generic) return real_type((2*k-n)*15)/n;
        return real_type(2*k-dims_[a])*half_[a]/dims_[a];
    }
    inline CELER_FUNCTION real_type edge(int k) const { return edge(0,k); }
    inline CELER_FUNCTION int nearby_plane(int a,real_type x) const {
        int count=dims_[a];
        if (!generic) return static_cast<int>((x+phantom)*(real_type(count)/30.)+.5);
        auto h=half_[a];
        return max(0,min(count,static_cast<int>((x+h)*(real_type(count)/(2*h))+.5)));
    }
    inline CELER_FUNCTION int nearby_plane(real_type x) const { return nearby_plane(0,x); }
    inline CELER_FUNCTION int offset(int a) const {
        return a==0 ? 0 : a==1 ? dims_[0]+1 : dims_[0]+dims_[1]+2;
    }

    static inline CELER_FUNCTION real_type magnitude(Real3 const& p) {
        return max(std::fabs(p[0]),max(std::fabs(p[1]),std::fabs(p[2])));
    }
    static inline CELER_FUNCTION Sense side(bool high) {
        return high?Sense::outside:Sense::inside;
    }
    static inline CELER_FUNCTION Surface box_face(int base,int axis,bool high) {
        return id_cast<Surface>(base+2*axis+int(high));
    }
    inline CELER_FUNCTION Surface cell_face(int axis,int k) const {
        return id_cast<Surface>(axis*(n+1)+k);
    }
    inline CELER_FUNCTION Surface cell_face_new(int axis,int k) const {
        return id_cast<Surface>(offset(axis)+k);
    }
    inline CELER_FUNCTION int index(int axis) const {
        auto cell=v.make_lsa(Level{1}).vol().unchecked_get();
        return axis==0?int(cell/(n*n)):axis==1?int((cell/n)%n):int(cell%n);
    }
    inline CELER_FUNCTION int index_new(int axis) const {
        auto cell=v.make_lsa(Level{1}).vol().unchecked_get();
        return axis==0?int(cell/(dims_[1]*dims_[2]))
             :axis==1?int((cell/dims_[2])%dims_[1]):int(cell%dims_[2]);
    }

    struct Location {
        Local root{0}; // 0 exterior, 1 CT container, 2 external air
        Local cell{};
        Level level{};
        OnLocalSurface face{};
    };

    // ---- historical 50^3/100^3 cubic branch (unchanged arithmetic) --------

    // A point on a box belongs to its interior only when all incident faces
    // lead inward. A ray grazing the outside of a box does not enter it.
    // Keep the first limiting plane for ORANGE's single representative normal.
    static inline CELER_FUNCTION bool in_box(Real3 const& p, Real3 const& d,
            real_type half,int base,Location& out) {
        if (magnitude(p)>half) return false;
        for (int a=0;a<3;++a) if (std::fabs(p[a])==half) {
            bool high=p[a]>0.;
            bool into=p[a]*d[a]<0.;
            if (!out.face || !into) {
                out.level=Level{0};
                out.face={box_face(base,a,high),side(high!=into)};
            }
            if (!into) return false;
        }
        return true;
    }

    inline CELER_FUNCTION Location locate_old(Real3 const& p,Real3 const& d) const {
        Location loc;
        if (!in_box(p,d,world,0,loc)) return loc;
        loc.root=Local{2};
        if (!in_box(p,d,phantom,6,loc)) return loc;
        loc.root=Local{1};
        int flat=0;
        bool tangent=false;
        for (int a=0;a<3;++a) {
            int k=nearby_plane(p[a]);
            auto x=edge(k);
            bool high=p[a]>x || (p[a]==x && d[a]>=0.);
            int i=k-int(!high);
            CELER_ASSERT(i>=0 && i<n);
            flat=flat*n+i;
            if (p[a]==x && (!loc.face || (tangent && d[a]!=0.))) {
                loc.level=Level{1};
                loc.face={cell_face(a,k),side(high)};
                tangent=d[a]==0.;
            }
        }
        loc.cell=id_cast<Local>(flat);
        return loc;
    }

    inline CELER_FUNCTION View& initialize_old(GeoTrackInitializer const& init) const {
        // Track initializers (also the same-slot secondary path) supply the
        // global position. Classify with the new direction, not the parent's
        // pre-scatter material. Snap only roundoff at an authored plane.
        Real3 p=init.pos;
        for(int a=0;a<3;++a) {
            real_type x=std::fabs(p[a])>phantom+1.
                       ? (p[a]>0.?world:-world) : edge(nearby_plane(p[a]));
            if (std::fabs(x-p[a])<=roundoff*world) p[a]=x;
        }
        place(p,init.dir);
        return v;
    }

    // Entry into a finite, convex box. Reject tangencies, including a ray
    // traveling parallel to a face while lying in its extended plane.
    static inline CELER_FUNCTION real_type entry_old(Real3 const& p,Real3 const& d,
                                                  real_type half,int& axis) {
        real_type lo=0.,hi=numeric_limits<real_type>::infinity();
        for (int a=0;a<3;++a) {
            if (d[a]==0.) {
                if (std::fabs(p[a])>=half) return 0.;
                continue;
            }
            real_type target=d[a]>0.?half:-half;
            real_type near=(-target-p[a])/d[a],far=(target-p[a])/d[a];
            if (near>lo) {lo=near;axis=a;}
            hi=min(hi,far);
        }
        // Like G4Box, a touch with no traversable interval is not an entry.
        return hi>lo+5.e-11 ? lo : 0.;
    }

    inline CELER_FUNCTION Propagation next_old(real_type limit) const {
        Real3 p=v.pos(),d=v.dir();
        auto root=v.make_lsa(Level{0}).vol();
        real_type dist=limit;
        Level lev{};
        OnLocalSurface face{};
        if (root!=Local{0}) {
            for (int a=0;a<3;++a) if (d[a]!=0.) {
                bool high=d[a]>0.;
                int k=root==Local{1}?index(a)+int(high):0;
                auto x=root==Local{1}?edge(k):(high?world:-world);
                real_type s=(x-p[a])/d[a];
                bool box=root==Local{2} || k==0 || k==n;
                if (s>0. && (s<dist || (s==dist && (!face || (box && lev==Level{1}))))) {
                    lev=box?Level{0}:Level{1};
                    Surface id=box?box_face(root==Local{2}?0:6,a,high):cell_face(a,k);
                    face={id,side(!high)};
                    dist=s;
                }
            }
        }
        if (root!=Local{1}) {
            int a=0;
            auto s=entry_old(p,d,root==Local{0}?world:phantom,a);
            if (s>0. && s<=dist) {
                lev=Level{0};
                bool high=d[a]<0.;
                face={box_face(root==Local{0}?0:6,a,high),side(high)};
                dist=s;
            }
        }
        v.next_step(dist);
        v.next_surf(lev,face);
        Propagation result;
        result.distance=dist;
        result.boundary=static_cast<bool>(face);
        return result;
    }

    // Preserve every proper material boundary, including same-material ones.
    inline CELER_FUNCTION real_type safety_old(real_type limit) const {
        auto p=v.pos();
        auto root=v.make_lsa(Level{0}).vol();
        if (root==Local{1}) {
            for (int a=0;a<3;++a) {
                int i=index(a);
                limit=min(limit,min(p[a]-edge(i),edge(i+1)-p[a]));
            }
        } else {
            auto m=magnitude(p);
            limit=min(limit,root==Local{0}?m-world:min(m-phantom,world-m));
        }
        return max(real_type(0),limit);
    }

    inline CELER_FUNCTION void move_to_boundary_old() const {
        auto lev=v.next_univ_level();
        auto face=v.next_surf();
        int id=face.id().unchecked_get();
        int chosen=lev==Level{0}?(id%6)/2:id/(n+1);
        real_type target=lev==Level{0} ? ((id%2)?1.:-1.)*(id<6?world:phantom)
                                      : edge(id%(n+1));
        auto p=v.pos(),d=v.dir();
        real_type ds=v.next_step();
        for (int a=0;a<3;++a) {
            if (a==chosen) {p[a]=target;continue;}
            if (d[a]==0.) continue;
            real_type x=p[a]+ds*d[a];
            real_type z=std::fabs(x)>phantom+1. ? (x>0.?world:-world)
                                               : edge(nearby_plane(x));
            if (std::fabs((z-p[a])/d[a]-ds)<=roundoff*(2*world+ds)) x=z;
            p[a]=x;
        }
        for (auto l : range(v.univ_level()+1)) v.make_lsa(l).pos()=p;
        v.surface(lev,face);
        v.geo_status(GeoStatus::boundary_inc);
        v.clear_next();
    }

    // ---- generic native-grid branch ---------------------------------------

    inline CELER_FUNCTION bool in_box_new(Real3 const& p, Real3 const& d,
            bool world_box,int base,Location& out) const {
        for (int a=0;a<3;++a) {
            auto half=world_box?world_[a]:half_[a];
            if (std::fabs(p[a])>half) return false;
        }
        for (int a=0;a<3;++a) {
            auto half=world_box?world_[a]:half_[a];
            if (std::fabs(p[a])==half) {
                bool high=p[a]>0.;
                bool into=p[a]*d[a]<0.;
                if (!out.face || !into) {
                    out.level=Level{0};
                    out.face={box_face(base,a,high),side(high!=into)};
                }
                if (!into) return false;
            }
        }
        return true;
    }

    inline CELER_FUNCTION Location locate_new(Real3 const& p,Real3 const& d) const {
        Location loc;
        if (!in_box_new(p,d,true,0,loc)) return loc;
        loc.root=Local{2};
        if (!in_box_new(p,d,false,6,loc)) return loc;
        loc.root=Local{1};
        int flat=0;
        bool tangent=false;
        for (int a=0;a<3;++a) {
            int k=nearby_plane(a,p[a]);
            auto x=edge(a,k);
            bool high=p[a]>x || (p[a]==x && d[a]>=0.);
            int i=k-int(!high);
            CELER_ASSERT(i>=0 && i<dims_[a]);
            flat=flat*dims_[a]+i;
            if (p[a]==x && (!loc.face || (tangent && d[a]!=0.))) {
                loc.level=Level{1};
                loc.face={cell_face_new(a,k),side(high)};
                tangent=d[a]==0.;
            }
        }
        loc.cell=id_cast<Local>(flat);
        return loc;
    }

    inline CELER_FUNCTION View& initialize_new(GeoTrackInitializer const& init) const {
        Real3 p=init.pos;
        for(int a=0;a<3;++a) {
            real_type x=std::fabs(p[a])>half_[a]+1.
                       ? (p[a]>0.?world_[a]:-world_[a])
                       : edge(a,nearby_plane(a,p[a]));
            if (std::fabs(x-p[a])<=roundoff*world_[a]) p[a]=x;
        }
        place(p,init.dir);
        return v;
    }

    inline CELER_FUNCTION real_type entry_new(Real3 const& p,Real3 const& d,
                                              bool world_box,int& axis) const {
        real_type lo=0.,hi=numeric_limits<real_type>::infinity();
        for (int a=0;a<3;++a) {
            auto half=world_box?world_[a]:half_[a];
            if (d[a]==0.) {
                if (std::fabs(p[a])>=half) return 0.;
                continue;
            }
            real_type target=d[a]>0.?half:-half;
            real_type near=(-target-p[a])/d[a],far=(target-p[a])/d[a];
            if (near>lo) {lo=near;axis=a;}
            hi=min(hi,far);
        }
        return hi>lo+5.e-11 ? lo : 0.;
    }

    inline CELER_FUNCTION Propagation next_new(real_type limit) const {
        Real3 p=v.pos(),d=v.dir();
        auto root=v.make_lsa(Level{0}).vol();
        real_type dist=limit;
        Level lev{};
        OnLocalSurface face{};
        if (root!=Local{0}) {
            for (int a=0;a<3;++a) if (d[a]!=0.) {
                bool high=d[a]>0.;
                int k=root==Local{1}?index_new(a)+int(high):0;
                auto x=root==Local{1}?edge(a,k):(high?world_[a]:-world_[a]);
                real_type s=(x-p[a])/d[a];
                bool box=root==Local{2} || k==0 || k==dims_[a];
                if (s>0. && (s<dist || (s==dist && (!face || (box && lev==Level{1}))))) {
                    lev=box?Level{0}:Level{1};
                    Surface id=box?box_face(root==Local{2}?0:6,a,high):cell_face_new(a,k);
                    face={id,side(!high)};
                    dist=s;
                }
            }
        }
        if (root!=Local{1}) {
            int a=0;
            auto s=entry_new(p,d,root==Local{0},a);
            if (s>0. && s<=dist) {
                lev=Level{0};
                bool high=d[a]<0.;
                face={box_face(root==Local{0}?0:6,a,high),side(high)};
                dist=s;
            }
        }
        v.next_step(dist);
        v.next_surf(lev,face);
        Propagation result;
        result.distance=dist;
        result.boundary=static_cast<bool>(face);
        return result;
    }

    inline CELER_FUNCTION real_type safety_new(real_type limit) const {
        auto p=v.pos();
        auto root=v.make_lsa(Level{0}).vol();
        if (root==Local{1}) {
            for (int a=0;a<3;++a) {
                int i=index_new(a);
                limit=min(limit,min(p[a]-edge(a,i),edge(a,i+1)-p[a]));
            }
        } else {
            // Conservative scalar lower bound matching G4Box's undirected
            // safety: max excess beyond the phantom face; nearest world face.
            real_type gap=std::fabs(p[0])-half_[0];
            gap=max(gap,std::fabs(p[1])-half_[1]);
            gap=max(gap,std::fabs(p[2])-half_[2]);
            real_type world_gap=world_[0]-std::fabs(p[0]);
            world_gap=min(world_gap,world_[1]-std::fabs(p[1]));
            world_gap=min(world_gap,world_[2]-std::fabs(p[2]));
            limit=min(limit,root==Local{0}?-world_gap:min(gap,world_gap));
        }
        return max(real_type(0),limit);
    }

    inline CELER_FUNCTION void move_to_boundary_new() const {
        auto lev=v.next_univ_level();
        auto face=v.next_surf();
        int id=face.id().unchecked_get();
        int chosen=lev==Level{0}?(id%6)/2
                  :id<offset(1)?0:id<offset(2)?1:2;
        real_type target=lev==Level{0}
            ? ((id%2)?1.:-1.)*(id<6?world_[chosen]:half_[chosen])
            : edge(chosen,id-offset(chosen));
        auto p=v.pos(),d=v.dir();
        real_type ds=v.next_step();
        for (int a=0;a<3;++a) {
            if (a==chosen) {p[a]=target;continue;}
            if (d[a]==0.) continue;
            real_type x=p[a]+ds*d[a];
            real_type z=std::fabs(x)>half_[a]+1. ? (x>0.?world_[a]:-world_[a])
                                                 : edge(a,nearby_plane(a,x));
            if (std::fabs((z-p[a])/d[a]-ds)<=roundoff*(2*world_[a]+ds)) x=z;
            p[a]=x;
        }
        for (auto l : range(v.univ_level()+1)) v.make_lsa(l).pos()=p;
        v.surface(lev,face);
        v.geo_status(GeoStatus::boundary_inc);
        v.clear_next();
    }

    // ---- dispatch (single inline implementation for v2 libraries) ---------

    inline CELER_FUNCTION Location locate(Real3 const& p,Real3 const& d) const {
        return generic?locate_new(p,d):locate_old(p,d);
    }

    inline CELER_FUNCTION void level(Level lev,UnivId u,Local vol,
                                      Real3 const& p,Real3 const& d) const {
        auto lsa=v.make_lsa(lev);
        lsa.vol()=vol;
        lsa.univ()=u;
        lsa.pos()=p;
        lsa.dir()=d;
    }

    inline CELER_FUNCTION void place(Real3 p,Real3 d) const {
        auto loc=locate(p,d);
        v.clear_surface();
        v.clear_next();
        level(Level{0},UnivId{0},loc.root,p,d);
        if (loc.root==Local{1}) {
            level(Level{1},UnivId{1},loc.cell,p,d);
            auto child=grid.daughters[loc.cell];
            auto leaf=v.params_.daughters[child].univ_id;
            level(Level{2},leaf,Local{1},p,d);
            v.univ_level(Level{2});
        } else {
            v.univ_level(Level{0});
        }
        if (loc.face) {
            v.surface(loc.level,loc.face);
            v.geo_status(GeoStatus::boundary_out);
        }
    }

    inline CELER_FUNCTION View& initialize(GeoTrackInitializer const& init) const {
        return generic?initialize_new(init):initialize_old(init);
    }

    inline CELER_FUNCTION Propagation next(real_type limit) const {
        return generic?next_new(limit):next_old(limit);
    }

    inline CELER_FUNCTION real_type safety(real_type limit) const {
        return generic?safety_new(limit):safety_old(limit);
    }

    inline CELER_FUNCTION void move_to_boundary() const {
        if (generic) move_to_boundary_new(); else move_to_boundary_old();
    }

    inline CELER_FUNCTION void change_direction(Real3 d) const {
        if (v.is_on_boundary()) {
            auto dest=locate(v.pos(),d);
            bool same=v.make_lsa(Level{0}).vol()==dest.root
                   && (dest.root!=Local{1} || v.make_lsa(Level{1}).vol()==dest.cell);
            v.geo_status(same?GeoStatus::boundary_out:GeoStatus::boundary_inc);
        }
        for (auto l : range(v.univ_level()+1)) v.make_lsa(l).dir()=d;
        v.clear_next();
    }
};
} // namespace detail
