// Geometry-only CUDA kernels. No physics, random generator, dose or timing.
#include "probe.hh"
#include "corecel/data/CollectionBuilder.hh"
#include "corecel/data/ParamsDataStore.hh"
#include "corecel/data/StateDataStore.hh"
#include "celeritas/field/LinearPropagator.hh"
#include "celeritas/geo/CoreGeoTrackView.hh"
#include "celeritas/geo/GeoMaterialView.hh"
#include <cuda_runtime.h>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace ct_device {
using namespace celeritas;
static_assert(std::is_same_v<CoreGeoTrackView, OrangeTrackView>);
static_assert(std::is_same_v<real_type, double>);

struct Refs {
    DeviceCRef<OrangeParamsData> geometry;
    DeviceRef<OrangeStateData> states;
    DeviceCRef<GeoMaterialParamsData> mapping;
};
// Keep the large data in Celeritas device collections, pass only references.
static_assert(sizeof(Refs) + 128 < 4096);

__device__ Cell read_cell(CoreGeoTrackView& geo, Refs const& refs) {
    int flat = -1;
    if (geo.univ_level()==UnivLevelId{2})
        flat = int(geo.make_lsa(UnivLevelId{1}).vol().get());
    auto id = geo.impl_volume_id();
    auto mat = GeoMaterialView{refs.mapping}.material_id(id);
    return {flat, int(geo.volume_id().get()), int(geo.volume_instance_id().get()),
            int(id.get()), mat ? int(mat.get()) : -1, int(geo.volume_level().get())};
}

// An unvisited output slot starts with all zeros, which can never be success.
#define CHECK_DEVICE(expr) do { if (!(expr)) { result.failed_line=__LINE__; return; } } while(false)
__global__ void trace(Refs refs, Ray const* rays, unsigned count, int limit,
                      Result* results, Step* segments) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=count) return;
    auto& result=results[i];
    CoreGeoTrackView geo{refs.geometry,refs.states,TrackSlotId{i}};
    CoreGeoTrackView mid{refs.geometry,refs.states,TrackSlotId{i+count}};
    CHECK_DEVICE(geo.studio_ct_exact());
    geo=GeoTrackInitializer{rays[i].pos,rays[i].dir};
    for (int k=0;k<limit;++k) {
        CHECK_DEVICE(!geo.failed() && !geo.is_outside());
        CHECK_DEVICE(geo.univ_level()==UnivLevelId{0} || geo.univ_level()==UnivLevelId{2});
        auto& s=segments[i*limit+k];
        s.cell=read_cell(geo,refs);
        s.initial_safety=k==0 && !geo.is_on_boundary() ? geo.find_safety(200.) : -1.;
        mid=GeoTrackInitializer{geo.pos(),geo.dir(),TrackSlotId{i}};
        auto step=LinearPropagator{geo}(200.);
        CHECK_DEVICE(step.boundary && step.distance>0.);
        CHECK_DEVICE(geo.geo_status()==GeoStatus::boundary_inc && geo.impl_surface_id());
        CHECK_DEVICE(int(geo.impl_volume_id().get())==s.cell.impl);
        CHECK_DEVICE(dot_product(geo.normal(),geo.dir())>0.);
        s.length=step.distance;
        s.endpoint=geo.pos();

        // Advance a separate slot along the same segment. It never supplies
        // positions or steps back to the primary geometric trajectory.
        auto half=LinearPropagator{mid}(.5*step.distance);
        CHECK_DEVICE(!half.boundary && !mid.failed() && !mid.is_on_boundary());
        CHECK_DEVICE(mid.impl_volume_id()==geo.impl_volume_id());
        CHECK_DEVICE(read_cell(mid,refs).flat==s.cell.flat);
        s.midpoint_safety=mid.find_safety(200.);
        s.capped_safety=mid.find_safety(safety_cap);

        geo.cross_boundary();
        CHECK_DEVICE(!geo.failed() && geo.geo_status()==GeoStatus::boundary_out);
        CHECK_DEVICE(geo.impl_surface_id());
        ++result.steps;
        if (geo.is_outside()) {
            result.done=done_token;
            return;
        }
    }
    CHECK_DEVICE(false); // too many segments, e.g. repeated zero-length crossing
}

__global__ void turn_at_corner(Refs refs, Ray const* centers, double pitch, Turn* turns) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=turn_count) return;
    auto& row=turns[i];
    auto& result=row.status;
    CoreGeoTrackView geo{refs.geometry,refs.states,TrackSlotId{i}};
    CoreGeoTrackView child{refs.geometry,refs.states,TrackSlotId{i+turn_count}};
    Real3 start{},dir{};
    for (int a=0;a<3;++a) {
        dir[a]=((i>>a)&1 ? 1. : -1.)/sqrt(3.);
        start[a]=-.4*pitch*dir[a];
    }
    auto newdir=centers[i/8].dir;
    geo=GeoTrackInitializer{start,dir};
    CHECK_DEVICE(geo.studio_ct_exact() && geo.univ_level()==UnivLevelId{2});
    auto old=geo.make_lsa(UnivLevelId{1}).vol();
    auto prop=LinearPropagator{geo}(200.);
    CHECK_DEVICE(prop.boundary && geo.geo_status()==GeoStatus::boundary_inc);
    row.length=prop.distance;
    geo.set_dir(newdir);
    CHECK_DEVICE(old==geo.make_lsa(UnivLevelId{1}).vol());
    geo.cross_boundary();
    CHECK_DEVICE(!geo.failed() && geo.univ_level()==UnivLevelId{2});
    CHECK_DEVICE(geo.geo_status()==GeoStatus::boundary_out);
    row.changed=read_cell(geo,refs);
    child=GeoTrackInitializer{geo.pos(),dir,TrackSlotId{i}};
    CHECK_DEVICE(!child.failed() && child.univ_level()==UnivLevelId{2});
    row.child=read_cell(child,refs);
    child=GeoTrackInitializer{child.pos(),newdir,TrackSlotId{i+turn_count}};
    CHECK_DEVICE(!child.failed() && child.univ_level()==UnivLevelId{2});
    row.reused=read_cell(child,refs);
    auto short_step=LinearPropagator{geo}(.25*pitch);
    CHECK_DEVICE(!short_step.boundary && !geo.failed() && !geo.is_on_boundary());
    CHECK_DEVICE(read_cell(geo,refs).flat==row.changed.flat);
    result.done=done_token;
}
#undef CHECK_DEVICE

__global__ void external_air(Refs refs, Real3 const* points, unsigned count, Witness* out) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=count) return;
    CoreGeoTrackView geo{refs.geometry,refs.states,TrackSlotId{i}};
    geo=GeoTrackInitializer{points[i],{1.,0.,0.}};
    if (!geo.studio_ct_exact() || geo.failed() || geo.is_on_boundary()
        || geo.is_outside() || geo.volume_id()!=VolumeId{0}) return;
    out[i]={geo.pos(),geo.find_safety(200.),geo.find_safety(safety_cap),done_token};
}

#if !defined(__CUDA_ARCH__)
namespace {
void check(cudaError_t code) {
    if (code!=cudaSuccess)
        throw std::runtime_error(std::string("CUDA: ")+cudaGetErrorString(code));
}

template<class T> struct Buffer {
    static_assert(std::is_trivially_copyable_v<T>);
    T* ptr{};
    size_t bytes;
    explicit Buffer(size_t n) : bytes(n*sizeof(T)) {
        check(cudaMalloc(&ptr,bytes));
    }
    Buffer(Buffer const&)=delete;
    Buffer& operator=(Buffer const&)=delete;
    ~Buffer() { cudaFree(ptr); }
    void clear() { check(cudaMemset(ptr,0,bytes)); }
    void upload(T const* src) { check(cudaMemcpy(ptr,src,bytes,cudaMemcpyHostToDevice)); }
    void download(T* dst) { check(cudaMemcpy(dst,ptr,bytes,cudaMemcpyDeviceToHost)); }
};
} // namespace

Output launch(OrangeParams const& geo, int n, std::vector<Ray> const& rays,
              std::vector<Real3> const& shell) {
    unsigned count=rays.size();
    if (count!=194 || shell.empty() || shell.size()>2*turn_count || !geo.device_ref())
        throw std::runtime_error("Expected synthetic device geometry and fixed ray corpus");
    StateDataStore<OrangeStateData,MemSpace::device> states(geo.host_ref(),2*turn_count);
    // A synthetic, non-identity mapping tests the real GeoMaterialView lookup
    // without constructing physics data. IDs 4,3,2,1,0 encode the five materials.
    auto const& volumes=geo.host_ref().volume_ids;
    HostVal<GeoMaterialParamsData> data;
    auto builder=make_builder(&data.materials);
    builder.resize(volumes.size());
    for (unsigned k=0;k<volumes.size();++k) {
        ImplVolumeId key{k};
        VolumeId id=volumes[key];
        if (id && id.get()<=5) data.materials[key]=PhysMatId{4u-(id.get()?id.get()-1u:0u)};
    }
    ParamsDataStore<GeoMaterialParamsData> mapping(std::move(data));
    Refs refs{geo.device_ref(),states.ref(),mapping.device_ref()};
    int limit=max_steps(n);
    Buffer<Ray> inputs(count);
    Buffer<Result> status(count);
    Buffer<Step> steps(count*limit);
    Buffer<Turn> turns(turn_count);
    Buffer<Real3> points(shell.size());
    Buffer<Witness> safety(shell.size());
    inputs.upload(rays.data());
    points.upload(shell.data());
    status.clear();
    turns.clear();
    safety.clear();
    steps.clear();
    constexpr int block=64;
    trace<<<(count+block-1)/block,block>>>(refs,inputs.ptr,count,limit,status.ptr,steps.ptr);
    check(cudaGetLastError());
    turn_at_corner<<<(turn_count+block-1)/block,block>>>(refs,inputs.ptr+count-26,30./n,turns.ptr);
    check(cudaGetLastError());
    external_air<<<(shell.size()+block-1)/block,block>>>(refs,points.ptr,shell.size(),safety.ptr);
    check(cudaGetLastError());
    check(cudaDeviceSynchronize());
    Output out;
    out.results.resize(count);
    out.segments.resize(count*limit);
    out.turns.resize(turn_count);
    out.shell.resize(shell.size());
    status.download(out.results.data());
    steps.download(out.segments.data());
    turns.download(out.turns.data());
    safety.download(out.shell.data());
    return out;
}
#endif
} // namespace ct_device
