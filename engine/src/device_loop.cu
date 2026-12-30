// GPU continuation loop for the validated Celeritas 0.7.1 EM sequence.
// Track initialization and secondary compaction adapted from Celeritas
// track/InitializeTracksAction, ExtendFromSecondariesAction and
// detail/TrackInitAlgorithms. Copyright Celeritas contributors.
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
#include "RunLimits.hh"
#include <chrono>
#include "PostQueue.hh"
#include "SlotAudit.cuh"
#include "DeviceLoop.hh"
#include "Resident.hh"
#include "DevicePrecision.hh"
#include "SitePrecision.hh"
#include "VoxelPrecision.hh"
#include "CtDose.hh"
#include "corecel/random/params/RngParams.hh"
#include "corecel/random/engine/InitializeRngState.hh"
#include "celeritas/random/detail/RngReseedExecutor.hh"
#include "celeritas/global/CoreParams.hh"
#include "celeritas/global/CoreState.hh"
#include "celeritas/track/TrackInitParams.hh"
#include "celeritas/track/ExtendFromPrimariesAction.hh"
#include "corecel/data/AuxStateVec.hh"
#include "celeritas/track/CounterAlgorithms.hh"
#include "celeritas/track/detail/TrackInitAlgorithms.hh"
#include "celeritas/track/detail/InitTracksExecutor.hh"
#include "celeritas/track/detail/LocateAliveExecutor.hh"
#include "celeritas/track/detail/ProcessSecondariesExecutor.hh"
#include "corecel/sys/Device.hh"
#include "corecel/sys/Stream.hh"
#include <cuda_runtime.h>
#include <cub/device/device_select.cuh>
#include <cub/device/device_scan.cuh>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/transform_iterator.h>
#include <stdexcept>
#include <iostream>
#include <array>
#include <string>
#include <cstdlib>
#include <fstream>

namespace lattice_loop {
using namespace celeritas;
using CoreStateDevice=celeritas::CoreState<celeritas::MemSpace::device>;
namespace {
void ok(cudaError_t s,char const* label) {
  if(s!=cudaSuccess) throw std::runtime_error(std::string("GPU transport graph: ")+
                                               label+": "+cudaGetErrorString(s));
}
void need(bool yes,char const* why) {
  if(!yes) throw std::runtime_error(std::string("GPU transport graph: ")+why);
}
struct Vacancy {
  __device__ __host__ bool operator()(TrackSlotId slot) const {return bool(slot);}
};
#include "StepProfile.cuh"
#include "TrackPool.cuh"
template<class T>
__global__ void execute(unsigned size,T eval) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i<size) eval(ThreadId{i});
}
template<class T>
void submit(T what,unsigned size,cudaStream_t s) {
  execute<<<(size+255)/256,256,0,s>>>(size,what);
  ok(cudaPeekAtLastError(),"track action");
}

__global__ void clear_summary(Summary* result,int event) {
  *result=Summary{event,0,0,0,0,0,0};
}

__global__ void verify_primaries(cudaGraphConditionalHandle handle,Summary* total,
                                 CoreStateCounters const* ptr,size_type n,size_type slots) {
  total->generated=ptr->num_generated;
  if(ptr->num_generated!=n || ptr->num_initializers!=n || ptr->num_pending ||
     ptr->num_errored || ptr->num_cut || ptr->num_alive || ptr->num_vacancies!=slots)
    total->failed|=8;
  cudaGraphSetConditional(handle,!total->failed);
}

__device__ __host__ bool enough(CoreStateCounters const& c,size_type capacity,size_type secondaries) {
  size_type after=c.num_initializers>c.num_vacancies ? c.num_initializers-c.num_vacancies : 0;
  return c.num_initializers<=capacity && secondaries<=capacity-after;
}

// Do not start another iteration without room for its entire secondary
// stack. Fail closed instead of dropping tracks, changing the grid or
// replacing a captured buffer while a graph is in flight.
__global__ void decide(cudaGraphConditionalHandle handle,Summary* total,CoreStateCounters const* ptr,
                       size_type capacity,size_type secondaries,step_profile::Row* trace) {
  auto const& c=*ptr;
  ++total->iterations;
  total->active+=c.num_active;
  total->cuts+=c.num_cut;
  bool more=c.num_alive>0 || c.num_initializers>0;
  if(c.num_pending || c.num_generated || c.num_errored || c.num_cut ||
     total->scored!=total->iterations) total->failed|=1;
  if(more && total->iterations>=10000) total->failed|=2;
  if(more && !enough(c,capacity,secondaries)) total->failed|=4;
  if(trace) step_profile::save(trace,*total,c);
  cudaGraphSetConditional(handle,more && !total->failed);
}

// One conditional body handles all physical steps, a second handles all
// batches. Report exact work, never mix host and device time bases.
struct Progress {
  std::uint64_t steps;
  int completed;
  unsigned failed,starts,seeded_slots;
};
static_assert(sizeof(Progress)==24 && sizeof(BatchReport)==40,"Unexpected series report ABI");
__global__ void open_batch(Progress* p,Summary* row) {
  ++p->starts;
  *row=Summary{p->completed,0,0,0,0,0,0};
}
__global__ void seed_tracks(detail::RngReseedExecutor::ParamsCRef params,
                            detail::RngReseedExecutor::StateRef state, int const* event,Progress* p) {
  auto i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i<state.size()) {
    detail::RngReseedExecutor execute{params,state,id_cast<UniqueEventId>(*event)};
    execute(ThreadId{i});
  }
  unsigned done=__syncthreads_count(i<state.size());
  if(!threadIdx.x) atomicAdd(&p->seeded_slots,done);
}
__global__ void close_batch(cudaGraphConditionalHandle handle,Progress* p,Summary const* step,
       CoreStateCounters const* counters,int planned,size_type slots,size_type count,
       int packet,std::uint64_t const* hashes,Batch const* scores,BatchReport* report,
       Checkpoint* history,unsigned width) {
  auto const& c=*counters;
  int e=p->completed;
  // No read of a Celeritas counter on the CPU is needed between batches.
  if(step->failed || step->event!=e || !step->iterations || !step->active ||
     p->starts!=unsigned(e+1) || p->seeded_slots!=size_type(e+1)*slots ||
     step->generated!=count || step->iterations!=step->scored || step->cuts ||
     c.num_alive || c.num_initializers || c.num_pending || c.num_errored ||
     c.num_cut || c.num_vacancies!=slots || e<0 || e>=planned)
    p->failed=step->failed|16u;
  if(p->failed) {
    cudaGraphSetConditional(handle,0);
    return;
  }
  for(unsigned b=0;b<width;++b) {
    auto const& score=scores[e*width+b];
    if(!score.hits || score.outside) p->failed|=32;
    for(int j=0;j<4;++j)
      if(!isfinite(score.edep[j]) || score.edep[j]<0) p->failed|=32;
  }
  for(int j=0;j<packet;++j)
    if(!hashes[e*packet+j]) p->failed|=64;
  p->steps+=step->active;
  report[e]=BatchReport{*step,p->steps};
  int n=e+1;
  bool done=n==planned;
  if(history && n>=12 && !(n%2)) {
    auto& row=history[n/2-6];
    if(row.blocks!=n || !row.source || row.streak<0 || row.streak>2) p->failed|=128;
    if(row.streak==2) done=true;
  }
  if(!p->failed) p->completed=n;
  cudaGraphSetConditional(handle,!done && !p->failed);
}

template<class Func>
void capture_part(cudaGraph_t body,cudaStream_t stream,cudaGraphNode_t predecessor,Func&& f) {
  ok(cudaStreamBeginCaptureToGraph(stream,body,predecessor ? &predecessor : nullptr,
       nullptr,predecessor ? 1 : 0,cudaStreamCaptureModeThreadLocal),"begin batch capture");
  cudaGraph_t captured{};
  try {f();}
  catch(...) {cudaStreamEndCapture(stream,&captured); throw;}
  ok(cudaStreamEndCapture(stream,&captured),"finish batch capture");
  need(captured==body,"lost batch capture");
}
cudaGraphNode_t last_node(cudaGraph_t body) {
  std::size_t n{};
  ok(cudaGraphGetNodes(body,nullptr,&n),"get batch nodes");
  std::vector<cudaGraphNode_t> list(n);
  ok(cudaGraphGetNodes(body,list.data(),&n),"inspect batch nodes");
  cudaGraphNode_t tail{};
  for(auto node:list) {
    std::size_t count{};
    ok(cudaGraphNodeGetDependentNodes(node,nullptr,&count),"batch dependencies");
    if(!count) {
      need(!tail,"multiple leaves in batch prefix");
      tail=node;
    }
  }
  need(tail!=nullptr,"missing batch prefix");
  return tail;
}
cudaGraph_t while_body(cudaGraph_t parent,cudaGraphConditionalHandle h,
                       cudaGraphNode_t before,cudaGraphNode_t* loop) {
  cudaGraphNodeParams p{};
  p.type=cudaGraphNodeTypeConditional;
  p.conditional.handle=h;
  p.conditional.type=cudaGraphCondTypeWhile;
  p.conditional.size=1;
  ok(cudaGraphAddNode(loop,parent,before ? &before : nullptr,before ? 1 : 0,&p),"add loop");
  return p.conditional.phGraph_out[0];
}
} // namespace

struct Loop::Impl {
  Grid* grid{};
  Summary* status{};
  Summary* host{};
  Progress* progress{};
  Progress* final_status{};
  BatchReport *log{},*reports{};
  Checkpoint *checks{},*history{};
  lattice_sites::Monitor sites;
  lattice_queue::Queue reaction;
  lattice_slot_audit::Audit slot_audit;
  step_profile::Log profile;
  pool::Log ownership;
  lattice_precision::VoxelMonitor voxels;
  studio_target::Device target;
  cudaGraph_t graph{};
  cudaGraphExec_t exec{};
  size_type capacity{},secondaries{};
  unsigned nodes{};
  void* scratch{};
  std::size_t bytes{};
  cudaStream_t stream{};
  int event=-1;
  bool grouped{};
  CoreStateDevice* state{};
  std::array<void const*,10> bound{};
  std::array<void const*,10> addresses() const {
    auto& v=state->ref().init;
    return {stream,v.counters.data().get(),v.initializers.data().get(),v.indices.data().get(),
            v.vacancies.data().get(),v.secondary_counts.data().get(),
            grid->independent.blocks ? grid->independent.energy : grid->energy,
            grid->batches,grid->device_event,grid->device_launches};
  }
  ~Impl() noexcept {
    if(stream) cudaStreamSynchronize(stream);
    if(exec) cudaGraphExecDestroy(exec);
    if(graph) cudaGraphDestroy(graph);
    if(scratch) cudaFree(scratch);
    if(status) cudaFree(status);
    if(host) cudaFreeHost(host);
    if(progress) cudaFree(progress);
    if(final_status) cudaFreeHost(final_status);
    if(log) cudaFree(log);
    if(reports) cudaFreeHost(reports);
    if(checks) cudaFree(checks);
    if(history) cudaFreeHost(history);
    if(grid) {grid->device_event=nullptr; grid->device_launches=nullptr;}
  }
  // CUB allocation/free nodes cannot be nested inside a conditional node.
  // Precompute the largest scratch size. The serialized scans share one
  // allocation. No cross-stream aliases or dynamic allocations are allowed.
  void scan_charge(CoreParams const& p,bool query) {
    if(!grouped) return;
    auto& v=state->ref().init;
    auto charge=thrust::make_transform_iterator(thrust::make_counting_iterator<size_type>(0),
        celeritas::detail::IsNeutralNewTrack{p.ptr<MemSpace::native>(),v.initializers.data(),v.counters.data()});
    std::size_t n=query?0:bytes;
    ok(cub::DeviceScan::InclusiveSum(scratch,n,charge,v.indices.data().get(),v.indices.size(),stream),
       "partition charge");
    if(query && n>bytes) bytes=n;
  }
  void compact(bool query) {
    auto& v=state->ref().init;
    auto* counters=v.counters.data().get();
    auto* sec=v.secondary_counts.data().get();
    std::size_t n=query?0:bytes;
    ok(cub::DeviceSelect::If(scratch,n,v.vacancies.data().get(),&counters->num_vacancies,
                            v.vacancies.size(),Vacancy{},stream),"compact vacancies");
    if(query && n>bytes) bytes=n;
    n=query?0:bytes;
    ok(cub::DeviceScan::ExclusiveSum(scratch,n,sec,sec,v.secondary_counts.size(),stream),
       "index secondaries");
    if(query && n>bytes) bytes=n;
  }
  void sequence(StepperInput const& input,cudaGraphConditionalHandle handle) {
    auto const& p=*input.params;
    auto& v=state->ref().init;
    auto params=p.ptr<MemSpace::native>();
    auto ref=state->ptr();
    auto n=state->size();
    auto id=state->stream_id();
    state->initialize_counters(0);
    int starts=0,ends=0;
    for(auto const& a:input.actions->actions().step()) {
      if(a->label()=="extend-from-primaries") {
        // Exactly once in the prologue of each batch.
        continue;
      } else if(a->label()=="initialize-tracks") {
        ++starts;
        scan_charge(p,false);
        auto init=celeritas::detail::InitTracksExecutor{params,ref};
        if(ownership.data.rows) submit(pool::Start{init,ownership.data},n,stream);
        else submit(init,n,stream);
        update_active(v.counters,n,id);
      } else if(a->label()=="extend-from-secondaries") {
        ++ends;
        slot_audit.capture(params,ref,stream);
        submit(celeritas::detail::LocateAliveExecutor{params,ref},n,stream);
        compact(false);
        auto last=make_observer(v.secondary_counts.data().get()+v.secondary_counts.size()-1);
        update_secondaries(v.counters,last,n,id);
        auto end=celeritas::detail::ProcessSecondariesExecutor{params,ref};
        if(ownership.data.rows) submit(pool::Finish{end,ownership.data},n,stream);
        else submit(end,n,stream);
      } else {
        // All physics, boundary handling and scoring are the actual actions
        // from the same stepper. No recomputation on the host.
        if(!reaction.dispatch(*a,p,*state)) a->step(p,*state);
      }
    }
    reaction.check_capture();
    need(starts==1 && ends==1,"incompatible EM sequence");
    decide<<<1,1,0,stream>>>(handle,status,v.counters.data().get(),capacity,secondaries,profile.rows);
    ok(cudaPeekAtLastError(),"termination kernel");
  }
  void prepare(StepperInput const& input) {
    auto order=input.params->init()->track_order();
    grouped=order==TrackOrder::init_charge;
    need(grouped || order==TrackOrder::none,"unsupported slot ordering");
    need(stream && grid->device_event && !grid->gpu_transmission,
         "single nondefault stream and standard tally required");
    scan_charge(*input.params,true);
    compact(true);
    need(bytes>0,"no scan workspace");
    ok(cudaMalloc(&scratch,bytes),"scratch");
    bound=addresses();
    ok(cudaGraphCreate(&graph,0),"create");
  }
  void build(StepperInput const& input) {
    prepare(input);
    cudaGraphConditionalHandle cond{};
    ok(cudaGraphConditionalHandleCreate(&cond,graph,0,cudaGraphCondAssignDefault),"condition");
    // Gate the *first* step too. A failed insertion can never feed physics.
    auto counters=state->ref().init.counters.data().get();
    auto n=input.primary_capacity;
    auto slots=state->size();
    void* args[]={&cond,&status,&counters,&n,&slots};
    cudaKernelNodeParams gate{};
    gate.func=reinterpret_cast<void*>(verify_primaries);
    gate.gridDim=gate.blockDim=dim3(1);
    gate.kernelParams=args;
    cudaGraphNode_t ready{};
    ok(cudaGraphAddKernelNode(&ready,graph,nullptr,0,&gate),"primary gate");
    cudaGraphNodeParams params{};
    params.type=cudaGraphNodeTypeConditional;
    params.conditional.handle=cond;
    params.conditional.type=cudaGraphCondTypeWhile;
    params.conditional.size=1;
    cudaGraphNode_t node{};
    ok(cudaGraphAddNode(&node,graph,&ready,1,&params),"while node");
    auto body=params.conditional.phGraph_out[0];
    int before=grid->launches;
    ok(cudaStreamBeginCaptureToGraph(stream,body,nullptr,nullptr,0,
                                     cudaStreamCaptureModeThreadLocal),"start capture");
    cudaGraph_t captured{};
    try {sequence(input,cond);}
    catch(...) {cudaStreamEndCapture(stream,&captured); throw;}
    ok(cudaStreamEndCapture(stream,&captured),"end capture");
    need(captured==body && grid->launches==before+1,"expected one scoring action per step");
    grid->launches=before; // capture issued no actual work
    std::size_t count=0;
    ok(cudaGraphGetNodes(body,nullptr,&count),"node count");
    need(count>10,"incomplete loop body");
    nodes=count;
    ok(cudaGraphInstantiate(&exec,graph,0),"instantiate");
    std::cout<<"device_loop_nodes="<<nodes<<" temp_bytes="<<bytes<<'\n';
  }
};

Loop::Loop(Grid& grid):data_(nullptr) {
  auto ptr=std::make_unique<Impl>();
  need(!grid.device_event,"duplicate GPU event cursor");
  ptr->grid=&grid;
  ok(cudaMalloc(&ptr->status,sizeof(Summary)),"status memory");
  ok(cudaMallocHost(&ptr->host,sizeof(Summary)),"result memory");
  grid.device_event=&ptr->status->event;
  grid.device_launches=&ptr->status->scored;
  data_=ptr.release();
}
Loop::~Loop() noexcept {delete data_;}
unsigned Loop::nodes() const {return data_->nodes;}
void Loop::reset(StepperInterface& step,int event) {
  auto& d=*data_;
  auto& s=dynamic_cast<CoreStateDevice&>(step.state());
  need((!d.state || d.state==&s) && event==d.event+1 && event==d.grid->event,"batch order");
  d.state=&s;
  d.stream=device().stream(s.stream_id()).get();
  d.event=event;
  clear_summary<<<1,1,0,d.stream>>>(d.status,event);
  ok(cudaGetLastError(),"event counter");
}
Summary Loop::drain(StepperInterface& step,StepperInput const& input) {
  auto& d=*data_;
  auto& s=*d.state;
  auto const& actions=input.actions->actions().step();
  need(!actions.empty() && actions.front()->label()=="extend-from-primaries",
       "primary insertion must precede physical actions");
  // The producer and this prologue run on the same stream. Only the GPU
  // examines the generated count until the entire shower has finished.
  actions.front()->step(*input.params,s);
  auto primary=ExtendFromPrimariesAction::find_action(*input.params);
  need(primary && !get<PrimaryStateData<MemSpace::device>>(s.aux(),primary->aux_id()).count,
       "unconsumed primaries");
  if(!d.exec) {
    d.capacity=s.initializer_capacity();
    d.secondaries=step.secondary_capacity();
    d.build(input);
  }
  auto pre=s.host_counters().value();
  pre.num_initializers=input.primary_capacity;
  need(d.bound==d.addresses(),"captured device buffers changed");
  need(d.capacity==s.initializer_capacity() && d.secondaries==step.secondary_capacity() &&
       enough(pre,d.capacity,d.secondaries),"insufficient initializers");
  ok(cudaGraphLaunch(d.exec,d.stream),"launch");
  // Both the independent tally and the native Celeritas state snapshot are
  // copied in stream order. Only the latter needs a completion wait.
  ok(cudaMemcpyAsync(d.host,d.status,sizeof(Summary),cudaMemcpyDeviceToHost,d.stream),"loop counters");
  s.async_copy_counters();
  s.host_counters().sync();
  Summary result=*d.host;
  auto const& c=s.host_counters().value();
  need(result.event==d.event && result.iterations && !result.failed && result.active &&
       result.generated==input.primary_capacity && result.scored==result.iterations &&
       !c.num_alive && !c.num_initializers && !c.num_pending && !c.num_errored &&
       !c.num_cut && !result.cuts && c.num_vacancies==s.size(),"incomplete GPU loop");
  d.grid->launches+=result.scored;
  return result;
}

RunReport Loop::run(StepperInterface& step,StepperInput const& input,
                    lattice_source::Store& source,lattice_precision::Device& precision,
                    ParticleId id,int packet,int goal_bp,unsigned initial,unsigned current) {
  using Timer=std::chrono::steady_clock;
  auto begin=Timer::now();
  auto& d=*data_;
  auto& state=dynamic_cast<CoreStateDevice&>(step.state());
  auto const& actions=input.actions->actions();
  auto stream_id=state.stream_id();
  int planned=d.grid->batch_count;
  unsigned width=d.grid->pool_primaries ? planned : 1;
  bool study=width>1 || d.grid->history_rng;
  if(study) need(planned>=2 && planned<=3 && !goal_bp && packet==50 &&
                 !d.grid->ct_mode && d.grid->independent.blocks==unsigned(planned) &&
                 d.grid->site_bp<0 && !d.grid->voxel_rse &&
                 (width==1 || d.grid->pool_primaries==unsigned(source.count())),
                 "invalid pool boundary");
  int groups=planned/int(width);
  auto count=static_cast<size_type>(source.count())*width;
  need(CELERITAS_RESEED==CELERITAS_RESEED_TRACKSLOT,"series requires track-slot reseeding");
  need(!d.exec && !d.state && d.event==-1 && planned>0 && planned<=lattice_limits::max_packets &&
       packet>=1 && packet<=200 && packet==source.packet() &&
       (width==1 ? count==input.primary_capacity : count<=input.primary_capacity) &&
       !actions.step().empty() && actions.step().front()->label()=="extend-from-primaries" &&
       actions.end_transport().empty(),"unexpected run boundary or callbacks");
  need(!goal_bp || (packet==50 && planned>=14 && planned<=lattice_limits::max_blocks && !(planned%2)),
       "unsupported precision schedule");
  d.state=&state;
  d.stream=device().stream(stream_id).get();
  auto dst=lattice_source::prepare(step,input,source,width);
  d.capacity=state.initializer_capacity();
  d.secondaries=step.secondary_capacity();
  auto pre=state.host_counters().value();
  pre.num_initializers=count;
  need(enough(pre,d.capacity,d.secondaries),"insufficient initial capacity");
  d.prepare(input);
  d.profile.prepare(groups);
  if(d.grid->slot_audit) d.slot_audit.prepare(state.size(),d.stream);
  if(d.grid->reaction_mask) d.reaction.prepare(input,state,d.grid->reaction_mask,d.stream);
  int nchecks=goal_bp ? planned/2-5 : 0;
  bool monitor=d.grid->site_bp>=0;
  bool voxels=d.grid->voxel_rse;
  bool ct=d.grid->ct_mode!=0;
  if(ct) d.target.prepare(*d.grid,d.stream);
  if(voxels) d.voxels.prepare(*d.grid);
  if(monitor) {
    need(packet==50 && planned<=lattice_limits::max_blocks &&
         (!(d.grid->site_bp || d.grid->orbit_bp>0 || d.grid->mid_bp>0) || goal_bp),
         "invalid per-site decision mode");
    d.sites.prepare(*d.grid,d.stream);
  }
  ok(cudaMalloc(&d.progress,sizeof(Progress)),"progress");
  ok(cudaMallocHost(&d.final_status,sizeof(Progress)),"progress result");
  ok(cudaMalloc(&d.log,sizeof(BatchReport)*planned),"batch records");
  ok(cudaMallocHost(&d.reports,sizeof(BatchReport)*planned),"batch results");
  ok(cudaMemsetAsync(d.log,0,sizeof(BatchReport)*planned,d.stream),"clear records");
  if(nchecks) {
    ok(cudaMalloc(&d.checks,sizeof(Checkpoint)*nchecks),"precision records");
    ok(cudaMallocHost(&d.history,sizeof(Checkpoint)*nchecks),"precision results");
    ok(cudaMemsetAsync(d.checks,0,sizeof(Checkpoint)*nchecks,d.stream),"clear precision");
  }
  auto capture=Timer::now();
  cudaGraphConditionalHandle outer{},inner{};
  cudaGraphNode_t root{},loop{};
  ok(cudaGraphConditionalHandleCreate(&outer,d.graph,1,cudaGraphCondAssignDefault),"batch condition");
  auto body=while_body(d.graph,outer,nullptr,&root);
  ok(cudaGraphConditionalHandleCreate(&inner,body,0,cudaGraphCondAssignDefault),"step condition");
  auto counters=state.ref().init.counters.data().get();
  auto primary=ExtendFromPrimariesAction::find_action(*input.params);
  auto slots=state.size();
  auto rng=get_ref<MemSpace::device>(*input.params->rng());
  // Only this graph-local XORWOW parameter copy may change. Retain the
  // original event * slot_count + slot subsequence mapping on the GPU.
  if(initial || current) {
    need(initial && current && rng.seed[0]==initial,"unexpected initial transport seed");
    rng.seed[0]=current;
  }
  auto const* cursor=d.grid->device_event;
  if(study) {
    need(d.grouped && rng.seed[0],"requires init_charge and nonzero seed");
    d.ownership.prepare(source.count(),width,planned,slots,d.capacity,d.status,
                        d.grid->history_rng ? rng.seed[0] : 0,d.stream);
  }
  capture_part(body,d.stream,nullptr,[&] {
    open_batch<<<1,1,0,d.stream>>>(d.progress,d.status);
    if constexpr (CELERITAS_RESEED == CELERITAS_RESEED_TRACKSLOT) {
      auto n=state.ref().rng.size();
      seed_tracks<<<(n+255)/256,256,0,d.stream>>>(rng,state.ref().rng,cursor,d.progress);
    }
    input.params->init()->reset_track_ids(stream_id,&state.ref().init);
    source.capture(dst,id,stream_id,cursor,planned,width);
    state.initialize_counters(count);
    actions.step().front()->step(*input.params,state);
    if(d.profile.rows) step_profile::start<<<1,1,0,d.stream>>>(d.profile.rows,cursor);
    verify_primaries<<<1,1,0,d.stream>>>(inner,d.status,counters,count,slots);
    ok(cudaPeekAtLastError(),"capture primary gate");
  });
  need(primary && !get<PrimaryStateData<MemSpace::device>>(state.aux(),primary->aux_id()).count,
       "missing captured insertion");
  auto transport=while_body(body,inner,last_node(body),&loop);
  auto before=d.grid->launches;
  capture_part(transport,d.stream,nullptr,[&] {d.sequence(input,inner);});
  need(d.grid->launches==before+1,"expected one captured tally action");
  d.grid->launches=before;
  capture_part(body,d.stream,loop,[&] {
    auto scores=precision.capture(d.stream,cursor,packet,source.hashes(),goal_bp,d.checks,width);
    if(monitor) d.sites.capture(d.stream,cursor,d.checks);
    if(voxels) d.voxels.capture(d.stream,cursor);
    if(ct) d.target.capture(d.stream,cursor);
    close_batch<<<1,1,0,d.stream>>>(outer,d.progress,d.status,counters,groups,slots,count,
                                   packet*width,source.hashes(),scores,d.log,d.checks,width);
    ok(cudaPeekAtLastError(),"batch decision");
  });
  if(ct) capture_part(d.graph,d.stream,root,[&] {
    d.target.finish(d.stream,&d.progress->completed);
  });
  if(voxels) capture_part(d.graph,d.stream,root,[&] {
    d.voxels.finish(d.stream,&d.progress->completed);
  });
  std::size_t steps=0,prefix=0;
  ok(cudaGraphGetNodes(transport,nullptr,&steps),"physical action nodes");
  ok(cudaGraphGetNodes(body,nullptr,&prefix),"batch action nodes");
  need(steps>10 && prefix>5 && d.bound==d.addresses(),"missing or relocated graph data");
  d.nodes=steps;
  ok(cudaGraphInstantiate(&d.exec,d.graph,0),"instantiate nested loop");
  std::cout<<"device_loop_nodes="<<d.nodes<<" temp_bytes="<<d.bytes<<'\n';
  ok(cudaMemsetAsync(d.progress,0,sizeof(Progress),d.stream),"clear batch counters");
  RunReport result;
  result.width=width;
  auto launch=Timer::now();
  ok(cudaGraphLaunch(d.exec,d.stream),"single transport launch");
  ++result.launches;
  // Transfer capacity-sized reports once. In particular there is no poll,
  // copy, host node or callback between batches or statistical decisions.
  ok(cudaMemcpyAsync(d.final_status,d.progress,sizeof(Progress),cudaMemcpyDeviceToHost,d.stream),
     "final status");
  ok(cudaMemcpyAsync(d.reports,d.log,sizeof(BatchReport)*planned,cudaMemcpyDeviceToHost,d.stream),
     "batch reports");
  if(nchecks) ok(cudaMemcpyAsync(d.history,d.checks,sizeof(Checkpoint)*nchecks,
                                 cudaMemcpyDeviceToHost,d.stream),"precision history");
  d.reaction.transfer();
  d.slot_audit.transfer(d.stream);
  if(monitor) d.sites.transfer(d.stream);
  if(voxels) d.voxels.transfer(d.stream);
  if(ct) d.target.transfer(d.stream);
  state.async_copy_counters();
  state.host_counters().sync();
  if (study) {
    auto finished=Timer::now();
    // The wait includes the existing counter copies. Do not add a device fence.
    std::cout<<"ct_loop_prepare_s="<<std::chrono::duration<double>(capture-begin).count()
             <<" graph_build_s="<<std::chrono::duration<double>(launch-capture).count()
             <<" graph_and_counters_s="<<std::chrono::duration<double>(finished-launch).count()<<'\n';
  }
  ++result.waits;
  auto const& c=state.host_counters().value();
  int done=d.final_status->completed;
  if(d.final_status->failed)
    throw std::runtime_error("GPU run failed at batch "+std::to_string(done)
                            +" code "+std::to_string(d.final_status->failed));
  need(done>0 && done<=groups && !c.num_alive && !c.num_initializers && !c.num_pending &&
       !c.num_errored && !c.num_cut && c.num_vacancies==slots,"incomplete run");
  result.starts=d.final_status->starts;
  result.seeded_slots=d.final_status->seeded_slots;
  result.status_bytes=sizeof(Progress);
  result.nodes=prefix;
  need(result.starts==unsigned(done) && result.seeded_slots==size_type(done)*slots,
       "unexpected reseeding count");
  std::uint64_t sum=0;
  for(int i=0;i<done;++i) {
    auto const& r=d.reports[i];
    auto const& v=r.stats;
    sum+=v.active;
    need(v.event==i && v.iterations && !v.failed && v.active && !v.cuts &&
         v.scored==v.iterations && v.generated==count && v.iterations<=10000 &&
         r.cumulative_steps==sum,"invalid batch report");
    d.grid->launches+=v.scored;
    result.reports.push_back(r);
  }
  need(sum==d.final_status->steps,"inconsistent device step count");
  for(int i=done;i<planned;++i)
    need(!d.reports[i].stats.generated && !d.reports[i].cumulative_steps,"overshot stop");
  if(nchecks) {
    need(done>=14 && !(done%2),"invalid adaptive prefix");
    for(int i=0;i<nchecks;++i) {
      auto const& h=d.history[i];
      int n=12+2*i;
      if(n>done) {
        need(!h.blocks && !h.source,"unexpected checkpoint");
        continue;
      }
      need(h.blocks==n && h.source && !h.elapsed && (n==done || h.streak<2),
           "invalid device checkpoint");
      result.checks.push_back(h);
    }
  }
  need(done==groups || (nchecks && result.checks.back().streak==2),"unexplained early stop");
  d.reaction.verify(d.grid->launches);
  d.slot_audit.save(sum);
  d.profile.write(result.reports,slots);
  d.ownership.write(result.reports);
  if(monitor) d.sites.write(done);
  if(voxels) d.voxels.write(done);
  if(ct) d.target.write(done);
  source.complete(done*width);
  std::cout<<"device_batch_nodes="<<prefix<<" graph_launches="<<result.launches
           <<" completion_waits="<<result.waits
           <<" reports_bytes="<<sizeof(BatchReport)*planned<<" checkpoints_bytes="
           <<sizeof(Checkpoint)*nchecks<<" status_bytes="<<sizeof(Progress)<<'\n';
  return result;
}
} // namespace lattice_loop
