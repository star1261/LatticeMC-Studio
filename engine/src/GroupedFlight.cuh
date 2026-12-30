// Included in lattice_gamma::gpu. No process-global mutable dispatch state.
namespace grouped {
constexpr unsigned block=128;
using Flight=PhotonStep<true,true,FlightCache::off,Path::hybrid>;

__global__ void cache_planes(CoreParamsPtr<MemSpace::native> params,
                             CoreStatePtr<MemSpace::native> state,GroupPage* page) {
#if CELER_DEVICE_COMPILE
    // The CT and its axes are immutable until this resident context closes.
    // Build from the original navigator on the first step of each field.
    if (page->counts.steps!=1) return;
    CoreTrackView track(*params,*state,ThreadId{0});
    auto geo=track.geometry();
    celeritas::detail::StudioCtNav nav{geo};
    unsigned axis=blockIdx.x;
    // A classification hint only; the original navigator still decides.
    if (!threadIdx.x) page->planes.half[axis]=nav.half(axis);
    int count=nav.dim(axis);
    if (!nav.generic || count>GroupPlanes::limit) return;
    for (int j=threadIdx.x;j<=count;j+=blockDim.x)
        page->planes.edge[axis][j]=nav.edge(axis,j);
#endif
}

__global__ void classify(CoreParamsPtr<MemSpace::native> params, CoreStatePtr<MemSpace::native> state,
                         ParticleId gamma,GroupView q) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    CoreTrackView tr(*params,*state,ThreadId{i});
    bool take=tr.sim().status()==TrackStatus::alive && tr.particle().particle_id()==gamma;
    unsigned active=__ballot_sync(0xffffffffu,take);
    if (!take) return;
    unsigned key=unsigned(tr.particle().energy().value()>=delta_min_mev);
#if CELER_DEVICE_COMPILE
    if (key) {
        // Cache the authored half-size (not edge(dim), which can differ).
        // Exact boundary ties follow the navigator's inward-ray convention.
        auto geo=tr.geometry();
        auto x=geo.pos();
        bool interior=true;
        for (int a=0;a<3;++a) {
            double half=q.page->planes.half[a], u=fabs(x[a]);
            if (u>half || (u==half && !(x[a]*geo.dir()[a]<0.))) interior=false;
        }
        if (!interior) key=2;
    }
#endif
    auto& c=q.page->counts;
    unsigned pos=lattice_groups::reserve(c.used,active,key);
    if (pos>=q.capacity || tr.track_slot_id().unchecked_get()!=i) {
        atomicOr(&c.fault,1u);
        return;
    }
    // Two disjoint ends of the *same* high array. At most capacity
    // distinct tracks were classified. No extra per-track storage.
    unsigned dest=key==2 ? 2*q.capacity-1-pos : q.capacity*key+pos;
    q.slots[dest]=i;
}

template<unsigned Band,bool Integral=false>
__global__ void fly(CoreParamsPtr<MemSpace::native> params,CoreStatePtr<MemSpace::native> state,
                    Flight execute,GroupView q) {
    auto& c=q.page->counts;
    unsigned n=c.used[Band-1], inside=0;
    if constexpr (Band==2) {
        inside=n;
        n+=c.used[2];
    }
    unsigned start=blockIdx.x*blockDim.x+threadIdx.x;
    if (!start) c.photons[Band-1]+=n;
    if (n>q.capacity || n<inside || (Band==2 && c.used[0]>q.capacity-n)) {
        if (!start) atomicOr(&c.fault,2u);
        return;
    }
    for (unsigned i=start;i<n;i+=gridDim.x*blockDim.x) {
        unsigned pos=i;
        if constexpr (Band==2) {
            // Reverse the address transform, preserving each reservation's
            // lane order and restoring the original Celeritas ThreadId.
            pos=i<inside ? q.capacity+i : 2*q.capacity-1-(i-inside);
        }
        unsigned slot=q.slots[pos];
        if (slot>=q.capacity) {atomicOr(&c.fault,4u);continue;}
        CoreTrackView tr(*params,*state,ThreadId{slot});
        execute.template flight_step<Band,Integral>(tr,&q.page->planes);
    }
}

inline void initialize(State& s,CoreParams const& core) {
    auto storage=std::make_shared<GroupStorage>();
    auto& v=storage->view;
    v.capacity=core.tracks_per_stream();
    if (v.capacity!=98304 && v.capacity!=131072)
        throw std::runtime_error("Unexpected grouped CT capacity");
    int id{},sms{},low{},high{};
    check(cudaGetDevice(&id));
    check(cudaDeviceGetAttribute(&sms,cudaDevAttrMultiProcessorCount,id));
    // Choose one specialized kernel before graph capture. Keep the original
    // register footprint for sparse interfaces and independent score grids.
    v.integral=s.optical.integral();
    if (v.integral)
        check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&low,fly<1,true>,block,0));
    else
        check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&low,fly<1>,block,0));
    check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&high,fly<2>,block,0));
    if (sms<=0 || low<=0 || high<=0)
        throw std::runtime_error("Unable to size grouped CT launches");
    storage->sms=unsigned(sms);
    storage->resident[0]=unsigned(low);
    storage->resident[1]=unsigned(high);
    for (unsigned j=0;j<2;++j)
        v.blocks[j]=std::min(v.capacity/block,storage->sms*storage->resident[j]);
    check(cudaMalloc(&v.page,sizeof(GroupPage)+2*v.capacity*sizeof(unsigned)));
    v.slots=reinterpret_cast<unsigned*>(v.page+1);
    check(cudaMemset(v.page,0,sizeof(GroupCounts)));
    s.grouped=std::move(storage);
}

inline void launch(CoreParams const& p,CoreState<MemSpace::device>& state,Flight const& execute,GroupView q) {
    if (state.size()!=q.capacity || state.has_action_range() || !state.ref().track_slots.empty())
        throw std::runtime_error("Grouped photon dispatch requires unmapped slots");
    auto stream=celeritas::device().stream(state.stream_id()).get();
    if (!stream) throw std::runtime_error("Grouped photon dispatch needs a device stream");
    auto params=p.ptr<MemSpace::native>();
    auto data=state.ptr();
    check(cudaMemsetAsync(q.page->counts.used,0,sizeof(q.page->counts.used),stream));
    cache_planes<<<3,block,0,stream>>>(params,data,q.page);
    classify<<<q.capacity/block,block,0,stream>>>(params,data,execute.gamma,q);
    if (q.integral) fly<1,true><<<q.blocks[0],block,0,stream>>>(params,data,execute,q);
    else fly<1><<<q.blocks[0],block,0,stream>>>(params,data,execute,q);
    fly<2><<<q.blocks[1],block,0,stream>>>(params,data,execute,q);
    check(cudaGetLastError());
}

inline void report(GroupStorage const& g,unsigned long long expected) {
    auto const& v=g.view;
    GroupCounts h{};
    check(cudaMemcpy(&h,&v.page->counts,sizeof(h),cudaMemcpyDeviceToHost));
    if (h.fault || !h.steps || h.photons[0]+h.photons[1]!=expected ||
        expected+h.charged>static_cast<unsigned long long>(v.capacity)*h.steps)
        throw std::runtime_error("Invalid grouped photon or pre-step counts");
    std::cout<<"ct_grouped=1 slots="<<v.capacity<<" sms="<<g.sms
             <<" low_resident="<<g.resident[0]<<" high_resident="<<g.resident[1]
             <<" low_blocks="<<v.blocks[0]<<" high_blocks="<<v.blocks[1]
             <<" steps="<<h.steps<<" low="<<h.photons[0]<<" high="<<h.photons[1]
             <<" charged="<<h.charged<<" errors="<<h.fault<<" integral="<<int(v.integral)<<'\n';
    check(cudaMemset(v.page,0,sizeof(GroupCounts)));
}
} // namespace grouped
