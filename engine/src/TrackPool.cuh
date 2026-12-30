#pragma once
// Included by device_loop.cu. Celeritas 0.7.1 charge partition and secondary
// offsets follow InitTracksExecutor and ProcessSecondariesExecutor.
// Copyright Celeritas contributors. SPDX-License-Identifier: (Apache-2.0 OR MIT)
namespace pool {
using Seed=XorwowRngEngine::RngStateInitializer_t;
// Preserve the original owner and slot. Neighbouring lanes access one
// contiguous array per field, with no change to branch counters or RNG.
struct Counts {
  unsigned primaries[32];
  unsigned children[32];
  unsigned born[32];
  unsigned first[32];
  unsigned last[32];
  unsigned photon[32];
  unsigned electron[32];
  unsigned positron[32];
  unsigned invalid[32];
};
struct SlotView {
  unsigned& primaries;
  unsigned& children;
  unsigned& born;
  unsigned& first;
  unsigned& last;
  unsigned& photon;
  unsigned& electron;
  unsigned& positron;
  unsigned& invalid;
};
__host__ __device__ inline SlotView slot_counts(Counts* ptr,unsigned i) {
  auto& r=ptr[i/32];
  auto lane=i%32;
  return {r.primaries[lane],
          r.children[lane],
          r.born[lane],
          r.first[lane],
          r.last[lane],
          r.photon[lane],
          r.electron[lane],
          r.positron[lane],
          r.invalid[lane]};
}
struct State {
  Counts* rows{};
  Seed* seeds{};
  Summary const* step{};
  unsigned unit{},width{},blocks{},slots{},seed{};
  __device__ unsigned owner(unsigned i,PrimaryId id) const {
    auto key=id.unchecked_get();
    if(!id || key>=unit*width) {slot_counts(rows,i).invalid=1; return 0;}
    return width==1 ? unsigned(step->event) : key/unit;
  }
};

struct Start {
  detail::InitTracksExecutor native;
  State pool;
  __device__ void operator()(ThreadId tid) const {
    auto const& data=native.state->init;
    auto const& c=*data.counters.data();
    size_type n=min(c.num_vacancies,c.num_initializers);
    if(!(tid<n)) return;
    auto index=c.num_initializers-1-tid.unchecked_get();
    auto const& init=data.initializers[ItemId<TrackInitializer>{index}];
    unsigned i=tid.unchecked_get();
    unsigned block=pool.owner(i,init.sim.primary_id);
    auto row=slot_counts(pool.rows,pool.slots*block+i);
    if(init.sim.generation) ++row.children;
    else ++row.primaries;
    native(tid);
    if(!pool.seeds) return;
    // Reconstruct the destination of the native initializer. Verify it
    // before assigning a stream, including the track ID of each child.
    auto j=n-1-i;
    auto upto=data.indices[TrackSlotId{j}];
    bool neutral=upto!=(j ? data.indices[TrackSlotId{j-1}] : 0);
    auto dest=neutral ? upto-1
        : c.num_vacancies-(n-data.indices[TrackSlotId{n-1}])+(j-upto);
    if(dest>=c.num_vacancies) {row.invalid=1;return;}
    CoreTrackView track{*native.params,*native.state,data.vacancies[TrackSlotId{dest}]};
    auto sim=track.sim();
    if(sim.primary_id()!=init.sim.primary_id || sim.track_id()!=init.sim.track_id ||
       sim.generation()!=init.sim.generation) {row.invalid=1;return;}
    if(init.sim.generation) {
      track.rng()=pool.seeds[index];
    } else {
      Seed rng;
      auto key=native.params->rng.seed;
      key[0]=pool.seed;
      initialize_rng_state(key,block,init.sim.primary_id.unchecked_get()%pool.unit,rng);
      track.rng()=rng;
    }
  }
};

struct Finish {
  detail::ProcessSecondariesExecutor native;
  State pool;
  __device__ void operator()(ThreadId tid) const {
    unsigned i=tid.unchecked_get();
    TrackSlotId slot{i};
    CoreTrackView t{*native.params,*native.state,slot};
    auto sim=t.sim();
    if(sim.status()==TrackStatus::inactive) return;
    auto row=slot_counts(pool.rows,pool.slots*pool.owner(i,sim.primary_id())+i);
    unsigned step=pool.step->iterations+1;
    if(!row.first) row.first=step;
    row.last=step;
    auto charge=t.particle().charge().value();
    if(charge==0) ++row.photon;
    else if(charge<0) ++row.electron;
    else ++row.positron;
    auto const& c=t.counters();
    auto offset=c.num_secondaries-native.state->init.secondary_counts[slot];
    for(auto const& child:t.physics_step().secondaries()) if(child) {
      ++row.born;
      if(!offset || offset>c.num_initializers) {row.invalid=1;return;}
      if(pool.seeds) pool.seeds[c.num_initializers-offset]=t.rng().branch();
      --offset;
    }
    native(tid);
  }
};

struct Log {
  State data;
  ~Log() {
    if(data.rows) cudaFree(data.rows);
    if(data.seeds) cudaFree(data.seeds);
  }
  void prepare(unsigned unit,unsigned width,unsigned blocks,unsigned slots,unsigned capacity,
               Summary* status,unsigned seed,cudaStream_t stream) {
    data={nullptr,nullptr,status,unit,width,blocks,slots,seed};
    auto bytes=sizeof(Counts)*((std::size_t(slots)*blocks+31)/32);
    ok(cudaMalloc(&data.rows,bytes),"allocate block counts");
    ok(cudaMemsetAsync(data.rows,0,bytes,stream),"clear block counts");
    if(seed) ok(cudaMalloc(&data.seeds,sizeof(Seed)*capacity),"secondary streams");
  }
  void write(std::vector<BatchReport> const& reports) const {
    if(!data.rows) return;
    std::vector<Counts> rows((std::size_t(data.slots)*data.blocks+31)/32);
    ok(cudaMemcpy(rows.data(),data.rows,rows.size()*sizeof(Counts),cudaMemcpyDeviceToHost),
       "block counts");
    std::ofstream out("pool-blocks.csv");
    out<<"block,width,slots,history,first,last,primaries,born,children,photons,electrons,positrons\n";
    std::uint64_t sum=0;
    for(unsigned b=0;b<data.blocks;++b) {
      unsigned first=10001,last=0;
      std::uint64_t primary=0,born=0,children=0,g=0,e=0,p=0;
      for(unsigned i=0;i<data.slots;++i) {
        auto const row=slot_counts(rows.data(),b*data.slots+i);
        need(!row.invalid,"primary, vacancy or secondary stream mismatch");
        primary+=row.primaries; children+=row.children; born+=row.born;
        g+=row.photon; e+=row.electron; p+=row.positron;
        if(row.first && row.first<first) first=row.first;
        if(row.last>last) last=row.last;
      }
      auto const& report=reports.at(b/data.width);
      need(primary==data.unit && born==children && first<=last &&
           last<=report.stats.iterations && g+e+p>=primary+born,"lost or misassigned tracks");
      sum+=g+e+p;
      if((b+1)%data.width==0) need(sum==report.cumulative_steps,"block activity mismatch");
      out<<b<<','<<data.width<<','<<data.slots<<','<<bool(data.seeds)<<','<<first<<','<<last
         <<','<<primary<<','<<born<<','<<children<<','<<g<<','<<e<<','<<p<<'\n';
    }
    out.close();
    need(bool(out),"Cannot write pool proof");
    std::cout<<"pool_width="<<data.width<<" blocks="<<data.blocks<<" slots="<<data.slots
             <<" history_rng="<<bool(data.seeds)<<" pool_steps="<<sum<<'\n';
  }
};
} // namespace pool
