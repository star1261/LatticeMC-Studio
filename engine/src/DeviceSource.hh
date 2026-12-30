#pragma once
#include "CounterSource.hh"
#include "celeritas/phys/Primary.hh"

namespace lattice_source {
// The only host upload is a short, immutable source description once per
// process. Primaries are written straight into Celeritas auxiliary storage.
class Store {
 public:
  Store(Parameters const&,int packet,int batches,lattice_points::Set const* pattern=nullptr);
  // Qualification only. Inspect the actual converted Celeritas records
  // immediately before insertion. Never enabled for performance tests.
  void enable_replay(Parameters const& host) { audit_=&host; }
  ~Store() noexcept;
  Store(Store const&)=delete;
  Store& operator=(Store const&)=delete;
  void fill(celeritas::Primary* dst,celeritas::ParticleId id,
            celeritas::StreamId stream,int event);
  // Capture exactly once for a whole run. The device event cursor selects
  // the source prefix and the output bin even on repeated graph iterations.
  void capture(celeritas::Primary*,celeritas::ParticleId,celeritas::StreamId,
               int const* event,int planned,unsigned width);
  void complete(int events);
  void download(int events,u64* host_hashes,u32* incident,u32* angles=nullptr);
  u64 const* hashes() const {return hash_;}
  int count() const {return packet_*photons_;}
  int packet() const {return packet_;}
  int events() const {return submitted_;}
  u64 replayed() const {return checked_;}
 private:
  Parameters* p_{};
  u64* hash_{};
  u32* spectrum_{};
  u32* angles_{};
  int packet_,batches_,photons_,bins_,submitted_{};
  Parameters const* audit_{};
  lattice_points::Set const* host_pattern_{};
  lattice_points::Set* pattern_{};
  bool captured_{};
  u64 checked_{};
};
}
