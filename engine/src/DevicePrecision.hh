#pragma once
#include "Precision.hh"
struct CUstream_st;

namespace lattice_precision {

// Borrows the scoring allocation. Destroy the workspace before changing
// CUDA devices. A call reads only the completed prefix, even if the source
// producer has already filled hashes for the next set of packets.
class Device {
 public:
  explicit Device(Grid const&);
  ~Device() noexcept;
  Device(Device const&) = delete;
  Device& operator=(Device const&) = delete;

  // device_hashes must contain at least finished * packet uint64_t entries.
  Checkpoint checkpoint(int finished, int packet, std::uint64_t const* device_hashes,
                        int goal_bp, int prev_streak, double seconds);
  // For final output only. The original grid and its shards stay intact.
  void download(Batch* host, int finished);
  // Capture one batch reduction and an optional prefix test. One row is
  // written only for each eligible (600, 700, ...) packet count.
  Batch const* capture(CUstream_st*,int const* event,int packet,std::uint64_t const* hashes,
                       int goal_bp,Checkpoint* history,unsigned width=1);

 private:
  Batch const* regional(int finished);
  Batch const* parts_;
  int count_, shards_;
  Checkpoint* result_ = nullptr;
};

} // namespace lattice_precision
