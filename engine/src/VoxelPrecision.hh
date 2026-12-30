#pragma once
#include "Score.hh"
struct CUstream_st;

namespace lattice_precision {
// Optional read-only per-voxel uncertainty monitor for the whole-run graph.
// The two double buffers live on the device. A single float map is returned
// after the last batch. No per-event or per-batch volume copies.
class VoxelMonitor {
 public:
  VoxelMonitor()=default;
  VoxelMonitor(VoxelMonitor const&)=delete;
  VoxelMonitor& operator=(VoxelMonitor const&)=delete;
  ~VoxelMonitor() noexcept;
  void prepare(Grid const&);
  void capture(CUstream_st*,int const* cursor);
  void finish(CUstream_st*,int const* completed);
  void transfer(CUstream_st*);
  float const* data() const {return host_;}
  void write(int completed) const;
 private:
  Grid const* grid_{};
  double *previous_{},*m2_{};
  float *map_{},*host_{};
  int size_{};
};
} // namespace lattice_precision
