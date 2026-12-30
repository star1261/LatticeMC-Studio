#pragma once
#include "Precision.hh"
#include "SiteLayout.hh"
#include "Orbit.hh"
#include "Midpoints.hh"
struct CUstream_st;

namespace lattice_sites {
class Monitor {
 public:
  Monitor()=default;
  Monitor(Monitor const&)=delete;
  Monitor& operator=(Monitor const&)=delete;
  ~Monitor() noexcept;
  void prepare(Grid const&,CUstream_st*);
  void capture(CUstream_st*,int const*,Checkpoint*);
  void transfer(CUstream_st*);
  void write(int done) const;
 private:
  Grid const* grid_{};
  Layout layout_;
  Range* ranges_{};
  int* indices_{};
  Reading *records_{},*host_{};
  int count_{},capacity_{},ordinary_{};
  std::vector<Midpoint> edges_;
  std::size_t size_{};
  std::vector<Orbit> groups_;
  Orbit* groups_device_{};
  Reading *orbit_records_{},*orbit_host_{};
  std::size_t orbit_bytes_{};
};
} // namespace lattice_sites
