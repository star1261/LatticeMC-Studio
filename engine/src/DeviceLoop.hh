#pragma once
#include "Score.hh"
#include "Precision.hh"
#include "celeritas/global/Stepper.hh"
#include <cstdint>
namespace lattice_source { class Store; }
namespace lattice_precision { class Device; }

namespace lattice_loop {
// GPU-controlled steps. Primary generation and insertion are in the same
// stream, with the first through final physical steps in a conditional graph.
struct Summary {
  int event{};
  unsigned iterations{},failed{},cuts{},generated{},scored{};
  std::uint64_t active{};
};
struct BatchReport {
  Summary stats;
  std::uint64_t cumulative_steps{};
};
struct RunReport {
  unsigned width=1; // logical score blocks per physical transport
  std::vector<BatchReport> reports;
  std::vector<Checkpoint> checks;
  unsigned launches{},waits{},nodes{},starts{},seeded_slots{},status_bytes{};
};
class Loop {
 public:
  explicit Loop(Grid&);
  ~Loop() noexcept;
  Loop(Loop const&)=delete;
  Loop& operator=(Loop const&)=delete;
  void reset(celeritas::StepperInterface&,int event);
  Summary drain(celeritas::StepperInterface&,celeritas::StepperInput const&);
  RunReport run(celeritas::StepperInterface&,celeritas::StepperInput const&,
                lattice_source::Store&,lattice_precision::Device&,celeritas::ParticleId,
                int packet,int goal_bp,unsigned initial=0,unsigned current=0);
  unsigned nodes() const;
 private:
  struct Impl;
  Impl* data_;
};
} // namespace lattice_loop
