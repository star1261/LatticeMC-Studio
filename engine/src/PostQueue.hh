#pragma once
// Compact dispatch of sparse reactions. A queue holds only the original slot
// numbers. State, geometry, random streams and secondary allocation stay in
// their original Celeritas track slots. Tested with single-stream 0.7.1.
#include "celeritas/global/CoreParams.hh"
#include "celeritas/global/CoreState.hh"
#include "celeritas/global/Stepper.hh"
#include <cuda_runtime.h>
#include <cstdint>

namespace lattice_queue {
using DeviceState=celeritas::CoreState<celeritas::MemSpace::device>;
using Action=celeritas::CoreStepActionInterface;
constexpr unsigned groups=8;
constexpr unsigned action_limit=64;
struct Map {
    unsigned char groups_by_action[action_limit]; // zero: leave original dispatch intact
};
struct Stats {
    unsigned size[groups];
    unsigned peak[groups];
    unsigned long long queued[groups];
    unsigned long long processed[groups];
    unsigned long long input_warps[groups];
    unsigned long long output_warps[groups];
    unsigned long long nonempty[groups];
    unsigned long long steps;
    unsigned errors;
};
struct View {
    Stats* stats;
    unsigned* slots;
    unsigned capacity;
    unsigned group;
    celeritas::ActionId action;
};

// Compiled with exactly the arithmetic settings of the ported models.
void photon(Action const&,celeritas::CoreParams const&,DeviceState&,View,cudaStream_t);

class Queue {
  public:
    Queue()=default;
    Queue(Queue const&)=delete;
    Queue& operator=(Queue const&)=delete;
    ~Queue() noexcept;
    void prepare(celeritas::StepperInput const&,DeviceState&,unsigned,cudaStream_t);
    bool dispatch(Action const&,celeritas::CoreParams const&,DeviceState&);
    void check_capture() const;
    void transfer();
    void verify(std::uint64_t) const;
  private:
    Stats* device_{};
    Stats* host_{};
    unsigned* slots_{};
    cudaStream_t stream_{};
    Map map_{};
    unsigned capacity_{},mask_{},used_{};
    unsigned ids_[groups]{};
};
} // namespace lattice_queue
