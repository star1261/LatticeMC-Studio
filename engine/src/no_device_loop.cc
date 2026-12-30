// The other simulation modes do not require CUDA conditional graphs.
#include "DeviceLoop.hh"
#include <stdexcept>
namespace lattice_loop {
namespace {
[[noreturn]] void unavailable() {
  throw std::runtime_error("Conditional CUDA graphs unavailable in this build. Select urban-resident.");
}
}
Loop::Loop(Grid&):data_(nullptr) {unavailable();}
Loop::~Loop() noexcept=default;
unsigned Loop::nodes() const {unavailable();}
void Loop::reset(celeritas::StepperInterface&,int) {unavailable();}
Summary Loop::drain(celeritas::StepperInterface&,celeritas::StepperInput const&) {unavailable();}
RunReport Loop::run(celeritas::StepperInterface&,celeritas::StepperInput const&,
    lattice_source::Store&,lattice_precision::Device&,celeritas::ParticleId,int,int,unsigned,unsigned) {unavailable();}
}
