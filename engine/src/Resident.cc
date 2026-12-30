#include "Resident.hh"
#include "celeritas/track/ExtendFromPrimariesAction.hh"
#include "celeritas/global/CoreParams.hh"
#include "corecel/data/AuxStateVec.hh"
#include "corecel/data/CollectionBuilder.hh"
#include <stdexcept>
#include <algorithm>
namespace lattice_source {
celeritas::Primary* prepare(celeritas::StepperInterface& step,
                            celeritas::StepperInput const& input,Store& device,unsigned width) {
  using namespace celeritas;
  // Deliberately restricted to an empty event boundary. We never overwrite a
  // queued initializer or mix a host-staged submission with a device batch.
  auto& state=dynamic_cast<CoreState<MemSpace::device>&>(step.state());
  const auto n=static_cast<size_type>(device.count())*width;
  if(!input || input.stream_id!=state.stream_id() || step.has_outstanding_result() ||
     step.num_buffered_primaries() || !step.staged_primaries().empty() || n>step.primary_capacity())
    throw std::runtime_error("Device primary submission conflict");
  auto const& old=state.host_counters().value();
  if(old.num_initializers || old.num_alive || old.num_pending || old.num_vacancies!=state.size())
    throw std::runtime_error("Previous batch has not drained");
  // The same worst-case capacity as Stepper::async for an empty queue.
  state.reserve_initializers(std::max(n,n-std::min(n,old.num_vacancies)+step.secondary_capacity()));
  auto action=ExtendFromPrimariesAction::find_action(*input.params);
  if(!action) throw std::runtime_error("Missing primary action");
  auto& p=get<PrimaryStateData<MemSpace::device>>(state.aux(),action->aux_id());
  if(p.count) throw std::runtime_error("Stale primary storage");
  if(p.storage.size()<n) {
    p.storage={};
    resize(&p.storage,n);
  }
  p.count=n;
  return p.storage.data().get();
}
void enqueue(celeritas::StepperInterface& step,celeritas::StepperInput const& input,
             Store& device,celeritas::ParticleId id,int event) {
  auto dst=prepare(step,input,device);
  auto& state=dynamic_cast<celeritas::CoreState<celeritas::MemSpace::device>&>(step.state());
  device.fill(dst,id,state.stream_id(),event);
  state.initialize_counters(device.count());
}

celeritas::StepperResult start(celeritas::StepperInterface& step,
                               celeritas::StepperInput const& input,
                               Store& device,celeritas::ParticleId id,int event) {
  using namespace celeritas;
  auto& state=dynamic_cast<CoreState<MemSpace::device>&>(step.state());
  enqueue(step,input,device,id,event);
  auto action=ExtendFromPrimariesAction::find_action(*input.params);
  auto& p=get<PrimaryStateData<MemSpace::device>>(state.aux(),action->aux_id());
  const auto n=static_cast<size_type>(device.count());
  // ExtendFromPrimariesAction runs in its usual position and consumes p.
  // Keep the stepper's own counter snapshot current for the next reservation.
  input.actions->step(*input.params,state);
  state.async_copy_counters();
  state.host_counters().sync();
  auto const& a=state.host_counters().value();
  if(p.count || a.num_pending || a.num_generated!=n)
    throw std::runtime_error("Device primaries were not fully consumed");
  return StepperResult{a.num_generated,a.num_initializers,a.num_active,a.num_alive,a.num_cut,a.num_errored};
}
} // namespace lattice_source
