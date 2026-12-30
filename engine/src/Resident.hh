#pragma once
#include "DeviceSource.hh"
#include "celeritas/global/Stepper.hh"

namespace lattice_source {
// Reserve the actual Celeritas storage before capturing a repeated submission.
celeritas::Primary* prepare(celeritas::StepperInterface&,celeritas::StepperInput const&,Store&,unsigned width=1);
// Queue primaries on the device, without any synchronous host readback.
void enqueue(celeritas::StepperInterface&,celeritas::StepperInput const&,Store&,
             celeritas::ParticleId,int event);
// Reference scheduling: return the result of the first physical step.
celeritas::StepperResult start(celeritas::StepperInterface&,
                               celeritas::StepperInput const&,Store&,
                               celeritas::ParticleId,int event);
}
