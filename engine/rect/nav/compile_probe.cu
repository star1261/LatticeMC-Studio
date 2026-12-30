// Compile-only checks. There is no main, launcher or CUDA runtime call here.
// Force the same device-side template instantiations as the CT transport.
#include "celeritas/global/CoreTrackView.hh"
#include "celeritas/field/LinearPropagator.hh"
#include "celeritas/em/msc/UrbanMsc.hh"
#include "celeritas/geo/detail/BoundaryExecutor.hh"
#include "celeritas/alongstep/detail/MscApplier.hh"
#include "celeritas/alongstep/detail/MscStepLimitApplier.hh"
#include "celeritas/alongstep/detail/PropagationApplier.hh"
#include "celeritas/alongstep/detail/LinearTrackPropagator.hh"

namespace ct_compile_only {
using namespace celeritas;
using Params = CoreTrackView::ParamsRef;
using State = CoreTrackView::StateRef;
using Msc = DeviceCRef<UrbanMscData>;
static_assert(std::is_same_v<CoreGeoTrackView, OrangeTrackView>);

__global__ void initialize(Params const* p, State const* s,
                           TrackInitializer const* init, int* enabled) {
    CoreTrackView track{*p,*s,TrackSlotId{0}};
    track=*init;
    *enabled=track.geometry().studio_ct_exact();
}
__global__ void propagate(Params const* p,State const* s) {
    CoreTrackView track{*p,*s,TrackSlotId{0}};
    detail::PropagationApplier{detail::LinearTrackPropagator{}}(track);
}
__global__ void boundary(Params const* p,State const* s) {
    CoreTrackView track{*p,*s,TrackSlotId{0}};
    detail::BoundaryExecutor{}(track);
}
__global__ void limit_msc(Params const* p,State const* s,Msc const* msc) {
    CoreTrackView track{*p,*s,TrackSlotId{0}};
    detail::MscStepLimitApplier{UrbanMsc{*msc}}(track);
}
__global__ void apply_msc(Params const* p,State const* s,Msc const* msc) {
    CoreTrackView track{*p,*s,TrackSlotId{0}};
    detail::MscApplier{UrbanMsc{*msc}}(track);
}
} // namespace ct_compile_only
