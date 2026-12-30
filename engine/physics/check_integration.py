"""Check the in-tree 0.15 photoelectric dispatch wiring without building or running it."""
from pathlib import Path
import hashlib
import re

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

# These are ordered source landmarks, not a substitute for tracing a live action.
# Keep them short enough to allow formatting changes and unrelated edits.
LANDMARKS = {
    "CMakeLists.txt": (
        "project(LatticeGPUStudio VERSION 0.15.0 LANGUAGES CXX CUDA)",
        "src/gamma_action.cu", "src/device_loop.cu", "src/post_queue.cu",
        "target_sources(lattice_gpu PRIVATE physics/Epics2017.cc)",
    ),
    "rect/nav/StudioCt.cmake": (
        "target_include_directories(lattice_gpu BEFORE PRIVATE", "STUDIO_CT_NAV=1",
    ),
    "src/main.cc": (
        "input.actions=lattice_gamma::dispatch(gamma_,*core,input.actions,charged)",
    ),
    "src/GeneralGamma.cc": ('"/epics2017/phot/pe-"',),
    "physics/Epics2017.cc": (
        'params->LivermoreDataDir()=="epics_2017"',
        'actions.find_action("photoel-livermore")', 'general->GetEmProcess("phot")',
        "auto model=assemble(*old,*core.particle(),*core.material(),*reference,audit)",
        "model->device_ref().xs.elements.size()==audit.elements",
        "pe_final_source=epics2017", "return model;",
    ),
    "src/gamma_action.cu": (
        '#include "../physics/Epics2017.hh"',
        "auto epics=studio::epics2017::make_action(core);", "ActionRegistry execution;",
        "if (id==epics->action_id()) {execution.insert(epics);",
        "auto candidate=std::make_shared<ActionSequence>(execution,",
        "auto const& current=candidate->actions();", "auto const& act=*current.step()[i];",
        "if (act.action_id()==epics->action_id())",
        "if(epics_seen || &act!=dynamic_cast<CoreStepActionInterface const*>(epics.get()))",
        "epics_seen=true;", "if(!epics_seen) throw", "pe_final_dispatch=epics2017",
        "return candidate;",
    ),
    "src/device_loop.cu": (
        "for(auto const& a:input.actions->actions().step())", "reaction.dispatch(*a,p,*state)",
    ),
    "src/post_queue.cu": (
        'tags[groups]={"ioni-moller-bhabha","brems-sb","brems-rel","photoel-livermore"',
        "case 3: kern::submit(core,state,q,"
        "LivermorePEExecutor{dynamic_cast<LivermorePEModel const&>(a).device_ref()}",
    ),
    "src/PostQueue.cuh": (
        "i<size;i+=blockDim.x*gridDim.x", "slot=q.slots[g*q.capacity+i]",
        "CoreTrackView track(*params,*state,ThreadId{slot})", "apply(track);",
        "launch_blocks(policy(),q.group,q.capacity)", "launch_threads(policy(),q.group)",
        "process<<<blocks,threads,0,stream>>>",
    ),
}


def check_source(name, source):
    if name.endswith((".cmake", ".txt")):
        source = re.sub(r"#.*", "", source)
    else:
        source = re.sub(r"//[^\n]*|/\*.*?\*/", "", source, flags=re.S)
    compact = "".join(source.split())
    offset = 0
    for token in LANDMARKS[name]:
        needle = "".join(token.split())
        pos = compact.find(needle, offset)
        if pos < 0:
            raise ValueError(f"{name} 的光电效应接入点缺失或顺序改变，请复核 {token}")
        offset = pos + len(needle)


def check_integration():
    hashes = {}
    for name in (*LANDMARKS, "physics/Epics2017.hh", "physics/check_epics2017.cc",
                 "src/StudioMedia.hh", "src/WaterPhantom.hh", "src/QueuePolicy.hh",
                 "src/GeneralGamma.hh", "src/FlightBands.hh", "src/Woodcock.cuh",
                 "src/SameMaterial.cuh", "src/TrackPool.cuh", "src/StepProfile.cuh",
                 "src/charged_lanes.cu", "src/device_source.cu", "src/device_precision.cu",
                 "src/Resident.cc", "src/score.cu", "src/Score.hh", "src/DeviceLoop.hh",
                 "src/DevicePrecision.hh", "src/DeviceSource.hh", "src/Resident.hh"):
        content = (ROOT / name).read_bytes()
        if name in LANDMARKS:
            check_source(name, content.decode("utf-8"))
        hashes[name] = hashlib.sha256(content).hexdigest()
    return hashes


if __name__ == "__main__":
    check_integration()
    print("PASS 0.15 光电效应接入位置检查通过，仅检查源码。")
