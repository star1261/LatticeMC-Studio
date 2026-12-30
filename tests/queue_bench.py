"""Opt-in synthetic CT only. Prepare on the desktop, run under the WSL lab.
Use a fresh directory. No access to the workbench's cases or results.
"""
import argparse
import csv
from datetime import datetime
import itertools
import json
import math
from pathlib import Path
import re
import secrets
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import settings as st

CASE="ctsynthetic"
MODES=("baseline","sparse","compact","photo","separate")
MARKER="queue-phantom.json"


def make(root,small=False):
    import numpy as np
    import synthetic_ct as ct
    import anatomy
    root.mkdir(parents=True,exist_ok=False)
    (root/"results").mkdir()
    shape,spacing=(ct.REF_SHAPE,ct.SPACING) if small else ((153,153,113),(2.25,2.25,3.))
    grid=[(np.arange(n)-(n-1)/2)*s for n,s in zip(shape,spacing)]
    ids=ct.write_images(root/"images",False,grid=grid,spacing=spacing)
    ct.write_structure(root/"images",ids,levels=grid[2])
    # 4 x 3 x 3 minus three corners. Keep the 26 mm minimum separation.
    axes=(-26,0,26)
    points=list(itertools.product((-39,-13,13,39),axes,axes))
    omitted={(-39,-26,-26),(39,26,26),(-39,26,26)}
    with (root/"points.fcsv").open("x",encoding="utf8",newline="") as out:
        out.write("# CoordinateSystem = LPS\n# columns = id,x,y,z,ow,ox,oy,oz,vis,sel,lock,label,desc,associatedNodeID\n")
        w=csv.writer(out,lineterminator="\n")
        for i,p in enumerate(pt for pt in points if pt not in omitted):
            w.writerow([f"p{i}",*(ct.CENTER+p),1,0,0,0,1,1,0,f"Test-{i}","",""])
    case=root/"cases"/CASE
    anatomy.extract(destination=case,image=root/"images",reference=root/"images",
                    landmarks=root/"points.fcsv",roi="GTV")
    cfg=dict(st.example(case.parent,CASE),packets=100,engine="gpu",adaptive=False,save_grid=True,
             scoring=dict(grid=dict(spacing_mm="native"),storage="full"))
    cfg=st.validated(cfg,case.parent)
    st.check(len(cfg["points"])==33 and st.segment_plan(cfg)==[100],"Invalid synthetic layout")
    st.write(root/MARKER,dict(case_sha=st.sha(case/"case.json"),config=cfg,shape=shape))
    print("Prepared",shape,spacing,len(cfg["points"]),"spheres",flush=True)


def directory_id():
    return datetime.now().strftime("%Y%m%d-%H%M%S-")+secrets.token_hex(4)


def run(root,kind,mode,seed,*,flight_trial=None,pool_trial=None):
    import transport as tr
    marker=st.read(root/MARKER)
    cfg=dict(marker["config"],seed=seed)
    st.check(cfg["case_id"]==CASE and cfg["engine"]=="gpu" and not cfg["adaptive"]
             and cfg["packets"]==100 and len(cfg["points"])==33 and st.flight(cfg)=="standard"
             and marker["case_sha"]==st.sha(root/"cases"/CASE/"case.json"),"Invalid fixture")
    if flight_trial and flight_trial.woodcock:
        cfg["flight"]="woodcock"
    cfg=st.validated(cfg,root/"cases")
    owner=root/"results"/directory_id()
    part=owner/"staging"/directory_id()
    part.mkdir(parents=True,exist_ok=False)
    st.write(owner/"request.json",cfg)
    st.write(part/"request.json",st.segment_config(cfg,0))
    print("Trial",kind,mode,seed,part,flush=True)
    b=tr.Backend(part)
    if flight_trial:
        b.cache_trial=flight_trial.cache
    if kind=="trace":
        b.build=b.build.with_name(b.build.name+"-trace")
        b.exe=b.build/"lattice_gpu"
    class SingleField(tr.CTWorker):
        def prime(self):
            # One real resident submission, no speculative next request.
            self.following=None
    with b.lock(), (part/"build.log").open("xb",buffering=0) as handle:
        b.log=handle
        checked,ct=tr.job_config(part)
        b.doctor(True,include_nav=True)
        b.verified[b.exe]=st.sha(b.exe)
        b.session=SingleField(b)
        b.session.capacity=100
        b.session.owner=owner
        b.session.following=None
        try:
            prepared=b.prepare(checked,ct,"gpu",part)
            _,folder,env,_,_,_=prepared
            libraries=(folder/"libraries.log").read_text()
            st.check(("libcupti.so" in libraries)==(kind=="trace"),"Wrong diagnostic binary")
            if pool_trial:
                env.update(pool_trial.flags(kind))
            elif flight_trial:
                if flight_trial.policy:
                    env["LAB_CT_FLIGHT_TEST"]=flight_trial.policy
            elif mode!="baseline":
                env["LAB_CT_QUEUE"]=mode
            if kind=="audit":
                env["LAB_SLOT_AUDIT"]="1"
            started=time.monotonic()
            b.session.submit(*prepared[:3])
            b.simulate(checked,ct,"gpu",21,75,prepared)
        finally:
            b.session.close()
        elapsed=time.monotonic()-started
    log=(folder/"run.log").read_text(errors="replace")
    st.check(("ct_queue_policy=" not in log if mode=="baseline" or flight_trial or pool_trial else
              f"ct_queue_policy={mode} " in log),"Unexpected queue selection")
    st.check((folder/"slot-audit.u64").exists()==(kind=="audit") and
             (folder/"cuda-trace.csv").exists()==(kind=="trace"),"Unexpected instrumentation")
    times=re.findall(r"session_transport_s=([0-9.eE+-]+)",log)
    st.check(len(times)==1 and 0<float(times[0])<math.inf,"Invalid device timing")
    photons=st.photons_per_packet(cfg["points"])*cfg["packets"]
    report=dict(mode=mode,kind=kind,seed=seed,photons=photons,wall_s=elapsed,
                transport_s=float(times[0]),case=marker["case_sha"],binary=b.verified[b.exe],
                path=str(folder.relative_to(root)))
    if flight_trial:
        report["study"]="flight"
    if pool_trial:
        report.update(study="pool",slots=pool_trial.slots,width=pool_trial.width,
                      history=pool_trial.history)
    st.write(owner/"trial.json",report)
    print("RESULT",json.dumps(report),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=("make","trace","audit","time"))
    p.add_argument("root",type=Path)
    p.add_argument("--small",action="store_true")
    p.add_argument("--mode",choices=MODES,default="baseline")
    p.add_argument("--seed",type=int,default=171003529)
    args=p.parse_args()
    root=args.root.resolve()
    if args.action=="make":
        make(root,args.small)
    else:
        run(root,args.action,args.mode,args.seed)


if __name__=="__main__":
    main()
