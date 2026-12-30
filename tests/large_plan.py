"""Full synthetic native CT trial. Run from the repo under test on Windows."""
import argparse
from pathlib import Path
import sys
import time

sys.path.insert(0,str(Path.cwd()))
import settings as st
import longjob
import records
import workbench

def run(root,mode,packets):
    spec=st.read(root/"queue-phantom.json")
    case=root/"cases"/"ctsynthetic"
    cfg=dict(spec["config"],packets=packets)
    st.check(cfg["case_id"]==case.name and len(cfg["points"])==33 and not cfg["adaptive"]
             and st.sha(case/"case.json")==spec["case_sha"] and cfg["scoring"]["storage"]=="full"
             and cfg["scoring"]["grid"]=={"spacing_mm":"native"},"Wrong synthetic fixture")
    if mode=="cpu":cfg["engine"]="cpu"
    if mode=="major":cfg["flight"]="woodcock"
    if mode in st.CT_ACCELERATION and st.session_flight(mode)!="standard":
        cfg["flight"]=st.session_flight(mode)
    cfg=st.validated(cfg,case.parent)
    submit=workbench.launch
    if mode in st.CT_ACCELERATION:
        submit=workbench.desktop_driver(cfg)
        st.check(submit.ct_session.driver_mode=="--session-"+mode,"Wrong desktop route")
    elif mode not in ("baseline","cpu"):
        class Driver(workbench._CTSession):
            driver_mode="--session-"+mode
        def submit(*args):
            raise AssertionError("Missing resident session")
        submit.ct_session=Driver
    path=root/f"{mode}-{packets}.json"
    if path.exists():
        job=root/"results"/st.read(path)["job"]
        st.check(job.resolve().parent==root/"results" and st.read(job/"request.json")==cfg,"Wrong retry")
        if (job/records.RECEIPT).exists():
            records.verify(job,case.parent)
            print(mode,"already verified",flush=True)
            return
    else:
        job=records.request(root/"results",case.parent,cfg)
        st.write(path,dict(job=job.name,mode=mode,packets=packets))
    print("RUN",mode,job.name,len(st.segment_plan(cfg)),st.photons_per_packet(cfg["points"])*packets,flush=True)
    start=time.monotonic()
    def update(live):
        print(mode,"segments",live["segments"],"photons",live["photons"],"seconds",round(time.monotonic()-start,2),flush=True)
    def report(n,msg):
        if n<0:print(msg,flush=True)
    longjob.execute(job,case.parent,cfg,submit,report,update)
    elapsed=time.monotonic()-start
    data=records.verify(job,case.parent)
    st.check(data["status"]["packets"]==packets,"Incomplete fixed count")
    print("VERIFIED",mode,"through publication",round(elapsed,3),
          "including independent replay",round(time.monotonic()-start,3),flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root",type=Path)
    ap.add_argument("mode",choices=("baseline","cpu",*st.LARGE_TRIALS,*st.CT_ACCELERATION))
    ap.add_argument("--packets",type=int,choices=(200,9800),default=9800)
    a=ap.parse_args()
    run(a.root.resolve(),a.mode,a.packets)
