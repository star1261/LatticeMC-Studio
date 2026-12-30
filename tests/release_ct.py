"""Replay the desktop CT routes against the verified synthetic pilot archives."""
import argparse
import shutil
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import longjob
import records
import settings as st
import study_job as sj
import workbench
from large_compare import path as pilot_path


def verify_route(root,source,mode,flight,packets):
    reference=pilot_path(source,mode,200)
    base=st.read(reference/"request.json")
    st.check(base["case_id"]=="ctsynthetic" and len(base["points"])==33 and
             base["packets"]==200 and base["scoring"]["storage"]=="full","Missing pilot")
    records.verify(reference,source/"cases")
    original=st.read(reference/"gpu"/sj.LEDGER)["entries"]
    st.check(len(original)==2 and all(r.get("pool_trial")==mode for r in original),
             "Expected two pilot segments for "+mode)
    cfg=dict(base,case_id="ctrelease",packets=packets)
    if flight!="standard":cfg["flight"]=flight
    cases=root/"cases"
    cfg=st.validated(cfg,cases)
    job=records.request(root/"results",cases,cfg)
    print("START",mode,packets,job.name,flush=True)
    longjob.execute(job,cases,cfg,workbench.desktop_driver(cfg),lambda *_:None,lambda _:None)
    result=records.verify(job,cases)
    st.check(result["status"]["packets"]==packets,"Unexpected endpoint")
    actual=st.read(job/"gpu"/sj.LEDGER)["entries"]
    expected="fast-hybrid" if flight=="hybrid" else {"combined":"fast","walk":"fast-walk","major":"fast-major"}[mode]
    st.check(len(actual)==packets//100 and all(r["pool_trial"]==expected for r in actual),
             "The desktop did not run the requested driver")
    for row,ref in zip(actual,original[:len(actual)],strict=True):
        for key in ("seed","source","photons","incident_kev","hits"):
            st.check(row[key]==ref[key],"Changed "+key)
    peaks={}
    for field in (sj.SIGNALS,sj.BLOCKS):
        a,b=[np.memmap(folder/"gpu"/field,dtype="<f8",mode="r") for folder in (job,reference)]
        st.check(a.size*200==b.size*packets,"Mismatched scoring extent")
        worst=0.
        for start in range(0,a.size,1<<20):
            sl=slice(start,min(a.size,start+(1<<20)))
            delta=np.abs(a[sl]-b[sl])
            st.check(np.all(delta<=1.e-14+2.e-12*np.abs(b[sl])),"Pilot mismatch in "+field)
            worst=max(worst,float(delta.max()))
        peaks[field]=worst
    if flight=="hybrid":
        from hybrid_compare import strict_woodcock
        import large_compare as lc
        def proof(p,entries,name):
            info=lc.inspect_proofs(p,"gpu",name,entries)
            return info,None,np.memmap(p/"gpu"/sj.BLOCKS,dtype="<f8",mode="r").reshape(len(entries),2,-1)
        strict_woodcock(reference,job,proof(reference,original,mode),proof(job,actual,expected))
    summary=dict(mode=expected,packets=packets,photons=sum(r["photons"] for r in actual),
                 max_abs_MeV=peaks)
    print("VERIFIED",summary,flush=True)
    return summary


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("pilots",type=Path)
    p.add_argument("root",type=Path)
    p.add_argument("--hybrid-only",action="store_true",help="Replay only the new path against the Woodcock pilot")
    args=p.parse_args()
    source=args.pilots.resolve(strict=True)
    root=args.root.resolve()
    marker=st.read(source/"queue-phantom.json")
    case=source/"cases"/"ctsynthetic"
    st.check(marker["case_sha"]==st.sha(case/"case.json") and marker["shape"]==[153,153,113],
             "Synthetic CT fixture is missing")
    root.mkdir(parents=True,exist_ok=False)
    (root/"results").mkdir()
    target=root/"cases"/"ctrelease"
    target.mkdir(parents=True)
    for f in ("case.json","audit.json","ct-material.u8","gtv.bits","preview.png","scan.i16"):
        shutil.copyfile(records.regular(case/f),target/f)
    pilots=[("major","hybrid",200)]
    if not args.hybrid_only:
        pilots.extend([("combined","standard",100),("combined","standard",200),
                       ("walk","walk",200),("major","woodcock",200)])
    checks=[verify_route(root,source,*spec) for spec in pilots]
    st.write(root/"desktop-checks.json",checks)


if __name__=="__main__":
    main()
