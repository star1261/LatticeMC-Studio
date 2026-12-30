"""Synthetic CT replay, shared context vs fresh processes or cache vs control."""
import argparse
import io
import json
from pathlib import Path
import re
import sys
import time
import zipfile

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import anatomy
import longjob
import records
import settings as st
import study_job as sj
import synthetic_rois
import workbench


def cache_metrics(logs,mode):
    hits=refreshes=0
    for log in logs:
        markers=[s for s in log.splitlines() if b"ct_flight_cache=" in s]
        if mode is None:
            st.check(not markers,"对照组意外启用了查表复用。")
            continue
        st.check(len(markers)==1,"每段应有一条查表复用记录。")
        row=re.fullmatch(rb"ct_flight_cache=([12]) cache_hits=(\d+) cache_refreshes=(\d+)",markers[0])
        st.check(row and row[1]=={"reuse":b"1","verify":b"2"}[mode],"查表复用模式错误。")
        steps=re.findall(rb"^gamma_port_steps=(\d+) gamma_port_choices=\d+ invalid=0\r?$",log,re.M)
        h,r=int(row[2]),int(row[3])
        st.check(len(steps)==1 and h+r==int(steps[0]),"光子步数与查表次数不匹配。")
        hits+=h
        refreshes+=r
    if mode is not None:
        st.check(hits>0,"未覆盖查表复用路径。")
        return dict(mode=mode,hits=hits,refreshes=refreshes,hit_fraction=hits/(hits+refreshes))


def compare_histories(a,b):
    # Exact inputs and discrete counts, separate from floating point tallies.
    with zipfile.ZipFile(a/"gpu"/sj.PROOF) as left,zipfile.ZipFile(b/"gpu"/sj.PROOF) as right:
        st.check(left.namelist() and left.namelist()==right.namelist(),"输运归档分段不一致。")
        for name in left.namelist():
            with zipfile.ZipFile(io.BytesIO(left.read(name))) as x,zipfile.ZipFile(io.BytesIO(right.read(name))) as y:
                for item in ("packet-hashes.csv","incident.csv","series.csv","gamma-actions.csv"):
                    st.check(x.read(item)==y.read(item),f"{name} 的 {item} 不一致。")
                if "pool-blocks.csv" in x.namelist() or "pool-blocks.csv" in y.namelist():
                    st.check(x.read("pool-blocks.csv")==y.read("pool-blocks.csv"),"恢复后粒子归属已改变。")


def launcher(shared,cache,pool=None):
    if cache or pool:
        st.check(shared and ((cache in ("verify","reuse") and not pool) or
                            (pool in ("pool","history","positron") and not cache)),"常驻验证模式错误。")
        class TrialSession(workbench._CTSession):
            driver_mode=f"--session-cache-{cache}" if cache else f"--session-{pool}"
        def submit(*args):
            raise AssertionError("Trial must use the resident driver")
        submit.ct_session=TrialSession
        return submit
    return workbench.launch if shared else lambda p,r:workbench.launch(p,r)


def replay(root, case, cfg, shared, pause=False, cache=None,pool=None):
    submit=workbench.desktop_driver(cfg) if pool=="desktop" else launcher(shared,cache,pool)
    job=records.request(root/"results",case.parent,cfg)
    print("resident" if shared else "fresh",cache or pool or "control",job,flush=True)
    start=time.monotonic()
    def report(n,msg):
        if n>=0 and ("复用" in msg or "计分" in msg or "准备" in msg):
            print(round(time.monotonic()-start,2),msg,flush=True)
    def update(live):
        if pause and live["segments"]==1:
            st.write(job/"pause.request",b"pause")
    if pause:
        try:
            longjob.execute(job,case.parent,cfg,submit,report,update)
            raise AssertionError("did not pause")
        except longjob.Paused:
            (job/"pause.request").unlink()
        old=(job/longjob.HEAD).read_bytes()
        assert [x["packets"] for x in json.loads(old)["trend"]]==st.segment_plan(cfg)[:1]
        if pool:
            try:
                longjob.execute(job,case.parent,cfg,launcher(True,None,"history"),report,lambda _:None)
                raise AssertionError("accepted incompatible stream")
            except ValueError as e:
                assert ("对应的常驻计算入口" if cfg.get("flight") in st.RESIDENT_FLIGHTS else "调度模式") in str(e),e
            assert old==(job/longjob.HEAD).read_bytes()
            print("Rejected mixed resume without changing HEAD",flush=True)
    longjob.execute(job,case.parent,cfg,submit,report,lambda _:None)
    elapsed=time.monotonic()-start
    summary=records.verify(job,case.parent)
    assert summary["status"]["packets"]==cfg["packets"]
    logs=[]
    with zipfile.ZipFile(job/"gpu"/sj.PROOF) as proof:
        for key in proof.namelist():
            with zipfile.ZipFile(io.BytesIO(proof.read(key))) as z:
                logs.append(z.read("run.log"))
                if pool:
                    width=1 if pool=="history" else st.segment_plan(cfg)[len(logs)-1]//50
                    assert f"pool_width={width} ".encode() in logs[-1] and "pool-blocks.csv" in z.namelist()
                    assert (b"charge_path=6 " in logs[-1])==(pool in ("positron","desktop"))
                    if pool=="desktop":
                        token=f"ct_accel={st.ct_acceleration(cfg)}\n".encode()
                        assert token in logs[-1] and b"ct_large=" not in logs[-1]
    print("seconds",round(elapsed,3),"parts",st.read(job/longjob.HEAD)["seconds"],
          "timing",[next((s for s in log.splitlines() if b"session_setup_s" in s),b"") for log in logs],flush=True)
    if shared:
        print("buffers",[s for s in logs[0].splitlines() if s.startswith((b"ct_vram_",b"ct_score_"))],flush=True)
    assert [b"session_reused=1" in l for l in logs]==[shared and i>int(pause) for i in range(len(logs))]
    packed=pool=="desktop" and st.ct_acceleration(cfg)=="fast"
    metrics=cache_metrics(logs,"reuse" if packed else cache)
    if cfg.get("flight") in ("hybrid","grouped"):
        assert summary["devices"]["gpu"]["flight"]["mode"]==cfg["flight"]
    if metrics:print(json.dumps(metrics),flush=True)
    return job,elapsed


def compare(a,b,dtype="<f8",rtol=2e-12,atol=1e-14):
    x,y=[np.memmap(p,mode="r",dtype=dtype) for p in (a,b)]
    assert x.shape==y.shape
    peak=0.
    for i in range(0,x.size,1<<20):
        sl=slice(i,i+(1<<20))
        peak=max(peak,float(np.abs(x[sl]-y[sl]).max()))
        np.testing.assert_allclose(x[sl],y[sl],rtol=rtol,atol=atol)
    print(a.name,x.size,"max abs",peak,flush=True)
    return peak


def compare_statistics(a,b):
    left,right=[st.read(p/"measurement.json") for p in (a,b)]
    for group in ("locations","ratios"):
        for x,y in zip(left[group],right[group],strict=True):
            if group=="locations":
                assert (x["role"],x.get("cells"),x.get("state"))==(y["role"],y.get("cells"),y.get("state"))
            for key in ("mean","se","rse","n"):
                pair=[(r["stats"].get("gpu") or {}).get(key) for r in (x,y)]
                if None in pair:assert pair[0]==pair[1]
                else:np.testing.assert_allclose(*pair,rtol=2e-11,atol=1e-14)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    for flag in ("large","planned","resume"):
        parser.add_argument("--"+flag,action="store_true")
    controls=parser.add_mutually_exclusive_group()
    controls.add_argument("--reference",type=Path)
    controls.add_argument("--flight-cache",choices=("verify","reuse"))
    controls.add_argument("--pool",action="store_true")
    controls.add_argument("--positron",action="store_true")
    controls.add_argument("--desktop",action="store_true")
    controls.add_argument("--hybrid",action="store_true",
                          help="Compare the accelerated desktop path with Woodcock")
    controls.add_argument("--grouped",action="store_true",
                          help="Compare slot-index scheduling and the original hybrid desktop path")
    parser.add_argument("--density",choices=("mixed","edge","capacity"))
    args=parser.parse_args()
    if args.density and (args.large or not (args.hybrid or args.grouped)):
        parser.error("Density probes require --hybrid or --grouped and a small phantom")
    root=args.root.resolve()
    cache=args.flight_cache
    root.mkdir(parents=True,exist_ok=False)
    (root/"results").mkdir()
    case=root/"cases"/"ctsynthetic"
    large=args.large
    if args.density:
        import integration_density
        case=integration_density.prepare(root,args.density)
    elif large:
        import synthetic_ct as ct
        step=(.943359375,.943359375,3.)
        axes=[(np.arange(n)-(n-1)/2)*s for n,s in zip((512,512,140),step)]
        image=root/"input"
        ids=ct.write_images(image,False,grid=axes,spacing=step)
        ct.write_structure(image,ids,levels=axes[2])
        ct.write_points(root/"points.fcsv")
        anatomy.extract(destination=case,image=image,reference=image,
                        landmarks=root/"points.fcsv",roi="GTV")
    else:
        anatomy.extract(destination=case,**synthetic_rois.create(root/"input"))
    cfg=dict(st.example(case.parent,case.name),packets=350,engine="gpu",adaptive=False,save_grid=True,
             scoring=dict(grid=dict(spacing_mm="native"),storage="standard" if large else "full"))
    if args.planned:
        import layout_design, layout_model, layout_store
        cfg['scoring']['grid']={'spacing_mm':[4.,4.,4.]}
        ctx=layout_design.Context(case)
        plan=layout_model.initial(case.name,ctx.meta,ctx.sha)
        plan["spheres"][0].update(locked=True,diameter_mm=8.,beam_mm=7.)
        cfg=layout_model.configure(cfg,layout_store.save(ctx,plan))
    if args.hybrid:cfg["flight"]="hybrid"
    if args.grouped:cfg["flight"]="grouped"
    cfg=st.validated(cfg,case.parent)
    assert st.segment_plan(cfg)==[100,100,150]
    trial="desktop" if args.desktop or args.hybrid or args.grouped else "positron" if args.positron else "pool" if args.pool else None
    new,sec=replay(root,case,cfg,True,cache=cache,pool=trial)
    if args.reference:
        ref=args.reference
        assert st.read(ref/"request.json")==st.read(new/"request.json")
        for name in ("scan.i16","ct-material.u8","gtv.bits"):
            assert st.sha(ref.parents[1]/"cases"/case.name/name)==st.sha(case/name)
        prev=None
    elif args.grouped:
        ref,prev=replay(root,case,dict(cfg,flight="hybrid"),True,pool="desktop")
        if "optical_faces" in st.read(new/"measurement.json")["devices"]["gpu"]["flight"]:
            from optical_history import archives
            archives(new,ref)
        else:
            compare_histories(new,ref)
        assert st.sha(ref/"gpu.f32")==st.sha(new/"gpu.f32")
    elif args.hybrid:
        ref,prev=replay(root,case,dict(cfg,flight="woodcock"),True,pool="desktop")
        from hybrid_compare import match_seed
        with zipfile.ZipFile(ref/"gpu"/sj.PROOF) as a,zipfile.ZipFile(new/"gpu"/sj.PROOF) as b:
            for i,entry in enumerate(st.read(ref/"gpu"/sj.LEDGER)["entries"]):
                name=f"{i:06d}.zip"
                with zipfile.ZipFile(io.BytesIO(a.read(name))) as left,zipfile.ZipFile(io.BytesIO(b.read(name))) as right:
                    match_seed(left,right,entry["seed"])
        assert st.sha(ref/"gpu.f32")==st.sha(new/"gpu.f32")
    else:
        ref,prev=replay(root,case,cfg,bool(cache or trial),pool="history" if trial else None)
    if cache:compare_histories(new,ref)
    fields=(sj.BLOCKS,sj.ENERGY,sj.SIGNALS)
    peaks={f:compare(new/"gpu"/f,ref/"gpu"/f) for f in fields}
    peaks["dose"]=compare(new/"gpu.f32",ref/"gpu.f32","<f4",rtol=1.3e-7,atol=0)
    compare_statistics(new,ref)
    entries=[st.read(p/"gpu"/sj.LEDGER)["entries"] for p in (new,ref)]
    for a,b in zip(*entries,strict=True):
        for k in ("seed","source","photons","incident_kev","hits"):
            assert a[k]==b[k],k
    # A first launch can include compilation. Report raw session timings above
    # and never label a single cache replay (especially verify) as a speedup.
    print(json.dumps(dict(speedup=prev/sec if prev and not (cache or trial) else None,source="matched",packets=350)))
    if args.resume:
        resumed,_=replay(root,case,cfg,True,True,cache=cache,pool=trial)
        if trial:compare_histories(resumed,new)
        if cache:compare_histories(resumed,ref)
        target=new if trial else ref
        if trial:compare_statistics(resumed,ref)
        compare_statistics(resumed,target)
        resumed_peaks={f:compare(resumed/"gpu"/f,target/"gpu"/f) for f in fields}
        resumed_peaks["dose"]=compare(resumed/"gpu.f32",target/"gpu.f32","<f4",rtol=1.3e-7,atol=0)
        st.write(root/"replay.json",dict(packets=cfg["packets"],segments=st.segment_plan(cfg),
                  primary_counts=[row["photons"] for row in entries[0]],
                  seeds=[row["seed"] for row in entries[0]],mixed_resume_rejected=True if trial else None,
                  vs_uninterrupted_max_abs=resumed_peaks,
                  **{("vs_woodcock_max_abs" if args.hybrid else "vs_hybrid_max_abs" if args.grouped else "vs_serial_max_abs"):peaks}))


if __name__=="__main__":
    main()
