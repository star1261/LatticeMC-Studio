"""Paired synthetic program replay with layout revisions and a frozen source."""
from __future__ import annotations

import argparse
from copy import deepcopy
from pathlib import Path
import sys
import time

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
import anatomy
import beam_model
import integration_density
import integration_scoring
import layout_design as design
import layout_model as lm
import layout_store as store
import longjob
import records
import settings as st
import study_job
import study_regions
import synthetic_rois
import workbench

TRIALS=("legacy","preset","single","lattice","vectors","arc","woodcock","sweep")
BOX=dict(spacing_mm=[2.,2.,2.],bounds_rel_mm=[[-80.,80.],[-76.,76.],[-76.,76.]])


def prepare(root,name,threads):
    cases=root/"cases"
    if name in ("legacy","preset"):
        case=cases/"ctoriginal"
        if not case.exists():
            anatomy.extract(destination=case,**synthetic_rois.create(root/"original"))
    elif name in ("arc","woodcock"):
        case=cases/"ctdense"
        if not case.exists():case=integration_density.prepare(root,"dense")
    else:
        case=cases/"ctblank"
        if not case.exists():
            opts=synthetic_rois.create(root/"blank")
            opts["landmarks"]=None
            anatomy.extract(destination=case,**opts)
    ctx=design.Context(case)
    p=lm.initial(case.name,ctx.meta,ctx.sha,name="合成验证 "+name)
    opts=dict(grid=dict(spacing_mm="native") if name in ("legacy","preset","single") else BOX)
    cfg=dict(st.example(cases,case.name),packets=100,threads=threads,engine="pair",
             save_grid=True,scoring=opts)
    if name=="legacy":return case,st.validated(cfg,cases)
    if name=="single":
        p["spheres"]=[lm.sphere(0,[-30.,0.,0.],diameter=13.,beam=9.)]
        p["beam"].update(preset="mono")
        p["sampling"].update(mode="scaled")
    if name in ("lattice","vectors","arc","woodcock","sweep"):
        p["spheres"]=[]
        for i in range(2):
            kinds=dict(lattice=("sc","bcc"),vectors=("fcc","hcp"),
                       arc=("random","sc"),woodcock=("hcp","bcc"))
            t=p["targets"][i]
            t.update(kind=kinds["lattice" if name=="sweep" else name][i],spacing_mm=16.,diameter_mm=10.+2*i,count=5)
            p,review=ctx.generate(p,i)
            st.check(review["valid"] and review["generation"]["added"]==5,"未能在合成双靶区完成布球。")
        first=p["spheres"][0]
        first.update(diameter_mm=8.,beam_mm=6.,locked=True,weight=2.)
        original=deepcopy(first)
        p,review=ctx.generate(p,0)
        st.check(review["valid"] and review["generation"]["locked"]==1 and
                 original in p["spheres"],"重排后锁定球已改变。")
    if name=="sweep":
        p["beam"].update(mode="sweep",arcs=[["XZ",0.,360.,-50.,50.,3],
                           ["YZ",25.,-190.,0.,0.,1]],fluence="custom",
                           tilts=[[0.,0.],[30.,45.]],angular_weights=[[],[1,0,3]])
        cfg.update(flight="woodcock")
    if name=="vectors":
        p=store.save(ctx,p)
        p["sampling"].update(mode="custom",ranges_mm=[[0,2.5],[2.5,5],[5,7.5],[7.5,10]])
        p["beam"].update(mode="vectors",directions=[[0.,1.,0.,.1],[0.,-1.,0.,.2],
                     [2.,1.,1.,.4],[-4.,-.5,2.,.3]],spectrum=[[500,.2],[2000,.6],[6000,.2]],
                     fluence="custom")
        p=store.save(ctx,p,copy_as="复制 · 非共面")
        cfg.update(packets=200)
    if name=="arc":
        p["beam"].update(mode="arc",count=47,offset_deg=-15.,preset="6fff",fluence="area")
        p["sampling"].update(mode="scaled")
    if name=="woodcock":
        p["beam"].update(mode="vectors",directions=[[1.,1.,.2,.5],[-1.,-1.,-.2,.5]],
                         spectrum=[[1000,1],[3500,1]],linked=False,diameter_mm=9.)
        opts["organs"]=["Distant"]
        cfg.update(flight="woodcock")
    v=store.save(ctx,p)
    return case,st.validated(lm.configure(cfg,v),cases)


def transport(job,case,cfg,name):
    quiet=lambda *args:None
    if name=="vectors":
        def pause(live):
            if live["segments"]==1:st.write(job/"pause.request",b"pause\n")
        try:
            longjob.execute(job,case.parent,cfg,workbench.launch,quiet,pause)
        except longjob.Paused:
            first=longjob.restore_live(job,cfg)
            st.check(first["packets"]==100,"暂停批次异常。")
        else:raise AssertionError("未暂停")
        ctx=design.Context(case)
        edited=deepcopy(cfg["plan"])
        edited["beam"]["directions"][0][-1]=.7
        edited["spheres"].reverse()
        edited["name"]="新版本 · 交换球序与方向权重"
        latest=store.save(ctx,edited)
        st.check(latest["revision"]==2,"编辑没有生成新版本。")
        store.require_snapshot(ctx,cfg)
        (job/"pause.request").unlink()
    longjob.execute(job,case.parent,cfg,workbench.launch,quiet,quiet)


def inspect(job,case,result,name):
    cfg=result["config"]
    ctx=study_regions.Context(case.parent,cfg)
    out=integration_scoring.verify(job,case,result,name)
    out["source"]=[e["source"] for e in st.read(job/"cpu"/study_job.LEDGER)["entries"]]
    out["transport"]={a:d["transport_s"] for a,d in result["devices"].items()}
    out["change_pct"]=result["change_pct"]
    # Broad smoke guard for missing/misdirected primaries. Formal paired
    # equivalence needs independent seeds and prespecified narrower intervals.
    st.check(out["change_pct"] is not None and abs(out["change_pct"])<10.,
             "流程核验异常，双端 GTV 平均剂量相差超过百分之十。")
    if name=="legacy":return out
    plan=cfg["plan"]
    for device in result["devices"].values():
        audit=device["beam_sampling"]
        st.check(audit["photons"]==device["photons"],"角度凭据不完整。")
        beam_model.check_samples(plan["beam"],audit["counts"],device["photons"])
        if name=="sweep":
            bins=np.array(audit["counts"]).reshape(3,-1).sum(axis=1)
            np.testing.assert_allclose(bins/audit["photons"],[.75,.0625,.1875],atol=.0025,rtol=0)
    st.check(result["devices"]["cpu"]["beam_sampling"]==result["devices"]["gpu"]["beam_sampling"],
             "两端的光子路径不同。")
    st.check(plan["revision"]==1 and plan==store.load(design.Context(case),plan["id"],1),
             "旧任务的方案或球序发生改变。")
    out.update(balls=len(plan["spheres"]),directions=beam_model.directions(plan["beam"]),
               spectrum=cfg["spectrum"],weights=beam_model.spot_weights(plan),revision=plan["revision"])
    overlaps={}
    # Reference via direct boolean unions, independent of the ordinary sparse concatenation.
    for group in ctx.regions:
        m=group.meta
        if m["role"]=="site" and m["kind"]=="midpoint":
            st.check(cfg["point_targets"][m["a"]-1]==cfg["point_targets"][m["b"]-1],
                     "产生了跨靶区中点。")
        if m["role"]!="group":continue
        counts=np.zeros(ctx.n,dtype="i4")
        for i in m["members"]:counts[ctx.regions[i].ids]+=1
        st.check(np.array_equal(np.flatnonzero(counts),group.ids),"取样并集与逐个体素去重不符。")
        if m["owner"] is None:overlaps[m["kind"]]=int((counts>=2).sum())
    out["overlap"]=overlaps
    if name=="single":
        st.check(ctx.group("midpoint") is None and not result["ratios"],"单球不应产生近邻中点或剂量比。")
    elif name not in ("legacy","preset"):
        st.check(any(overlaps.values()) and {r["owner"] for r in result["ratios"]}=={None,0,1},
                 "双靶区近邻或球壳重叠统计异常。")
    return out


def run(root,trials,threads,prepare_only=False):
    root.mkdir(parents=True,exist_ok=False)
    code=records.provenance()
    st.write(root/"protocol.json",dict(trials=trials,threads=threads,versions=code,
             script=st.sha(Path(__file__)),prepare_only=prepare_only))
    (root/"results").mkdir()
    previous={}
    for name in trials:
        start=time.monotonic()
        case,cfg=prepare(root,name,threads)
        ctx=study_regions.Context(case.parent,cfg)
        for index in range(len(st.segment_plan(cfg))):
            part=st.segment_config(cfg,index)
            st.validated(part,case.parent,segment=True)
        job=records.request(root/"results",case.parent,cfg)
        print(name,job.name,len(ctx.regions),"regions",flush=True)
        if prepare_only:continue
        transport(job,case,cfg,name)
        result=records.verify(job,case.parent)
        out=inspect(job,case,result,name)
        st.check(records.provenance()==code,"实验中源代码改变。")
        records.persist(job,records.terminal(records.initial(job),"complete",records.detail(result)))
        longjob.completed(job)
        st.check(records.verify(job,case.parent)==result,"归档中存在未固化数据。")
        out.update(seconds=time.monotonic()-start,archived_bytes=sum(
            p.stat().st_size for p in job.rglob("*") if p.is_file()))
        st.write(root/(name+".json"),out)
        previous[name]=out
        print("PASS",name,out["photons"],round(out["seconds"],2),out["change_pct"],flush=True)
    if not prepare_only:
        if {"legacy","preset"}<=previous.keys():
            st.check(previous["legacy"]["source"]==previous["preset"]["source"],
                     "默认方案没有复现原来的入射光子。")
        st.write(root/"verified.json",dict(trials=trials,receipts={k:v["receipt"] for k,v in previous.items()}))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--trials",nargs="+",choices=TRIALS,default=list(TRIALS))
    p.add_argument("--threads",type=int,choices=range(1,17),default=8)
    p.add_argument("--prepare-only",action="store_true")
    args=p.parse_args()
    st.check(len(args.trials)==len(set(args.trials)),"同一组内不能重复任务。")
    run(args.output.resolve(),args.trials,args.threads,args.prepare_only)
