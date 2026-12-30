"""Opt-in synthetic single-tally trials. Pauses, restart, coverage and storage."""
from __future__ import annotations

import argparse
from pathlib import Path
import sys
import time
import zlib

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
import anatomy
import integration_density
import integration_structures
import longjob
import measure
import records
import settings as st
import study_job
import study_regions
import study_report
import synthetic_rois
import workbench

TRIALS=("local","compact","full","adaptive","limit","empty","woodcock")
LOCAL=dict(spacing_mm=[3.,4.,5.],bounds_rel_mm=[[-81.,3.],[-180.,180.],[-195.,195.]])


def prepare(root,name,threads):
    cases=root/"cases"
    if name=="native01":
        from integration_dose_grid import fine_ct
        case=cases/fine_ct(root)
    elif name in ("local","full","woodcock"):
        case=integration_density.prepare(root,name)
    else:
        case=cases/("ct"+name)
        anatomy.extract(destination=case,**synthetic_rois.create(root/(name+"-inputs")))
    opts=dict(grid=dict(spacing_mm="native"))
    cfg=dict(st.example(cases,case.name),packets=100,threads=threads,engine="pair",
             save_grid=name in ("local","full","adaptive","native01"),scoring=opts)
    if name=="local":opts.update(grid=LOCAL)
    if name=="compact":
        cfg.update(packets=200)
        opts.update(storage="compact")
    if name=="full":
        cfg.update(packets=250)
        opts.update(storage="full",grid=dict(spacing_mm=[6.1,8.2,10.3],
                    bounds_rel_mm=[[-88.,86.],[-90.,97.],[-89.,96.]]))
    if name=="empty":
        opts.update(grid=dict(spacing_mm=[.1]*3,
                 bounds_rel_mm=[[-183.,-182.],[-180.,-179.],[-195.,-194.]]))
    if name=="woodcock":
        cfg.update(flight="woodcock",packets=150)
        opts.update(organs=["Distant"],margin_mm=0.,extra_boxes=[[[122,157],[-55,55],[-9,9]]])
    if name in ("adaptive","limit"):
        cfg.update(packets=900 if name=="adaptive" else 700,adaptive=True)
        opts.update(segment_packets=600,limits=dict(group=.05,gtv=.05,targets={"GTV-A":.03},
                   organs={"Central":.1 if name=="adaptive" else 1.e-12}))
    return case,st.validated(cfg,cases)


def verify(job,case,result,name):
    cfg=result["config"]
    ctx=study_regions.Context(case.parent,cfg)
    status=result["status"]
    st.check(result["paired"] and status["packets"]==(700 if name=="adaptive" else cfg["packets"]),
             "双端停止或归档配对失败。")
    if cfg["adaptive"]:
        st.check(status["segments"]==2 and status["met"]==(name=="adaptive"),
                 "精度停止结果有误。")
        if name=="limit":
            st.check(any(result["locations"][r["index"]]["label"]=="Central"
                         and r["reason"]=="above" for r in status["pending"]),"缺少器官超限明细。")
    if name=="local":
        st.check(result["locations"][1]["state"]=="full" and result["locations"][2]["stats"] is None
                 and abs(result["locations"][3]["coverage"]-.6)<1.e-12,"局部计分边界处理异常。")
    if name=="empty":
        st.check(result["locations"][0]["stats"] is None and not ctx.saved_count,
                 "网格外不应生成零剂量读数。")
    if name=="woodcock":
        organ=next(r for r in ctx.regions if r.meta["label"]=="Distant")
        st.check(study_job.selected_indices(ctx,organ.ids) is not None,"所选器官不在归档中。")
    views=study_report.Images(job,case.parent,result)
    for axis,a in (("xy",2),("xz",1),("yz",0)):
        k=ctx.shape[a]//2
        plane=zlib.decompress(views.bytes(axis,k))
        chosen=list(views.ids)
        chosen[a]=[k]
        for arm in st.modes(cfg):
            dose=np.memmap(job/(arm+".f32"),dtype="<f4",mode="r",shape=ctx.shape)
            pixel=dose[np.ix_(*chosen)].squeeze(axis=a).T.tobytes()
            st.check(plane[:len(pixel)]==pixel,"三向切片的原始剂量值不一致。")
            plane=plane[len(pixel):]
    for arm in st.modes(cfg):
        info=result["devices"][arm]
        if ctx.mode=="compact" or ctx.saved_count==0:
            st.check(not (job/arm/"blocks.f64").exists(),"不应保存逐批体素。")
        else:
            st.check((job/arm/"blocks.f64").stat().st_size==ctx.saved_count*status["blocks"]*8,
                     "逐批文件长度与预估不符。")
        st.check(info["photons"]==status["photons"] and cfg["save_grid"]==(job/arm/"energy.f64").exists(),
                 "总光子数或原始能量保存不正确。")
        signals=np.fromfile(job/arm/"signals.f64","<f8").reshape(status["blocks"],-1)
        maps=np.fromfile(job/(arm+".f32"),"<f4")
        for r in ctx.regions:
            row=result["locations"][r.meta["index"]]
            if row["stats"] is None:
                st.check(len(r.ids)==0,"有体素却缺少统计。")
                continue
            mass=r.mass(ctx.grams)
            readings=row["stats"][arm]
            mean=np.average(maps[r.ids],weights=mass)
            measure.close(readings["mean"],mean,"均值不能由最终剂量图还原。",rtol=1.e-7)
            series=signals[:,r.meta["index"]]
            if series.mean():
                measure.close(readings["rse"],series.std(ddof=1)/len(series)**.5/series.mean(),
                              "逐批标准误有误。")
            else:st.check(readings["rse"] is None,"零剂量没有相对误差。")
    if name=="native01":
        st.check(ctx.shape==(512,256,256) and ctx.spec["native"]
                 and ctx.spec["spacing_mm"]==[.1,.1,.1],"高分辨率网格改变。")
    else:
        all_cells=np.ones(ctx.shape,dtype=bool)
        complete=study_job.recalculate(job,case.parent,all_cells)
        st.check(complete["complete_blocks"]==(ctx.saved_count==ctx.n),"全区域新增取样误差范围错误。")
    if name!="native01" and 0<ctx.saved_count<ctx.n:
        selection=np.zeros(ctx.n,bool)
        selection[ctx.saved[:30]]=True
        sample=study_job.recalculate(job,case.parent,selection.reshape(ctx.shape))
        st.check(sample["complete_blocks"],"没有读取已有逐批保存体素。")
    return dict(job=job.name,receipt=st.sha(job/records.RECEIPT),photons=status["photons"],
                packets=status["packets"],segments=status["segments"],storage=ctx.mode,
                cells=ctx.n,kept=ctx.saved_count,bytes=len(st.modes(cfg))*ctx.saved_count*status["blocks"]*8,
                pending=len(status["pending"]),met=status["met"] if cfg["adaptive"] else None,
                coverage={r["label"]:r["coverage"] for r in result["locations"] if "coverage" in r})


def run(root,trials,threads):
    root.mkdir(parents=True,exist_ok=False)
    results=root/"results"
    results.mkdir()
    code=records.provenance()
    st.write(root/"protocol.json",dict(trials=trials,threads=threads,versions=code))
    for name in trials:
        start=time.monotonic()
        case,cfg=prepare(root,name,threads)
        st.check(records.provenance()==code,"验证中源码发生改变。")
        job=records.request(results,case.parent,cfg)
        print(name,job.name,flush=True)
        if len(st.segment_plan(cfg))>1:
            integration_structures.resumed(job,case.parent,cfg)
        else:
            quiet=lambda *args:None
            longjob.execute(job,case.parent,cfg,workbench.launch,quiet,quiet)
        result=records.verify(job,case.parent)
        summary=verify(job,case,result,name)
        st.check(records.provenance()==code,"验证中源码发生改变。")
        records.persist(job,records.terminal(records.initial(job),"complete",records.detail(result)))
        longjob.completed(job)
        st.check(not (job/"chunks").exists() and records.verify(job,case.parent)==result,
                 "归档后仍依赖临时计分文件。")
        summary["seconds"]=time.monotonic()-start
        summary["archived_bytes"]=sum(p.stat().st_size for p in job.rglob("*") if p.is_file())
        st.write(root/(name+".json"),summary)
        print("PASS",name,summary,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--trials",nargs="+",choices=(*TRIALS,"native01"),default=list(TRIALS))
    p.add_argument("--threads",type=int,choices=range(1,17),default=8)
    args=p.parse_args()
    st.check(len(args.trials)==len(set(args.trials)),"同一组内不能重复任务。")
    run(args.output.resolve(),args.trials,args.threads)
