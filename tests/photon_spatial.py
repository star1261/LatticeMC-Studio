"""Fixed, nested photon budgets on one synthetic 0.1 mm CT, 100 packets/launch.

This is a sampling study. The budgets share prefixes and cannot be treated
as independent replicates. No retrospective tuning or stopping is performed.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path
import sys
import time

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
import integration_dose_grid
import longjob
import records
import settings as st
import study_job
import study_measure
import study_regions
import workbench


BUDGETS=(100,400,1600)


def labels(ctx):
    mask=np.zeros(ctx.n,"u1")
    mask[ctx.union.ids]|=1
    for i,key in enumerate(("core","midpoint","inner","outer"),1):
        region=ctx.group(key)
        st.check(region.meta["state"]=="full","合成取样区域不完整。")
        mask[region.ids]|=1<<i
    return mask


def summarize(ctx,files,arm,packets,tag):
    """Aggregate moment estimates in 128k-cell tiles, including zero cells."""
    blocks=packets//50
    names=["gtv","core","midpoint","inner","outer","all"]
    signals=np.memmap(files["signals"],mode="r",dtype="<f8").reshape(-1,len(ctx.regions))[:blocks]
    raw=[np.memmap(p,mode="r",dtype="<f8").reshape(-1,ctx.n) for p in files["values"]]
    st.check(sum(len(x) for x in raw)>=blocks,"没有足够的逐批体素。")
    totals=np.zeros((len(names),6))
    factor=study_measure.factor(ctx.cfg)
    for base in range(0,ctx.n,131072):
        sl=slice(base,base+131072)
        grams=ctx.grams[sl]
        # Per-cell standard errors via Welford's recurrence.
        mean=np.zeros_like(grams)
        m2=np.zeros_like(grams)
        b=0
        for array in raw:
            for row in array[:blocks-b]:
                b+=1
                dose=row[sl]*factor/grams
                diff=dose-mean
                mean+=diff/b
                m2+=diff*(dose-mean)
            if b==blocks:break
        st.check(b==blocks,"有效样本数异常。")
        var=m2/(b*(b-1))
        for j in range(len(names)):
            subset=(tag[sl]&(1<<j))!=0 if j<5 else slice(None)
            means=mean[subset]
            variances=var[subset]
            masses=grams[subset]
            totals[j]+=(len(means),np.count_nonzero(means==0),
                        float(means.sum()),float(variances.sum()),
                        float((means*masses).sum()),float(masses.sum()))
    output={}
    for k,(n,z,mean,v,w,mass) in zip(names,totals):
        st.check(n>0 and mass>0 and mean>0,"采样区域无读数。")
        area=ctx.union if k=="gtv" else ctx.group(k)
        dose_rse=None
        if area:
            st.check(n==area.meta["cells"],"区域体素数不符。")
            values=signals[:,area.meta["index"]]*factor/area.meta["grams"]
            st.check(math.isclose(float(values.mean()),w/mass,rel_tol=1.e-10),
                     "区域逐批读数与体素积分不同。")
            dose_rse=float(values.std(ddof=1)/math.sqrt(blocks)/values.mean())
        output[k]=dict(cells=int(n),zero=int(z),zero_fraction=z/n,
                       mean=w/mass,rse=dose_rse,rms_se_to_mean=math.sqrt(v/n)/(mean/n))
    return output


def evidence(ctx,path,packets,folder=None):
    if folder is not None:
        status=study_job.verify_checkpoint(folder,ctx)
        dirs=list(study_job.chunks(folder,status,ctx,deep=False))
        st.check(packets==status["packets"],"检查点与采样前缀不符。")
    result={}
    tag=labels(ctx)
    for arm in st.modes(ctx.cfg):
        files=(dict(signals=folder/arm/"signals.f64",values=[p/(arm+".f64") for p in dirs])
               if folder is not None else dict(signals=path/arm/"signals.f64",
                                               values=[path/arm/"blocks.f64"]))
        result[arm]=summarize(ctx,files,arm,packets,tag)
    return dict(packets=packets,photons=packets*st.photons_per_packet(ctx.cfg["points"]),
                blocks=packets//50,regions=result)


def run(root,resume=False):
    start=time.monotonic()
    cases,results=root/"cases",root/"results"
    if not resume:
        root.mkdir(parents=True,exist_ok=False)
        results.mkdir()
        key=integration_dose_grid.fine_ct(root)
        options=dict(grid=dict(spacing_mm="native"),storage="full",segment_packets=100)
        cfg=dict(st.example(cases,key),packets=max(BUDGETS),threads=8,seed=171003529,engine="pair",
                 adaptive=False,save_grid=True,scoring=options)
        cfg=st.validated(cfg,cases)
        job=records.request(results,cases,cfg)
        st.write(root/"protocol.json",dict(job=job.name,budgets=list(BUDGETS),config=cfg,
                 versions=records.provenance(),script_sha=st.sha(Path(__file__))))
    protocol=st.read(root/"protocol.json")
    st.check(protocol["budgets"]==list(BUDGETS) and protocol["script_sha"]==st.sha(Path(__file__)),
             "实验协议或脚本变更。")
    job=records.folder(results,protocol["job"])
    cfg=protocol["config"]
    print("fixed study",job.name,BUDGETS,flush=True)
    def update(live):
        n=live["packets"]
        print("committed",n,round(time.monotonic()-start,1),flush=True)
        key=root/f"prefix-{n}.json"
        if n not in BUDGETS or key.exists():return
        folder,_=longjob._load(job,cfg)
        ctx=study_regions.Context(cases,cfg)
        item=evidence(ctx,job,n,folder)
        st.write(key,item)
        for arm,info in item["regions"].items():
            print(n,arm,{k:round(100*v["zero_fraction"],3) for k,v in info.items()},flush=True)
    if not (job/records.RECEIPT).exists():
        longjob.execute(job,cases,cfg,workbench.launch,lambda *args:None,update)
    result=records.verify(job,cases)
    ctx=study_regions.Context(cases,cfg)
    for n in BUDGETS:
        item=evidence(ctx,job,n)
        dest=root/f"prefix-{n}.json"
        if dest.exists():st.check(item==st.read(dest),"归档回读不能重现采样前缀。")
        else:st.write(dest,item)
    records.persist(job,records.terminal(records.initial(job),"complete",records.detail(result)))
    longjob.completed(job)
    if not (root/"verified.json").exists():
        st.write(root/"verified.json",dict(job=job.name,receipt=st.sha(job/records.RECEIPT),
            budgets=list(BUDGETS),elapsed_s=time.monotonic()-start,resumed=resume))
    print("PASS",job.name,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--resume",action="store_true")
    args=parser.parse_args()
    run(args.output.resolve(),args.resume)
