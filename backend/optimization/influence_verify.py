"""Paired review of ordinary, full-domain GPU jobs registered from a frozen selection."""
from __future__ import annotations

import numpy as np

import experiment_plan
import influence_api as api
import influence_metrics as metrics
import influence_regions as regions
import influence_weights as weights
import layout_model as lm
import records
import settings as st
import study_job
from settings import check

SCHEMA="ideal-paired-1"
DRAWS=4096
RNG_SEED=308791211
FIELDS=("core_cv","direction_gap","core_mean","peak_cv","pvdr")


def descriptor(review,kind,segments):
    return dict(schema=SCHEMA,review=review["id"],digest=lm.digest(review),kind=kind,segments=segments,
                groups="paired-100-packet-segments",draws=DRAWS,resampling_seed=RNG_SEED)


def sample_weights(count):
    """Resample complete seeds jointly. Row zero is the actual experiment."""
    rng=np.random.default_rng(RNG_SEED)
    w=np.empty((DRAWS+1,count),dtype="f8")
    w[0]=1.
    for i in range(1,DRAWS+1,128):
        block=w[i:i+128]
        block.fill(0.)
        draws=rng.integers(0,count,(len(block),count))
        np.add.at(block,(np.arange(len(block))[:,None],draws),1.)
    return w


class NoInterval(ValueError):
    pass


class Projection:
    """Read only the union of core voxels and actual trilinear profile stencils."""
    def __init__(self,space):
        self.space=space
        self.core=[(r.meta["owner"],space.positions_for(r)) for r in space.cores]
        cells=np.unique(np.concatenate([space.support.ravel()]+[ix for _,ix in self.core]))
        self.cells=cells
        self.support=np.searchsorted(cells,space.support)
        self.locations=[(k,np.searchsorted(cells,ix),space.mass[ix]) for k,ix in self.core]
        self.mass=space.mass[cells]
        self.keep=space.index[cells]

    def archive(self,job,files,n):
        # Both files are also checked by the ordinary job verifier before extraction.
        if 8*n*len(self.keep)>384<<20:raise NoInterval("配对段数据超过内存预算。")
        index=records.regular(job/study_job.INDEX)
        blocks=records.regular(job/"gpu"/study_job.BLOCKS)
        check(st.sha(index)==files[study_job.INDEX] and st.sha(blocks)==files["gpu/"+study_job.BLOCKS],
              "复算逐批记录已改变。")
        ids=study_job.array(index,(index.stat().st_size//4,),"<i4")
        pos=np.searchsorted(ids,self.keep)
        if np.any(pos>=len(ids)) or not np.array_equal(ids[pos],self.keep):
            raise NoInterval("逐段记录未覆盖全部剖面和球核。")
        src=study_job.array(blocks,(n*2,len(ids)))
        data=np.empty((n,len(pos)),dtype="f8")
        for j in range(n):data[j]=src[j*2,pos]+src[j*2+1,pos]
        return data

    def endpoints(self,data,counts):
        """Use the same mass convention, dose precision and peak windows as final review."""
        space=self.space
        n=len(data)
        check(data.shape==(n,len(self.cells)) and counts.shape[1]==n,"不完整的独立段。")
        per_row=16*len(self.cells)+24*space.support.size+8*len(space.lines)*16
        width=max(1,min(96,(64<<20)//per_row))
        result={owner:[] for owner in space.owners}
        for start in range(0,len(counts),width):
            sample=counts[start:start+width]
            dose=np.asarray((sample@data)*(space.scale/(n*space.segment_photons))/self.mass,dtype="<f4")
            profiles=np.sum(dose[:,self.support]*space.weights,axis=2)
            for owner in space.owners:
                cores=np.stack([np.average(dose[:,idx],axis=1,weights=w)
                                for k,idx,w in self.locations if k==owner],axis=1)
                peaks=[]
                ratios=[]
                by_axis={}
                for line in space.lines:
                    if line["owner"]!=owner:continue
                    a,b,v=[fn(profiles[:,np.asarray(line[key])+line["offset"]],axis=1)
                           for key,fn in (("left",np.max),("right",np.max),("gap",np.min))]
                    if np.any((a<=0)|(b<=0)|(v<=0)):
                        raise NoInterval("有重抽样剖面的峰或谷为零，不能判定 PVDR 差异。")
                    peaks.extend((a,b))
                    ratios.append(.5*(a+b)/v)
                    by_axis.setdefault(line["direction"],[]).append(2*v/(a+b))
                heights=np.stack(peaks)
                if np.any(cores.mean(1)<=0):raise NoInterval("重抽样中球核均值为零。")
                balance=[np.median(v,axis=0) for v in by_axis.values()]
                gap=np.ptp(balance,axis=0) if len(balance)>1 else np.zeros(len(dose))
                result[owner].append(np.column_stack((cores.std(1)/cores.mean(1),gap,cores.mean(1),
                                       heights.std(0)/heights.mean(0),np.median(ratios,axis=0))))
        return {owner:np.concatenate(rows) for owner,rows in result.items()}


def paired(summaries,outputs,objective):
    by_target=[]
    worst=[]
    for score,values in zip(summaries,outputs,strict=True):
        eligible=[]
        for row in score["targets"]:
            if "balls" not in row:continue
            columns=values[row["index"]]
            ref=[row[k] if row[k] is not None else 0. for k in FIELDS]
            check(columns.shape==(DRAWS+1,len(FIELDS)) and np.isfinite(columns).all() and
                  np.allclose(columns[0],ref,rtol=1.e-11,atol=1.e-13),
                  "逐段重组不能复现原始完整复算指标。")
            if row[objective] is not None:eligible.append(columns[:,FIELDS.index(objective)])
        check(bool(eligible),"复算缺少可比较的主指标。")
        worst.append(np.max(eligible,axis=0))

    def effect(a,b):
        change=b-a
        return dict(delta=float(change[0]),interval=np.quantile(change[1:],[.025,.975]).tolist())

    for t in summaries[0]["targets"]:
        if "balls" not in t:continue
        key=t["index"]
        changes={k:effect(outputs[0][key][:,j],outputs[1][key][:,j])
                 for j,k in enumerate(FIELDS) if t[k] is not None}
        by_target.append(dict(label=t["label"],index=key,changes=changes))
    return dict(targets=by_target,primary=effect(*worst),draws=DRAWS,resampling_seed=RNG_SEED)


def evaluate(app,batch,state,rows):
    """Called only after the ordinary queue verifies both entire result trees."""
    info=batch["influence"]
    _,review=api.read_review(app,info["review"])
    kind,n=info["kind"],info["segments"]
    check(info==descriptor(review,kind,n) and len(rows)==len(batch["tasks"])==2 and
          set(state["done"])=={r["job"] for r in rows},"独立复算与原筛选登记不符。")
    ctx,plan=api.load_plan(app,review["ref"])
    cfgs=[experiment_plan.cfg_for(batch,row) for row in batch["tasks"]]
    copy=cfgs[1]["plan"]
    candidate=next((r for r in review["holdout"]["reviewed"] if r["kind"]==kind and r["accepted"]),None)
    check(candidate and cfgs[0]["plan"]==plan and batch["spec"]==api.verification_spec(plan,copy,review,n),
          "复算输入不是已登记的原方案和入围方案。")
    space=regions.Space(ctx.case,plan,review["selected"],review["avoid"],review["margin_mm"])
    expected=weights.proposed_plan(space,candidate)
    check(lm.digest(expected)==candidate["plan_digest"] and copy["id"]!=plan["id"] and
          copy==dict(expected,id=copy["id"],revision=copy["revision"],name=copy["name"]),
          "候选球位、光源或通量已改变。")
    objective=candidate["objective"]
    result=dict(**info,objective=objective,machine_verified=False,unit=review["unit"],
                decision="unresolved",photons_per_plan=n*space.segment_photons)
    jobs=[]
    summaries=[]
    for row,cfg in zip(rows,cfgs,strict=True):
        job=records.folder(app.results,row["job"])
        receipt=records.regular(job/records.RECEIPT)
        check(row["seed"]==batch["spec"]["seeds"][0]==cfg["seed"] and row["photons"]==n*space.segment_photons and
              row["actual_packets"]==cfg["packets"]==100*n and st.segment_plan(cfg)==[100]*n and
              cfg["case_id"]==plan["case_id"] and cfg["engine"]=="gpu" and cfg["scoring"]["grid"]=={"spacing_mm":"native"}
              and st.sha(receipt)==state["done"][job.name],"复算光子预算、网格或已核验凭据不符。")
        files=st.read(receipt)["files"]
        raw=records.regular(job/"gpu.f32")
        check(st.sha(raw)==row["arms"]["gpu"]["dose_sha256"]==files["gpu.f32"],"复算剂量已改变。")
        dose=study_job.array(raw,(space.ctx.n,),"<f4")[space.index]
        try:summaries.append(metrics.metrics(space,dose,details=True))
        except ValueError as exc:
            result["reason"]=str(exc)
            return result
        jobs.append((job,files))
    failed=metrics.compare(*summaries)
    result.update(baseline=summaries[0],candidate=summaries[1],violations=failed)
    if failed:result["decision"]="violations"
    if n<2:
        result["reason"]="只有一个独立段，无法估计配对区间。"
        return result
    try:
        projection=Projection(space)
        counts=sample_weights(n)
        outputs=[projection.endpoints(projection.archive(job,files,n),counts) for job,files in jobs]
        stats=paired(summaries,outputs,objective)
    except (NoInterval,MemoryError) as exc:
        result["reason"]=str(exc) or "内存不足，保留完整剂量结果。"
        return result
    result["paired"]=stats
    lo,hi=stats["primary"]["interval"]
    if n<24:result["reason"]="不足 24 段，区间仅作探索性描述。"
    elif not failed:
        result["decision"]="improved" if hi<0 else "worse" if lo>0 else "unresolved"
    return result
