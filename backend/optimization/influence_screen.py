"""Fixed-geometry screening. The held-out group is never used to refit weights."""
from __future__ import annotations

import numpy as np

import influence_basis as basis
import influence_metrics as evaluation
import influence_weights as weights
import layout_model as lm
from settings import check

OBJECTIVES=(("uniformity","core_cv"),("direction","direction_gap"))


def _identity(row):
    return tuple(row["spots"]),tuple(row["directions"])


def _scores(matrix,rows,*,details=False):
    if not rows:return
    coefficients=[weights.coefficients(row) for row in rows]
    for r,dose in zip(rows,matrix.doses(coefficients),strict=True):
        yield r,evaluation.metrics(matrix.space,dose,details=details)


def train(matrix):
    space=matrix.space
    baseline=evaluation.metrics(space,matrix.baseline)
    template,labels=evaluation.features(space,matrix.baseline)
    signals=matrix.signals(template)
    locks=[b["locked"] for b in space.plan["spheres"]]
    owners=np.asarray([b["target"] for b in space.plan["spheres"]],dtype="i4")
    modes=(None,owners) if len(np.unique(owners))>1 else (None,)
    all_rows={}
    requested={}
    for kind,field in OBJECTIVES:
        if not evaluation.worst(baseline,field):continue
        requested[kind]={}
        for allocation in modes:
            for row in weights.proposals(signals,labels,locks,kind,allocation):
                identity=_identity(row)
                requested[kind][identity]=row
                all_rows.setdefault(identity,row)
    scores={_identity(row):(score,evaluation.compare(baseline,score))
            for row,score in _scores(matrix,list(all_rows.values()))}
    selected=[]
    counts={}
    for kind,field in OBJECTIVES:
        rows=requested.get(kind,{})
        valid=[]
        for k,row in rows.items():
            metrics,failed=scores[k]
            if not failed and evaluation.worst(metrics,field)<evaluation.worst(baseline,field):
                valid.append((evaluation.worst(metrics,field),evaluation.worst(metrics,"peak_cv"),k))
        counts[kind]=dict(tried=len(rows),improved=len(valid))
        if valid:
            k=min(valid,key=lambda v:v[:2])[2]
            if not any(_identity(p)==k for p in selected):
                selected.append(dict(rows[k],kind=kind,objective=field,training=scores[k][0]))
    return dict(baseline=baseline,checked=counts,distinct=len(scores),selected=selected)


def holdout(matrix,training):
    base=evaluation.metrics(matrix.space,matrix.baseline,details=True)
    reviewed=[]
    for row,score in _scores(matrix,training["selected"],details=True):
        failures=evaluation.compare(base,score)
        field=row["objective"]
        better=evaluation.worst(score,field)<evaluation.worst(base,field)
        candidate=weights.proposed_plan(matrix.space,row)
        reviewed.append(dict(row,metrics=score,violations=failures,improved=better,
                             accepted=better and not failures,plan_digest=lm.digest(candidate)))
    return dict(baseline=base,reviewed=reviewed)


def screen(space,records,report,stopped):
    n=len(records)
    check(n>=4 and n<=100 and n%4==0 and len({r["seed"] for r in records})==n
          and len({r["engine"] for r in records})==1,"筛选需要能均分成四组的独立同版本记录。")
    def heartbeat():
        check(not stopped(),"已停止筛选，已核验的分量将保留。")
    cut=n//4*3
    report("正在拟合球权重与方向权重")
    fit=train(basis.Basis(space,records[:cut],heartbeat))
    report("正在用留出样本重新选择峰谷并核对各靶区")
    review=holdout(basis.Basis(space,records[cut:],heartbeat),fit)
    return dict(schema="influence-review-1",source=space.key,plan=lm.digest(space.plan),
                selected=space.selected,avoid=space.avoid,margin_mm=space.margin,
                geometry=space.review,unit="μGy / 10⁶ 入射光子",engine=records[0]["engine"],
                segments=n,photons_per_segment=space.segment_photons,
                records=[dict(seed=r["seed"],digest=lm.digest(r)) for r in records],
                training=dict(segments=cut,baseline=fit["baseline"],checked=fit["checked"],distinct=fit["distinct"]),
                holdout=dict(segments=n-cut,**review),machine_verified=False,full_transport_verified=False)
