"""Re-evaluate complete ROI statistics and reselect both peaks and valley after every fluence change."""
from __future__ import annotations

import numpy as np
from scipy import sparse

import structures
from settings import check


def sample_lines(space,dose):
    """Use the same trilinear stencils, windows and tie order as precision monitoring."""
    profile=(dose[space.support]*space.weights).sum(axis=1)
    for line in space.lines:
        start=line["offset"]
        y=profile[start:start+line["samples"]]
        a,b,c=(line[k][fn(y[line[k]])] for k,fn in
               (("left",np.argmax),("right",np.argmax),("gap",np.argmin)))
        yield line,(start+a,start+b,start+c),(float(y[a]),float(y[b]),float(y[c]))


def variation(x):
    mean=float(np.mean(x))
    check(mean>0.,"球核心或剖面信号不足，暂不能比较。")
    return float(np.std(x)/mean)


def metrics(space,dose,*,details=False):
    x=np.asarray(dose,dtype="<f4")
    check(x.shape==space.mass.shape and np.isfinite(x).all() and np.min(x)>=0.,
          "候选剂量与计分范围不一致。")

    def summarize(r):
        ids=space.positions_for(r)
        row=structures.dose_stats(x[ids],space.mass[ids])
        if not details:row.pop("dvh")
        return dict(label=r.meta["label"],index=r.meta.get("owner",0),**row)

    targets={i:summarize(r) for i,r in space.targets.items()}
    organs=[summarize(r) for r in space.organs.values()]
    cores={i:[] for i in space.owners}
    pairs={i:[] for i in space.owners}
    for r in space.cores:
        ids=space.positions_for(r)
        cores[r.meta["owner"]].append(float(np.average(x[ids],weights=space.mass[ids])))
    for line,at,(l,r,v) in sample_lines(space,x):
        check(min(l,r,v)>0.,"有球对的峰或谷没有有效剂量，请增加独立样本后再比较。")
        pairs[line["owner"]].append(dict(pair=line["id"],axis=line["direction"],
            left=l,right=r,valley=v,pvdr=.5*(l+r)/v,indices=[j-line["offset"] for j in at]))
    for owner,ys in pairs.items():
        check(ys and cores[owner],"已布球靶区缺少完整的近邻剖面。")
        peaks=[v for p in ys for v in (p["left"],p["right"])]
        ratios=[p["pvdr"] for p in ys]
        axes=sorted({p["axis"] for p in ys})
        balance={axis:float(np.median([1./p["pvdr"] for p in ys if p["axis"]==axis])) for axis in axes}
        gap=max(balance.values())-min(balance.values()) if len(axes)>1 else None
        targets[owner].update(core_cv=variation(cores[owner]),core_mean=float(np.mean(cores[owner])),
            peak_cv=variation(peaks),peak_p10=float(np.quantile(peaks,.1)),pvdr=float(np.median(ratios)),
            valley_p90=float(np.quantile([p["valley"] for p in ys],.9)),direction_gap=gap,
            vpr=balance,balls=len(cores[owner]),lines=len(ys))
        if details:targets[owner].update(pairs=ys,cores=cores[owner])
    return dict(targets=list(targets.values()),organs=organs)


def compare(reference,test):
    """One failing structure is sufficient. Never pool unequal target volumes for eligibility."""
    violations=[]
    def relative(a,b,field,threshold,upper=False):
        x,y=a[field],b[field]
        if x<=0 or (y>threshold*x if upper else y<threshold*x):
            violations.append(dict(index=a["index"],label=a["label"],field=field,reference=x,value=y))
    for kind in ("targets","organs"):
        for a,b in zip(reference[kind],test[kind],strict=True):
            check((a["index"],a["label"])==(b["index"],b["label"]),"剂量评价时结构集已变化。")
            if kind=="organs":
                for field in ("d2","mean"):relative(a,b,field,1.05,True)
                continue
            relative(a,b,"d95",.95)
            relative(a,b,"mean",.98)
            if "balls" not in a:continue
            for k in ("core_mean","peak_p10","pvdr"):relative(a,b,k,.95)
            for k in ("peak_cv","valley_p90"):relative(a,b,k,1.05,True)
    return violations


def worst(metrics,field):
    values=[item[field] for item in metrics["targets"] if "balls" in item and item.get(field) is not None]
    return max(values) if values else None


def features(space,baseline):
    """Construct sparse linear objectives only at the current reference extrema."""
    rows=[]
    columns=[]
    values=[]
    labels=[]
    def append(owner,key,ids,weights):
        idx=np.asarray(ids,dtype="i4")
        w=np.asarray(weights,dtype="f8")
        check(len(w)==len(idx)>0 and w.sum()>0,"目标采样没有有效支撑点。")
        rows.append(np.full(len(idx),len(labels),dtype="i4"))
        columns.append(idx)
        values.append(w/w.sum())
        labels.append((owner,key))
    def roi(owner,key,r):
        ids=space.positions_for(r)
        append(owner,key,ids,space.mass[ids])
    def tail(owner,key,r,a,b):
        ids=space.positions_for(r)
        order=np.argsort(baseline[ids],kind="stable")
        i,j=int(a*len(ids)),int(b*len(ids))
        chosen=ids[order[i:max(i+1,j)]]
        append(owner,key,chosen,np.ones(len(chosen)))
    for r in space.cores:roi(r.meta["owner"],"core",r)
    for line,at,_ in sample_lines(space,baseline):
        for ix,key in zip(at,("peak","peak","valley"),strict=True):
            append(line["owner"],key,space.support[ix],space.weights[ix])
    for owner,r in space.targets.items():
        roi(owner,"mean",r)
        tail(owner,"cold",r,.025,.075)
    for i,r in space.organs.items():
        roi(i,"organ",r)
        tail(i,"hot",r,.96,1.)
    data=sparse.csr_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(columns))),
                           shape=(len(labels),len(baseline)))
    data.eliminate_zeros()
    return data,labels
