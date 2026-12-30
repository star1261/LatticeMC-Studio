"""Unit-sum, bounded spot and angular fluence fitting for the actual separable source."""
from __future__ import annotations

from copy import deepcopy
import math

import numpy as np
from scipy.optimize import minimize

import beam_model
from settings import check

BOUNDS=(650,1350)
PENALTIES=dict(core=1.,peak=.85,valley=.08,mean=1.3,cold=.50,organ=1.,hot=1.)


def quantize(x,free):
    """Largest remainders with locked coordinates exactly 1.000."""
    check(np.isfinite(x).all() and len(x)==np.count_nonzero(free),"权重计算出现非法值。")
    raw=(np.clip(x,.65,1.35)-1.)*1000.
    units=np.floor(raw).astype("i4")
    diff=-int(units.sum())
    check(0<=diff<=len(x),"权重子问题未保持总通量。")
    order=np.argsort(-(raw-units),kind="stable")
    units[order[:diff]]+=1
    check(units.sum()==0 and np.all(np.abs(units)<=350),"权重取整超出约束。")
    out=np.full(len(free),1000,dtype="i4")
    out[free]+=units
    return out


def grouped_quantize(x,free,owners):
    if owners is None:return quantize(x,free)
    out=np.full(len(free),1000,dtype="i4")
    for k in np.unique(owners[free]):
        members=free&(owners==k)
        out[members]=quantize(x[owners[free]==k],members)[members]
    return out


def fit(rows,target,scale,current,free,owners=None):
    x=np.asarray(current,dtype="f8")/1000.
    check(x.ndim==1 and x.shape==free.shape and np.all(x[~free]==1.),"锁定球的权重发生改变。")
    if owners is not None:
        check(owners.shape==free.shape,"球的靶区归属不完整。")
        free=free.copy()
        for k in np.unique(owners):
            if np.count_nonzero(free&(owners==k))<2:free[owners==k]=False
    if free.sum()<2:return current.copy()
    reg=.08/math.sqrt(len(x))
    extended=np.vstack((rows,np.eye(len(x))))
    rhs=np.concatenate((target,np.ones(len(x))))
    s=np.concatenate((scale,np.full(len(x),reg)))
    matrix=extended[:,free]*s[:,None]
    values=(rhs-extended[:,~free].sum(axis=1))*s
    h=matrix.T@matrix
    c=matrix.T@values
    def objective(w):
        grad=h@w-c
        return float((grad-c)@w),2.*grad
    equality={"type":"eq","fun":lambda v:v.sum()-len(v),"jac":lambda v:np.ones_like(v)}
    if owners is not None:
        # Extra proposals redistribute photons only within each physical target.
        groups=np.unique(owners[free])
        jac=(groups[:,None]==owners[free][None,:]).astype("f8")
        equality={"type":"eq","fun":lambda v:jac@(v-1.),"jac":lambda v:jac}
    res=minimize(objective,x[free],method="SLSQP",jac=True,bounds=[(.65,1.35)]*int(free.sum()),
                 constraints=equality,
                 options={"maxiter":90,"ftol":1.e-11})
    check(res.success,"通量优化未收敛，未保存任何权重。")
    return grouped_quantize(res.x,free,owners)


def partial(x,q,owners=None):
    free=x!=1000
    return grouped_quantize(1.+(x[free]/1000.-1.)*q,free,owners) if np.any(free) else x.copy()


def proposals(signals,labels,locked,kind,owners=None):
    """Keep each target's uniformity objective local, including for overlapping ROIs."""
    spots=len(locked)
    check(kind in ("direction","uniformity") and signals.shape==(len(labels),24*spots)
          and np.isfinite(signals).all() and np.all(signals>=0.),"分量与优化目标不匹配。")
    columns=signals.reshape((len(labels),24,spots))
    base=signals.sum(axis=1)
    check(np.all(base>0.),"局部剂量信号不足，无法判断相对改善。")
    target=base.copy()
    scale=np.zeros_like(base)
    groups={}
    for i,(owner,key) in enumerate(labels):
        # Each organ is constrained separately. Normalize the total penalty
        # for the organ family so adding more ROIs cannot dominate all targets.
        scope=None if key in ("hot","organ") else owner
        groups.setdefault((scope,key),[]).append(i)
    for (_,key),ix in groups.items():
        weight=PENALTIES[key]
        if key in ("core","peak"):target[ix]=np.mean(base[ix])
        if key=="valley" and kind=="direction":
            target[ix]=np.mean(base[ix])
            weight=1.3
        den=np.mean(base[ix]) if key in ("core","peak","valley") else base[ix]
        scale[ix]=weight/(math.sqrt(len(ix))*den)
    s=np.full(spots,1000,dtype="i4")
    d=np.full(24,1000,dtype="i4")
    seen={(tuple(s),tuple(d))}
    for j in range(6):
        if j%2==0:
            s=fit(np.einsum("ijk,j->ik",columns,d*.001),target,scale,s,~np.asarray(locked,dtype=bool),owners)
        else:
            d=fit(columns@(s*.001),target,scale,d,np.ones(24,dtype=bool))
        for q in (1.,.75,.5,.25):
            sw,dw=partial(s,q,owners),partial(d,q)
            signature=tuple(sw),tuple(dw)
            if signature in seen:continue
            seen.add(signature)
            yield dict(spots=sw.tolist(),directions=dw.tolist(),iteration=j+1,scale=q,
                       conserve_by_target=owners is not None)


def coefficients(row):
    a,b=np.asarray(row["spots"],dtype="f8"),np.asarray(row["directions"],dtype="f8")
    return np.outer(b/b.mean(),a/a.mean()).ravel()


def proposed_plan(space,row):
    """Limit proposals to a source law representable by the transport driver."""
    plan=deepcopy(space.plan)
    s,d=row["spots"],row["directions"]
    for values,n in ((s,space.spots),(d,24)):
        check(type(values) is list and len(values)==n and
              all(type(v) is int and BOUNDS[0]<=v<=BOUNDS[1] for v in values)
              and sum(values)==1000*n,"通量权重超出方案范围。")
    if row.get("conserve_by_target"):
        for i in range(len(plan["targets"])):
            check(sum(w-1000 for b,w in zip(plan["spheres"],s,strict=True) if b["target"]==i)==0,
                  "单靶区总通量与基线不一致。")
    for b,w in zip(plan["spheres"],s,strict=True):
        check(not b["locked"] or w==1000,"候选不能更改锁定球的相对通量。")
        if w!=1000:b["weight"]=w/1000.
    plan["beam"]["fluence"]="custom"
    if any(w!=1000 for w in d):
        angles=[]
        for j,w in enumerate(d):
            theta=math.radians((j+.5)*360./24.)
            angles.append([math.sin(theta),0.,math.cos(theta),w])
        plan["beam"].update(mode="vectors",directions=angles)
    space.editor.require(plan)
    actual=dict(spots=beam_model.spot_weights(plan),directions=beam_model.weights(d))
    check(np.allclose(coefficients(actual),coefficients(row),rtol=1.e-14,atol=1.e-15),
          "取整后的通量与实际光源不一致。")
    return plan
