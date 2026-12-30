"""Offline geometric screening of ideal circular beams, without transport.

Use the same path descriptors as BeamPaths and the same direct-hit fractions
as BeamCoverage.  Only the angles and their relative probabilities vary.
All sites include contributions from every spot, but neighbours cannot cross
targets.  The outputs are dimensionless geometric fractions, never doses.
"""
from __future__ import annotations

from copy import deepcopy
import itertools
import math
from statistics import median
from time import monotonic

import numpy as np

import beam_model as bm
import dosegrid
import layout_model as lm
from settings import check
import study_regions


def _sweep(planes,tilts=(),weights=()):
    arcs=[[p,0,360,0,0,w] for p,w in zip(planes,weights or [1]*len(planes),strict=True)]
    return dict(mode="sweep",arcs=arcs,**(dict(tilts=[list(t) for t in tilts]) if tilts else {}))


def _distributed(n):
    # BeamPaths.distributed uses equal-area normals on a hemisphere.
    step=180*(3-math.sqrt(5))
    return [(round(math.degrees(math.acos((i+.5)/n)),6),round(i*step%360,6)) for i in range(n)]


def paths():
    """Finite, predeclared set. Only two non-reference families can advance."""
    yield "xz24","baseline",dict(mode="preset")
    yield "xz120","control",dict(mode="arc",count=120,offset_deg=7.5)
    for plane in bm.PLANES:
        yield plane.lower(),"control",_sweep([plane])
    for w in itertools.product((1,2),repeat=3):
        if min(w)>1:continue
        name="orthogonal" if max(w)==1 else "orthogonal-"+"".join(map(str,w))
        yield name,"orthogonal",_sweep(bm.PLANES,weights=w)
    six=[(30,15),(30,135),(30,255),(60,75),(60,195),(60,315)]
    for name,tilts in (("tilt",[(30,45)]),("cross",[(30,45),(-30,45)]),
                       ("triple",[(45,15),(45,135),(45,255)]),("six",six),
                       ("even12",_distributed(12)),("even30",_distributed(30))):
        yield name,"oblique",_sweep(["XZ"]*len(tilts),tilts)
    for a,b in ((1,2),(2,1)):
        yield f"six-{a}{b}","oblique",_sweep(["XZ"]*6,six,[a]*3+[b]*3)


def apply(beam,path):
    """Change the path only. Do not convert angular weights into spot weights."""
    check(set(path)<={"mode","count","offset_deg","directions","arcs","tilts","angular_weights"},
          "方向筛选不能修改能谱、束径或逐球权重。")
    result=deepcopy(beam)
    for key in ("arcs","tilts","angular_weights"):result.pop(key,None)
    result.update(directions=[])
    result.update(deepcopy(path))
    bm.validate(result)
    return result


def normal(plane,tilt,heading):
    """Third rotated frame vector in LPS. See PointSet.hh and CounterSource.hh."""
    a,b,c={"XZ":(0,2,1),"XY":(0,1,2),"YZ":(1,2,0)}[plane]
    t,h=map(math.radians,(tilt,heading))
    n=[0.]*3
    n[a],n[b],n[c]=-math.sin(t)*math.sin(h),-math.sin(t)*math.cos(h),math.cos(t)
    return tuple(n)


def _frame(plane,tilt,heading):
    """Same local in-plane axes and rotation as the live BeamPaths preview."""
    a,b,c={"XZ":(0,2,1),"XY":(0,1,2),"YZ":(1,2,0)}[plane]
    t,h=map(math.radians,(tilt,heading))
    s,u=math.sin(h),math.cos(h)
    base=np.eye(3)[[a,b,c]]
    delta=(math.cos(t)-1)*(s*base[0]+u*base[1])+math.sin(t)*base[2]
    return base[0]+s*delta,base[1]+u*delta


def _interval(center,limit,start,width):
    """Overlap of cos(azimuth - center) >= limit and one wrapped sector."""
    r=np.arccos(np.clip(limit,-1,1))
    if width==math.tau:return 2*r
    c=(center-start)%math.tau
    return (np.maximum(0,np.minimum(width,c+r)-np.maximum(0,c-r))
            +np.maximum(0,np.minimum(width,c+r-math.tau))+np.maximum(0,width-(c-r+math.tau)))


def _band(low,high,h,d2,r2):
    """Full orbit, uniform area in sin(elevation). Mirrors BeamFraction.cap."""
    t2=np.minimum(1,r2/np.maximum(d2,r2))
    k,t=np.sqrt(1-t2),np.sqrt(t2)
    mass=t2/(1+k)
    if low==-1 and high==1:return mass
    mu=np.minimum(1,np.abs(h)/np.sqrt(np.maximum(d2,r2)))

    def cap(s):
        if s==0:return mass
        a=abs(s)
        b=math.sqrt((1-a)*(1+a))

        def lens(m):
            q=m-a*k
            z=np.sqrt(np.maximum(0,(b*t-q)*(b*t+q)))
            value=(np.arctan2(z,-q)-a*np.arctan2(z,k-a*m)-k*np.arctan2(z,a-k*m))/math.pi
            full=np.where(a>k,1-a,mass)
            return np.where(m==1,full,np.where(q<=-b*t,0,np.where(q>=b*t,full,np.maximum(0,value))))

        f=lens(mu)+lens(-mu)
        return 2*mass-f if s<0 else f

    return np.clip((cap(low)-cap(high))/(high-low),0,1)


class Coverage:
    """Exact coverage of points by a discrete direction or a uniform full ring."""
    def __init__(self,plan,xyz):
        balls=plan["spheres"]
        weights=np.array(bm.spot_weights(plan),dtype=float)
        self.w=weights/weights.sum()
        self.r2=np.array([(lm.aperture(plan,b)*.5)**2 for b in balls])
        xyz=np.asarray(xyz,dtype=float)
        check(xyz.ndim==2 and xyz.shape[1]==3 and np.isfinite(xyz).all(),"取样点必须为有限的三维坐标。")
        self.delta=xyz[:,None,:]-np.array([b["center_mm"] for b in balls])
        self.d2=np.einsum("ijk,ijk->ij",self.delta,self.delta)
        self.rings={}

    def _square(self,axis):
        return np.einsum("ijk,k->ij",self.delta,axis)**2

    def _ring(self,n):
        if n not in self.rings:
            h2=self._square(n)
            d=self.d2
            ratio=np.divide(self.r2-h2,d-h2,out=np.zeros_like(d),where=(d>self.r2)&(h2<self.r2))
            hit=(2/math.pi)*np.arcsin(np.sqrt(np.clip(ratio,0,1)))
            hit[d<=self.r2]=1.
            self.rings[n]=np.einsum("ij,j->i",hit,self.w)
        return self.rings[n]

    def _sector(self,row,tilt):
        plane,start,span,lo,hi,_=row
        h=np.einsum("ijk,k->ij",self.delta,normal(plane,*tilt))
        if lo!=hi:
            low,high=map(lambda x:math.sin(math.radians(x)),(lo,hi))
            check(abs(span)==360 and high-low>=1.e-7,"仅可解析整弧仰角带或固定仰角的部分弧。")
            hit=_band(low,high,h,self.d2,self.r2)
        else:
            a,b=_frame(plane,*tilt)
            x,y=(np.einsum("ijk,k->ij",self.delta,v) for v in (a,b))
            sine=math.sin(math.radians(lo))
            scale=np.sqrt((x*x+y*y)*(1-sine)*(1+sine))
            safe=np.where(scale<1.e-14,1,scale)
            v=h*sine
            limit=np.sqrt(np.maximum(0,self.d2-self.r2))
            center=np.arctan2(x,y)
            angle=math.radians(min(start,start+span))
            width=math.radians(abs(span))
            hit=(_interval(center,(limit-v)/safe,angle,width)
                 +_interval(center+math.pi,(limit+v)/safe,angle,width))/width
            hit=np.where(scale<1.e-14,np.abs(v)>=limit,np.clip(hit,0,1))
        hit[self.d2<=self.r2]=1.
        return np.einsum("ij,j->i",hit,self.w)

    def probe(self,beam,*,editor=False):
        bm.validate(beam)
        out=np.zeros(len(self.delta))
        if beam["mode"]=="sweep":
            arcs=bm.compiled_arcs(beam)
            total=sum(row[-1] for _,_,row in arcs)
            for i,_,row in arcs:
                plane,_,span,lo,hi,w=row
                tilt=beam["tilts"][i] if "tilts" in beam else [0,0]
                if abs(span)==360 and lo==hi==0:
                    out+=self._ring(normal(plane,*tilt))*(w/total)
                else:
                    check(editor,"仅支持零仰角整弧，不能把部分弧或仰角带当成整弧。")
                    out+=self._sector(row,tilt)*(w/total)
        else:
            if beam["mode"]=="vectors":
                dirs=beam["directions"]
                weights=bm.weights([d[-1] for d in dirs])
            else:
                count=bm.directions(beam)
                start=7.5 if beam["mode"]=="preset" else beam["offset_deg"]
                angles=[math.radians(start+i*360/count) for i in range(count)]
                dirs=[(math.sin(a),0.,math.cos(a)) for a in angles]
                weights=[1]*count
            total=sum(weights)
            for d,w in zip(dirs,weights,strict=True):
                axis=np.array(d[:3])/math.hypot(*d[:3])
                hit=self.d2-self._square(axis)<=self.r2+1.e-9
                out+=np.einsum("ij,j->i",hit,self.w)*(w/total)
        return out


def _sites(plan,spec,*,limit=None):
    cfg=lm.configure({},plan)
    axes=study_regions.cell_axes(spec)[1]
    sites,probes=[],[]
    for kind,_,a,b,mutual,center,lo,hi in study_regions.site_plan(cfg):
        if kind not in ("core","midpoint"):continue
        if limit is not None:
            # Refuse huge windows before allocating the first distance slab.
            widths=[int(axis.searchsorted(x+hi+1.e-10,"right")-axis.searchsorted(x-hi-1.e-10))
                    for axis,x in zip(axes,center)]
            check(math.prod(widths)<=1_000_000,"单个取样区域过大，超出本机几何筛选上限。")
        ids,state=study_regions.sphere_indices(spec,axes,center,lo,hi)
        label=f"球 {a+1} 核心" if b is None else f"球 {a+1} 与 {b+1} 的中点"
        check(state!="unresolved",f"{label}没有计分格中心，请核对取样半径和剂量间距。")
        check(state=="full",f"{label}未完整计分，请检查局部范围和 CT 边界。")
        if limit is not None:
            limit-=len(ids)
            check(limit>=0,"超出本机几何筛选上限。请减少球数或另选较粗的计分网格，原设置未改动。")
        xyz=np.column_stack([axis[i] for axis,i in zip(axes,np.unravel_index(ids,spec["shape"]))])
        site=dict(kind=kind,a=a+1,owner=cfg["point_targets"][a],center_mm=center.tolist(),
                  radius_mm=hi,cells=len(ids))
        if b is not None:
            delta=np.subtract(cfg["points"][b],cfg["points"][a])
            length=float(np.linalg.norm(delta))
            check(length>0,"同靶区存在重合球。")
            unit=delta/length
            axis=int(np.argmax(abs(unit)))
            direction="XYZ"[axis] if np.max(abs(np.delete(unit,axis)))<1.e-9 else "oblique"
            site.update(b=b+1,mutual=mutual,direction=direction,length_mm=length)
        sites.append(site)
        probes.append(xyz)
    check(sites,"没有可用的峰区。")
    return sites,probes


def _summarize(sites,values):
    peaks={s["a"]:float(x) for s,x in zip(sites,values) if s["kind"]=="core"}
    by_owner={}
    for s,x in zip(sites,values):
        row=by_owner.setdefault(s["owner"],dict(peaks=[],pairs=[]))
        if s["kind"]=="core":
            row["peaks"].append(float(x))
        else:
            ends=(peaks[s["a"]]+peaks[s["b"]])/2
            check(ends>0,"近邻两端均无直射覆盖。")
            row["pairs"].append(dict(a=s["a"],b=s["b"],direction=s["direction"],
                                     midpoint=float(x),mid_over_core=float(x/ends)))
    summary=[]
    for owner,data in sorted(by_owner.items()):
        pairs=data["pairs"]
        groups={}
        for p in pairs:groups.setdefault(p["direction"],[]).append(p["mid_over_core"])
        axes={k:dict(count=len(v),mid_over_core=median(v)) for k,v in sorted(groups.items())}
        medians=[r["mid_over_core"] for r in axes.values()]
        p10,mid,p90=map(float,np.quantile(data["peaks"],[.1,.5,.9]))
        check(mid>0 and p10>0,"峰区缺少几何覆盖。")
        summary.append(dict(owner=owner,cores=len(data["peaks"]),neighbours=len(pairs),
            core_p10=p10,core_median=mid,core_p90=p90,core_spread=(p90-p10)/mid,
            mid_over_core_p90=float(np.quantile([p["mid_over_core"] for p in pairs],.9)) if pairs else None,
            empty_midpoints=sum(p["midpoint"]==0 for p in pairs),directions=axes,
            direction_gap=max(medians)-min(medians) if len(medians)>1 else None))
    return summary


def _rank(summary,baseline):
    """Minimax across targets. An absent axis supplies no evidence of improvement."""
    terms=[]
    improved=False
    acceptable=True
    for s,b in zip(summary,baseline,strict=True):
        gap=s["direction_gap"]
        if gap is not None:
            improved|=gap<b["direction_gap"]-1.e-12
            acceptable&=gap<=b["direction_gap"]+1.e-12
        acceptable&=s["empty_midpoints"]<=b["empty_midpoints"]
        losses=dict(gap=gap or 0.,peak_spread=s["core_spread"],
                    peak_loss=max(0.,1.-s["core_p10"]/b["core_p10"]),
                    mid_rise=max(0.,(s["mid_over_core_p90"] or 0.)-(b["mid_over_core_p90"] or 0.)))
        terms.append(dict(owner=s["owner"],**losses,total=sum(losses.values())))
    return dict(eligible=acceptable and improved,penalties=terms,worst=max(r["total"] for r in terms))


def _current_path(beam,catalog):
    mode=beam["mode"]
    fields={"preset":(),"arc":("count","offset_deg"),"vectors":("directions",),
            "sweep":("arcs","tilts","angular_weights")}[mode]
    path=dict(mode=mode,**{k:deepcopy(beam[k]) for k in fields if k in beam})
    for name,_,candidate in catalog:
        if candidate==path:return name,None
    if mode=="sweep":
        for _,_,(_,_,span,lo,hi,_) in bm.compiled_arcs(beam):
            spread=math.sin(math.radians(hi))-math.sin(math.radians(lo))
            if lo!=hi and (abs(span)!=360 or spread<1.e-7):
                return None,"当前含变仰角部分弧或超窄仰角带，仅比较模板。原路径保留。"
    catalog.append(("current","current",path))
    return "current",None


def _interactive_limit(beams,spots):
    # Count cached planes only once. Bound raw sample memory and the product
    # of samples, sources and directions. Never subsample an existing grid.
    rings=set()
    cost=0
    for beam in beams:
        if beam["mode"]!="sweep":
            cost+=bm.directions(beam)
            continue
        for i,_,(plane,_,span,lo,hi,_) in bm.compiled_arcs(beam):
            if abs(span)==360 and lo==hi==0:
                tilt=beam["tilts"][i] if "tilts" in beam else [0,0]
                rings.add(normal(plane,*tilt))
            else:cost+=32 if lo==hi else 64
    return min(250_000,750_000_000//(spots*(cost+3*len(rings))))


def screen(plan,geometry,grid,*,editor=False):
    """Read-only screen. Keep the signed offline study schema immutable.

    The editor may compare a separate current path. The same 24-direction
    reference and the same target-local ranking apply in either case.
    """
    check(plan["spheres"],"请先在靶区内布球。")
    check(editor or plan["beam"]["mode"]=="preset","当前基准必须是已有的 24 向 XZ 预设。")
    spec=dosegrid.describe(geometry,grid)
    catalog=list(paths())
    if editor:
        deadline=monotonic()+20
        current,note=_current_path(plan["beam"],catalog)
    beams=[apply(plan["beam"],path) for _,_,path in catalog]
    limit=_interactive_limit(beams,len(plan["spheres"])) if editor else None
    sites,probes=_sites(plan,spec,limit=limit)
    sizes=np.array([len(x) for x in probes])
    ids=np.repeat(np.arange(len(sites)),sizes)
    xyz=np.concatenate(probes)
    sums=np.zeros((len(beams),len(sites)))
    # Bound the point × spot working set. Reuse each plane for every weight set.
    for start in range(0,len(xyz),4096):
        span=slice(start,start+4096)
        coverage=Coverage(plan,xyz[span])
        for i,beam in enumerate(beams):
            if editor:check(monotonic()<deadline,"本机几何筛选已达 20 秒上限，未改动当前方案。")
            sums[i]+=np.bincount(ids[span],coverage.probe(beam,editor=editor),minlength=len(sites))
    rows=[]
    missing=[]
    for (name,family,path),values in zip(catalog,sums/sizes,strict=True):
        if editor and any(s["kind"]=="core" and x<=0 for s,x in zip(sites,values,strict=True)):
            check(name!="xz24","基准有球核未命中，请核对束径和计分格间距。")
            missing.append(name)
            if name==current:current,note=None,"当前有球核未命中，仅比较其余可测路径。原路径保留。"
            continue
        summary=_summarize(sites,values)
        rank=_rank(summary,rows[0]["targets"] if rows else summary)
        rows.append(dict(id=name,family=family,path=path,targets=summary,rank=rank,
                         site_fractions=values.tolist()))
    picks=[rows[0]["id"]]
    for family in ("orthogonal","oblique"):
        choices=[r for r in rows if r["family"]==family and r["rank"]["eligible"]]
        if choices:picks.append(min(choices,key=lambda r:r["rank"]["worst"])["id"])
    if editor:
        # The UI needs only aggregate statistics and path descriptors. No
        # voxel data, sphere positions or patient names leave this function.
        for r in rows:
            del r["site_fractions"],r["rank"]
        diameters=[lm.aperture(plan,b) for b in plan["spheres"]]
        return dict(kind="geometric_direct_hit_fraction",current=current,note=note,
                    missing=missing,paths=rows,selected=picks,spacing=spec["spacing_mm"],
                    full=spec["full"],samples=len(xyz),beam_mm=[min(diameters),max(diameters)])
    return dict(schema="lattice-beam-screen-1",kind="geometric_direct_hit_fraction",
                warning="仅预测理想平行圆束的直射几何覆盖，不代表剂量、PVDR、临床可行性或验证结论。",
                sites=sites,paths=rows,selected=picks)
