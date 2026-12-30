"""Mass-overlap ROI and sampled-sphere statistics on a single dose grid."""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np

import dosegrid
import geometry as geo
import measure
import scoring
import settings as st
import structures

check=st.check


def cell_axes(spec):
    edges,centers=[],[]
    for n,d,(lo,hi) in zip(spec["shape"],spec["spacing_mm"],spec["bounds_rel_mm"]):
        edge=lo+np.arange(n+1,dtype="f8")*d
        edge[-1]=hi
        check(np.all(np.diff(edge)>0.),"剂量网格含零体积单元。")
        edges.append(edge)
        centers.append(.5*(edge[:-1]+edge[1:]))
    return edges,centers


def sphere_indices(spec,axes,center,lo,hi):
    """Center inclusion on dose cells, including a clipped last cell."""
    shape=tuple(spec["shape"])
    bounds=spec["bounds_rel_mm"]
    contained=all(a<=x-hi+1.e-10 and x+hi<=b+1.e-10 for x,(a,b) in zip(center,bounds))
    if all(a<=x<=b for x,(a,b) in zip(center,bounds)):
        nearest=0.
    else:
        nearest=math.sqrt(sum((max(a-x,x-b,0.))**2 for x,(a,b) in zip(center,bounds)))
    farthest=math.sqrt(sum(max(abs(x-a),abs(x-b))**2 for x,(a,b) in zip(center,bounds)))
    if nearest>=hi or (lo>0 and farthest<=lo):
        return np.empty(0,dtype="i4"),"unscored"
    windows=[]
    for a,x in zip(axes,center):
        windows.append((int(a.searchsorted(x-hi-1.e-10)),int(a.searchsorted(x+hi+1.e-10,"right"))))
    dx,dy,dz=[(axis[i:j]-x)**2 for axis,(i,j),x in zip(axes,windows,center)]
    # Limit the temporary distance volume to one slab even for fine grids.
    base=dy[:,None]+dz[None,:]
    ids=[]
    for i,d in enumerate(dx,windows[0][0]):
        r2=base+d
        ok=r2<=hi*hi
        if lo>0:ok&=r2>lo*lo
        y,z=np.nonzero(ok)
        if y.size:
            ids.append((((i*shape[1]+y+windows[1][0])*shape[2])+z+windows[2][0]).astype("i4"))
    if not ids:return np.empty(0,dtype="i4"),"unresolved"
    return np.concatenate(ids),"full" if contained else "partial"


@dataclass
class Region:
    meta: dict
    ids: np.ndarray
    # Energy fraction in a partially covered cell uses ROI mass, while
    # DVH uses physical volume. Both are independently derived from the CT.
    fraction: np.ndarray | None = None
    volumes: np.ndarray | None = None

    def integral(self,energy):
        values=energy[self.ids]
        if self.fraction is not None:values=values*self.fraction
        return float(values.sum(dtype="f8"))

    def mass(self,grams):
        values=grams[self.ids]
        if self.fraction is not None:values=values*self.fraction
        return values

    def total(self,grams,dose):
        return float(np.sum(self.mass(grams)*dose[self.ids]))


def combined(kind,regions,owner=None,limit=None):
    if all(r.meta["state"]=="full" for r in regions):state="full"
    elif any(r.ids.size for r in regions):state="partial"
    elif any(r.meta["state"]=="unresolved" for r in regions):state="unresolved"
    else:state="unscored"
    ids=(regions[0].ids if len(regions)==1 else np.unique(np.concatenate([r.ids for r in regions])))
    label=regions[0].meta["title"]+"并集"
    return Region(dict(role="group",label=label,kind=kind,owner=owner,state=state,
                       members=[r.meta["index"] for r in regions],limit=limit),ids)


def overlap(g,spec,mask,rho,grams,meta,*,stable=True):
    native_voxels=int(np.count_nonzero(mask))
    original=meta.get("original_voxels",native_voxels)
    if spec["native"]:
        ids=np.flatnonzero(mask).astype("i4")
        fraction=volumes=None
        v=ids.size*g["voxel_volume_mm3"]
    else:
        vol=dosegrid.integrate(g,spec,mask,stable=stable).ravel()
        ids=np.flatnonzero(vol>0.).astype("i4")
        volumes=vol[ids]
        del vol
        v=float(volumes.sum())
        partial=dosegrid.integrate(g,spec,rho*mask,stable=stable).ravel()[ids]*.001
        fraction=partial/grams[ids]
        check(np.isfinite(fraction).all() and np.all((fraction>0)&(fraction<=1.+1.e-10)),
              "轮廓交叠质量超出计分体素范围。")
        fraction=np.minimum(fraction,1.)
    original_v=original*g["voxel_volume_mm3"]
    coverage=v/original_v if original_v else 0.
    check(0<=coverage<=1.+1.e-10,"器官覆盖率异常。")
    if math.isclose(coverage,1.,rel_tol=1.e-10):
        coverage=1.
    state="full" if coverage==1. else "partial" if ids.size else "unscored"
    return Region(dict(**meta,state=state,coverage=coverage,volume_ml=v*.001,
                       reference_ml=original_v*.001),ids,fraction,volumes)


def enlarged(mask,g,margin):
    """Native voxel-centre Euclidean expansion in mm, with separate XYZ pitches."""
    if not margin or not mask.any():return mask
    from scipy.ndimage import distance_transform_edt
    return distance_transform_edt(~mask,sampling=g["spacing_mm"])<=margin+1.e-10


def intersecting(spec,g,mask,*,stable=True):
    if spec["native"]:return mask.ravel()
    return dosegrid.integrate(g,spec,mask,stable=stable).ravel()>0.


def site_plan(cfg):
    groups=cfg.get("point_targets")
    if "plan" not in cfg:
        keys=("core","inner","outer","midpoint")
        for kind,a,b,mutual,center,lo,hi in geo.samples(cfg["points"],groups):
            yield keys[kind],measure.KINDS[kind],a,b,mutual,center,lo,hi
        return
    import layout_model as lm
    plan=cfg["plan"]
    balls=plan["spheres"]
    points=np.asarray(cfg["points"],dtype="f8")
    levels=[lm.shell_ranges(plan,b) for b in balls]
    for k in range(len(levels[0])):
        key=("core","inner","outer")[k] if k<3 else "shell"+str(k)
        title=(f"第 {k} 壳" if k and plan["sampling"]["mode"]=="custom" else measure.KINDS[k])
        for i,p in enumerate(points):
            lo,hi=levels[i][k]
            yield key,title,i,None,False,p,lo,hi
    for i,j,mutual in geo.neighbors(points,groups):
        yield ("midpoint",measure.KINDS[3],i,j,mutual,(points[i]+points[j])*.5,0.,
               plan["sampling"]["midpoint_mm"])


class Context:
    def __init__(self,cases,cfg,*,stable=True):
        self.stable_volume=stable
        self.cfg=cfg
        self.geometry_check={}
        self.case=measure.checked_case(cases,cfg)
        self.meta=st.read(self.case/"case.json")
        labels,target,g=measure.geometry(cfg,self.case)
        self.g=g
        self.spec=spec=scoring.validate(cfg,self.meta)
        opts=cfg["scoring"]
        self.mode=opts.get("storage","standard")
        self.edges,self.axes=cell_axes(spec)
        self.shape=tuple(spec["shape"])
        self.n=math.prod(self.shape)
        self.limits={**scoring.DEFAULT_LIMITS,**opts.get("limits",{})}
        self.regions=[]
        rho=measure.Density(labels,self.case)[:]
        self.grams=dosegrid.masses(g,spec,rho,stable=stable).ravel()
        self.rois=self.meta.get("structures",{}).get("items",[])
        keep=np.zeros(self.n,dtype=bool) if self.mode=="standard" else None
        self.union=self.add(overlap(g,spec,target,rho,self.grams,dict(
            role="target_union",label="GTV 并集",limit=None if self.rois else self.limits.get(
                    "targets",{}).get("GTV",self.limits["gtv"])),stable=stable))
        if keep is not None:
            keep|=intersecting(spec,g,enlarged(target,g,opts.get("margin_mm",10.)),stable=stable)
            for box in opts.get("extra_boxes",[]):
                inside=[(e[1:]>lo)&(e[:-1]<hi) for e,(lo,hi) in zip(self.edges,box)]
                keep.reshape(self.shape)[np.ix_(*inside)]=True
        for item in self.rois:
            mask=structures.read_mask(self.case,g,item)
            name=item["name"]
            is_gtv=item["role"]=="GTV"
            limit=(self.limits.get("targets",{}).get(name,self.limits["gtv"]) if is_gtv else
                   self.limits.get("organs",{}).get(name))
            area=overlap(g,spec,mask,rho,self.grams,dict(
                role=item["role"],label=name,owner=item["index"],limit=limit,
                original_voxels=item["original_voxels"], **structures.contour_notes(item)),stable=stable)
            self.add(area)
            if keep is not None and name in opts.get("organs",[]):keep[area.ids]=True
        del labels,rho,target
        self.sites(keep)
        if keep is not None and st.regional_precision(cfg):
            import lattice_precision_online
            lattice_precision_online.extend_saved(self,keep)
        self.saved=(None if self.mode=="full" else np.flatnonzero(keep).astype("<i4")
                    if keep is not None else np.empty(0,dtype="<i4"))
        self.saved_count=self.n if self.saved is None else len(self.saved)
        self.cost=scoring.estimate(g,cfg,saved_cells=self.saved_count)

    def add(self,region):
        info=region.meta
        mass=float(region.mass(self.grams).sum())
        check(bool(region.ids.size)==(mass>0),"取样质量异常。")
        info.update(index=len(self.regions),cells=int(region.ids.size),grams=mass)
        self.regions.append(region)
        return region

    def sites(self,keep):
        groups=self.cfg.get("point_targets")
        regions=[]
        keys=[]
        for key,title,a,b,mutual,center,lo,hi in site_plan(self.cfg):
            if key not in keys:keys.append(key)
            index,state=sphere_indices(self.spec,self.axes,center,lo,hi)
            label=title+(" "+str(a+1) if b is None else f" {a+1}–{b+1}")
            area=Region(dict(role="site",kind=key,title=title,owner=groups[a] if groups else 0,
                       a=a+1,b=b+1 if b is not None else None,mutual=bool(mutual),label=label,
                       center=center.tolist(),rmin_mm=lo,rmax_mm=hi,state=state,
                       limit=self.limits.get(key,self.limits["outer"])),index)
            regions.append(self.add(area))
            if keep is not None:keep[index]=True
        owners=sorted({r.meta["owner"] for r in regions})
        for owner in [None,*owners]:
            for key in keys:
                items=[r for r in regions if r.meta["kind"]==key
                       and (owner is None or r.meta["owner"]==owner)]
                if not items:continue
                limit=self.limits["group"] if owner is not None and key!="midpoint" else None
                self.add(combined(key,items,owner,limit))

    def values(self,block):
        return np.array([item.integral(block) for item in self.regions])

    def selection(self,values):
        return values if self.saved is None else values[self.saved]

    def signature(self):
        import hashlib
        return hashlib.sha256(st.canonical(dict(grid=self.spec,regions=[r.meta for r in self.regions],
            cfg=self.cfg,case_digest=st.sha(self.case/"case.json"),stored=self.saved_count))).hexdigest()

    def group(self,kind,owner=None):
        return next((r for r in self.regions if r.meta["role"]=="group"
                     and r.meta["kind"]==kind and r.meta["owner"]==owner),None)
