"""Geometry and exact native support for ideal-beam screening, never for prescribing dose."""
from __future__ import annotations

from hashlib import sha256
import math

import numpy as np
from scipy.spatial import cKDTree

import anatomy
import influence_input as contract
import lattice_precision_online as online
import layout_design as design
import layout_model as lm
import layout_store
import records
import settings as st
import structures
import study_measure
import study_regions
from settings import check


def configuration(plan,seed,segments):
    check(type(segments) is int and 1<=segments<=25,"一次采集须为 1 至 25 个独立计算段。")
    check(type(seed) is int and 1<=seed<=10**9,"请核对随机种子。")
    return lm.configure(dict(st.BASE,seed=seed,packets=segments*100,flight="grouped",save_grid=True,
                            long_run=True,scoring=dict(grid=dict(contract.GRID),storage="full")),plan)


def indices(cells,ids):
    ix=np.searchsorted(cells,ids)
    check(np.all(ix<len(cells)) and np.array_equal(cells[ix],ids),"剂量分量缺少必需的统计体素。")
    return ix


def select(meta,selected,avoid):
    items={r["index"]:r for r in meta.get("structures",{}).get("items",[]) if r["role"]=="OAR"}
    for values in (selected,avoid):
        check(type(values) is list and all(type(i) is int and i in items for i in values)
              and len(set(values))==len(values),"器官编号重复或不属于本病例。")
    check(set(avoid)<=set(selected),"避让器官必须同时纳入剂量分析。")
    return items


class Obstacle:
    """Distance to closed physical voxel boxes. The tree only narrows candidates."""
    def __init__(self,geometry,mask):
        check(bool(mask.any()),"避让器官没有可用勾画。")
        self.mask=mask
        self.step=np.asarray(geometry["spacing_mm"])
        self.first=np.asarray(geometry["first_center_rel_mm"])
        self.half=.5*self.step
        self.diagonal=float(np.linalg.norm(self.half))
        from scipy.ndimage import binary_erosion
        # An outside query's nearest occupied voxel lies on the surface.
        border=mask&~binary_erosion(mask)
        self.tree=cKDTree(np.argwhere(border)*self.step+self.first)

    def distance(self,point):
        p=np.asarray(point)
        ijk=np.floor((p-self.first+self.half)/self.step).astype(int)
        if np.all(ijk>=0) and np.all(ijk<self.mask.shape) and self.mask[tuple(ijk)]:return 0.
        upper,_=self.tree.query(p)
        candidates=self.tree.query_ball_point(p,upper+self.diagonal+design.EPS)
        return float(np.min(np.linalg.norm(np.maximum(np.abs(self.tree.data[candidates]-p)-self.half,0.),axis=1)))


def geometry_review(ctx,plan,avoid,margin,obstacles=None):
    check(type(margin) in (float,int) and math.isfinite(margin) and 0<=margin<=100,
          "器官避让距离须在 0 至 100 mm 内。")
    review=ctx.require(plan)
    rows=[]
    lookup=select(ctx.meta,avoid,avoid)
    for i in avoid:
        item=lookup[i]
        obstacle=(obstacles[i] if obstacles is not None else
                  Obstacle(ctx.g,structures.read_mask(ctx.case,ctx.g,item)))
        gaps=[obstacle.distance(b["center_mm"])-.5*lm.diameter(plan,b) for b in plan["spheres"]]
        j=int(np.argmin(gaps))
        check(gaps[j]+design.EPS>=margin,
              f'球 {j+1} 与 {item["name"]} 的表面间距为 {gaps[j]:.3g} mm，未达到避让要求。')
        rows.append(dict(index=i,label=item["name"],gap_mm=gaps[j],sphere=j+1))
    return dict(clearances=rows,targets=review["targets"])


def fingerprint(ctx,plan,support,version):
    # Physical dependence excludes a label, plan revision or sphere lock. A new
    # lock still requires a fresh review of geometry and candidate constraints.
    cfg=ctx.cfg
    return dict(schema=contract.FORMAT,case=plan["case_sha256"],grid=ctx.spec,
                beam=sha256(lm.source_text(plan)).hexdigest(),
                spectrum=sha256(st.incident_spectrum(cfg)).hexdigest() if cfg["spectrum"]!="mono" else "mono",
                centers=cfg["points"],targets=cfg["point_targets"],sampling=plan["sampling"],
                diameters=[lm.diameter(plan,b) for b in plan["spheres"]],
                support=sha256(support).hexdigest(),driver=st.ct_acceleration(cfg),
                implementation=lm.digest(version),unit="MeV",rays=math.ceil(400/len(cfg["points"])))


class Space:
    def __init__(self,case,plan,selected,avoid,margin,*,version=None):
        self.case=case
        self.plan=plan
        editor=design.Context(case,anatomy.verify(case))
        self.editor=editor
        self.items=select(editor.meta,selected,avoid)
        self.selected=sorted(selected)
        self.avoid=sorted(avoid)
        self.margin=margin
        self.review=geometry_review(editor,plan,self.avoid,margin)
        check(plan["revision"]>0,"请先保存布球方案。")
        layout_store.require_snapshot(editor,lm.configure(st.BASE,plan))
        contract.check_source(plan)
        check(all(b["weight"]==1. for b in plan["spheres"]),
              "基线球的相对权重需为 1，已调整的权重方案请使用完整复算。")
        cfg=st.validated(configuration(plan,1,1),case.parent)
        self.ctx=ctx=study_regions.Context(case.parent,cfg)
        check(ctx.spec["native"] and ctx.saved is None and ctx.n<=contract.LIMIT,
              "分量需要未裁剪的原生网格，当前网格超出支持范围。")
        contract.check_request(st.segment_config(cfg,0),ctx.g)
        _,taps,profile=online._layout(ctx)
        check(not profile["issue"],profile["issue"] or "无法生成完整峰谷剖面。")
        self.lines=profile["lines"]
        self.weights=profile["weights"]
        self.areas=[r for r in ctx.regions if r.meta["role"] in ("site","GTV","target_union")
                    or r.meta["role"]=="OAR" and r.meta["owner"] in self.selected]
        for r in self.areas:
            check(r.meta["state"]=="full" and r.ids.size>0 and r.fraction is None,
                  f'{r.meta["label"]} 未完整覆盖，无法纳入权重筛选。')
        self.targets={r.meta["owner"]:r for r in self.areas if r.meta["role"]=="GTV"} or {0:ctx.union}
        self.organs={r.meta["owner"]:r for r in self.areas if r.meta["role"]=="OAR"}
        self.cores=sorted((r for r in self.areas if r.meta.get("kind")=="core"),key=lambda r:r.meta["a"])
        self.owners=sorted({r.meta["owner"] for r in self.cores})
        self.spots=len(plan["spheres"])
        check(len(self.cores)==self.spots and set(self.owners)<=set(self.targets) and
              set(self.organs)==set(self.selected),"球、靶区或器官统计区域不完整。")
        self.index=np.unique(np.concatenate([taps]+[r.ids for r in self.areas])).astype("<u4")
        self.support=indices(self.index,taps)[profile["lookup"]]
        self.mass=ctx.grams[self.index]
        check(np.isfinite(self.mass).all() and np.all(self.mass>0),"研究区域包含无效体素质量。")
        self.positions={r.meta["index"]:indices(self.index,r.ids) for r in self.areas}
        self.scale=study_measure.factor(cfg)*50*st.photons_per_packet(cfg["points"])
        self.capacity=contract.sizes(ctx.n,len(self.index),self.spots)
        self.segment_photons=100*st.photons_per_packet(cfg["points"])
        self.source=fingerprint(ctx,plan,self.index.tobytes(),version or records.provenance(compute_only=True))
        self.key=lm.digest(self.source)

    def positions_for(self,region):
        return self.positions[region.meta["index"]]

    def dose(self,energy,segments):
        check(type(segments) is int and segments>=1 and energy.shape==self.mass.shape,"分量形状或统计段数错误。")
        x=energy*(self.scale/(self.segment_photons*segments))/self.mass
        check(np.isfinite(x).all() and x.min()>=0.,"剂量重组出现无效数值。")
        return x
