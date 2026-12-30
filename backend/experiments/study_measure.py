"""Dose and stopping statistics for a single possibly cropped tally.

A sample is a whole block of 50 source packets. A missing voxel is never
filled with zero. Region means weight by mass, DVH percentiles by volume.
"""
from __future__ import annotations

import math
import numpy as np

import paired
import settings as st
import structures

check=st.check


def factor(cfg):
    return st.DOSE_FACTOR*.001/(paired.SIZE*st.photons_per_packet(cfg["points"]))


def block_dose(ctx,signals,area):
    row=area.meta
    if not row["grams"]:return {}
    scale=factor(ctx.cfg)/row["grams"]
    return {arm:x[:,row["index"]]*scale for arm,x in signals.items()}


def status(ctx,signals,count):
    """Replay each eligible endpoint in order, including after a restart."""
    cfg=ctx.cfg
    sizes=st.segment_plan(cfg)[:count]
    arms=st.modes(cfg)
    n=len(ctx.regions)
    total=sum(sizes)//paired.SIZE
    check(0<len(sizes)==count and set(signals)==set(arms)
          and all(x.shape==(total,n) and np.isfinite(x).all() and x.min()>=0
                  for x in signals.values()),"逐批统计的批数、维度或数值异常。")
    means=np.zeros((len(arms),n))
    m2=np.zeros_like(means)
    streak=blocks=0
    limits=np.array([r.meta["limit"] or 0. for r in ctx.regions])
    complete=np.array([r.meta["state"]=="full" for r in ctx.regions])
    sites=np.array([r.meta["role"]=="site" for r in ctx.regions])
    checks=[]
    for size in sizes:
        check(streak<2 or not cfg["adaptive"],"达到统计目标后出现了额外分段。")
        for _ in range(size//paired.SIZE):
            obs=np.asarray([signals[arm][blocks] for arm in arms])
            blocks+=1
            delta=obs-means
            means+=delta/blocks
            m2+=delta*(obs-means)
        se=np.sqrt(np.maximum(m2,0.)/(blocks*(blocks-1)))
        rse=np.divide(se,means,out=np.full_like(means,np.inf),where=means>0)
        usable=(means>0)&complete
        satisfied=usable&(rse<=limits)
        required=limits>0.
        eligible=blocks*paired.SIZE>=600
        passed=bool(eligible and required.any() and satisfied[:,required].all())
        streak=streak+1 if passed else 0
        def worst(subset):
            mask=required&subset
            if mask.any() and usable[:,mask].all():return float(rse[:,mask].max())
            return None
        checks.append(dict(packets=blocks*paired.SIZE,eligible=eligible,passed=passed,
                           streak=streak,remaining=int((~satisfied[:,required]).sum()),
                           region_rse=worst(~sites),worst_rse=worst(sites)))
    pending=[]
    for arm_idx,arm in enumerate(arms):
        for i in np.flatnonzero(required&~satisfied[arm_idx]):
            region=ctx.regions[i].meta
            reason=region["state"] if not complete[i] else (
                    "zero" if not usable[arm_idx,i] else "above")
            pending.append(dict(arm=arm,index=int(i),reason=reason))
    def dose(kind):
        area=ctx.group(kind)
        if area and area.meta["grams"]>0.:
            return float(means[0,area.meta["index"]]*factor(cfg)/area.meta["grams"])
        return None
    core,mid=dose("core"),dose("midpoint")
    packets=blocks*paired.SIZE
    return dict(segments=count,blocks=blocks,packets=packets,
                photons=packets*st.photons_per_packet(cfg["points"]),
                met=streak>=2,streak=streak,core=core,mid=mid,
                ratio=core/mid if core is not None and mid else None,
                region_rse=checks[-1]["region_rse"],worst_rse=checks[-1]["worst_rse"],
                pending=pending,checks=checks)


def verify_means(ctx,signals,maps):
    """Check every nonempty mean against the final rounded float32 field."""
    for region in ctx.regions:
        for arm,series in block_dose(ctx,signals,region).items():
            actual=region.total(ctx.grams,maps[arm])/region.meta["grams"]
            check(math.isclose(actual,float(series.mean()),rel_tol=1.e-7,abs_tol=1.e-43),
                  "最终剂量与独立逐批统计不一致。")


def readings(ctx,signals,maps):
    matched=len(signals)==2
    verify_means(ctx,signals,maps)
    stats=[]
    for r in ctx.regions:
        series=block_dose(ctx,signals,r)
        item=dict(**r.meta,stats=paired.summary(series,matched,keep_blocks=False) if series else None)
        if series and r.meta["role"] in ("GTV","target_union","OAR"):
            item["volume"]={}
            for arm,dose in maps.items():
                values=structures.dose_stats(dose[r.ids],r.mass(ctx.grams),r.volumes,
                                             stable=getattr(ctx,"stable_volume",True))
                values["rse"]=item["stats"][arm]["rse"]
                item["volume"][arm]=values
        stats.append(item)
    ratios=[]
    for area in ctx.regions:
        r=area.meta
        if r["role"]!="group" or r["kind"]!="core":continue
        mid=ctx.group("midpoint",r["owner"])
        if mid is None:continue
        core_data=block_dose(ctx,signals,area)
        mid_data=block_dose(ctx,signals,mid)
        ratio=(paired.summary(core_data,matched,mid_data,keep_blocks=False)
               if core_data and mid_data else None)
        ratios.append(dict(owner=r["owner"],core=r["index"],midpoint=mid.meta["index"],
                           complete=r["state"]==mid.meta["state"]=="full",stats=ratio))
    return stats,ratios


def csv_rows(record):
    # Quote spreadsheet formulas in user-provided names on export only.
    def safe(text):
        return "'"+text if text.lstrip().startswith(("=","+","-","@")) else text
    rows=[]
    for row in record["locations"]:
        for arm in st.modes(record["config"]):
            values=(row["stats"] or {}).get(arm,{})
            diff=(row["stats"] or {}).get("difference") or {}
            vol=row.get("volume",{}).get(arm,{})
            pos=row.get("center") or [None]*3
            rows.append(dict(region=row["index"],role=row["role"],owner=row.get("owner"),
                name=safe(row["label"]),arm=arm,coverage_state=row["state"],
                coverage=row.get("coverage"),volume_ml=row.get("volume_ml"),
                x_rel_mm=pos[0],y_rel_mm=pos[1],z_rel_mm=pos[2],
                r_min_mm=row.get("rmin_mm"),r_max_mm=row.get("rmax_mm"),
                cells=row["cells"],grams=row["grams"],mean_uGy_per_million=values.get("mean"),
                se=values.get("se"),rse=values.get("rse"),limit=row["limit"],
                d2=vol.get("d2"),d50=vol.get("d50"),d95=vol.get("d95"),d98=vol.get("d98"),
                volume_mean=vol.get("volume_mean"),gpu_vs_cpu_pct=diff.get("pct"),
                diff_se_pct_points=diff.get("pct_se")))
    return rows
