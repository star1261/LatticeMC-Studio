"""Read-only comparison of matched synthetic Monte Carlo direction studies.

Only final dose, mass and the small provenance/site records are consumed.
Never open block voxel archives, execute transport or update an input report.
"""
from __future__ import annotations

import argparse
import hashlib
import math
from pathlib import Path
import re
import zipfile

import numpy as np

import beam_model
import beam_research
import dosegrid
from lattice_analysis_archive import Archive
import layout_design
import layout_model as lm
import layout_store
import measure
import records
import settings as st
import structures
import study_job
import study_profiles
import study_regions
from settings import check


UNITS="µGy / 10⁶ incident photons"
NAMES={"baseline":"24 向 XZ","candidate1":"三正交弧","candidate2":"30 条斜弧"}
DESIGN=["xz24","orthogonal","even30"]
AXES="XYZ"


def distribution(values):
    """Missing ratios are explicitly counted. Never replace them with zero."""
    valid=[v for v in values if v is not None]
    check(all(math.isfinite(v) for v in valid),"统计量中存在非有限值。")
    keys=("min","q25","median","q75","max")
    levels=np.quantile(valid,[0,.25,.5,.75,1]).tolist() if valid else [None]*5
    return dict(zip(keys,levels),count=len(valid),missing=len(values)-len(valid))


def _ratio(x,y):
    return x/y if y is not None and y>0 else None


def _weighted(dose,grams,ids):
    w=grams[ids]
    return float(np.sum(dose[ids]*w)/w.sum())


def _volume(dose,grams,ids,cell_ml):
    stats=structures.dose_stats(dose[ids],grams[ids])
    # This study requires a full native grid with constant voxel volumes.
    return dict(cells=len(ids),volume_ml=len(ids)*cell_ml,grams=float(grams[ids].sum()),
                mean=stats["mean"],d2=stats["d2"],d50=stats["d50"],d95=stats["d95"],
                d98=stats["d98"],d10=stats["dvh"][10],d90=stats["dvh"][90],
                volume_mean=stats["volume_mean"],maximum=stats["dvh"][0])


def _directions(pairs):
    rows={}
    for axis in AXES:
        members=[p for p in pairs if p["direction"]==axis]
        check(members,"合成方向比较需要三个轴均有近邻球对。")
        rows[axis]=dict(count=len(members),**{
            key:distribution([p[key] for p in members]) for key in
            ("midpoint","pair_core","fixed_ratio","line_peak","line_valley","pvdr")})
    check(sum(r["count"] for r in rows.values())==len(pairs),"当前合成基准只支持轴向近邻。")
    return rows


def _gap(groups,key):
    if any(row[key]["missing"] for row in groups.values()):return None
    values=[row[key]["median"] for row in groups.values()]
    return max(values)-min(values)


class Sites:
    """Freeze the physical support just once, before examining any dose values."""

    def __init__(self,archive,case):
        self.grid=grid=archive.record["grid"]
        self.shape=tuple(grid["shape"])
        self.axes=study_regions.cell_axes(grid)[1]
        self.mass=np.array(archive.mass,copy=True)
        check(np.isfinite(self.mass).all() and self.mass.min()>0,"归档体素质量无效。")
        labels,target,g=measure.geometry(archive.cfg,case)
        check(g==archive.record["geometry"] and labels.shape==target.shape==self.shape,
              "合成病例的材料、靶区与剂量几何不符。")
        self.cell_ml=math.prod(grid["spacing_mm"])*.001
        check(np.allclose(self.mass,measure.Density(labels,case)[:].ravel()*self.cell_ml,
                          rtol=1.e-10,atol=1.e-15),"材料密度与归档质量不符。")
        self.areas=dict(gtv=np.flatnonzero(target),outside=np.flatnonzero((labels!=0)&~target))
        self.sites={}
        cfg=archive.cfg
        for kind,_,a,b,_,xyz,lo,hi in study_regions.site_plan(cfg):
            if kind not in ("core","midpoint"):continue
            ids,state=study_regions.sphere_indices(grid,self.axes,xyz,lo,hi)
            check(state=="full" and lo==0 and hi==5,"要求完整计分的 5 mm 核心和中点球。")
            self.sites[(a+1,b+1 if b is not None else None)]=ids
        for name,core in (("core",True),("midpoint",False)):
            groups=[ids for (a,b),ids in self.sites.items() if core==(b is None)]
            check(groups,"缺少核心或近邻中点。")
            self.areas[name]=np.unique(np.concatenate(groups))
        check(all(len(ids) for ids in self.areas.values()),"靶区或靶外非空气范围为空。")
        self.lines=archive.paths
        self.positions=cfg["points"]
        self.owners=cfg["point_targets"]
        self.planes=[]
        for name,a,b,c in (("XY",0,1,2),("XZ",0,2,1),("YZ",1,2,0)):
            # Most occupied lattice plane. Break ties by distance to CT centre.
            coords=[p[c] for p in self.positions]
            anchor=min(set(coords),key=lambda v:(-coords.count(v),abs(v),v))
            index=int(np.argmin(abs(self.axes[c]-anchor)))
            self.planes.append(dict(name=name,axis=c,index=index,count=self.shape[c],
                relative_mm=float(self.axes[c][index]),width_mm=self.shape[a]*grid["spacing_mm"][a],
                height_mm=self.shape[b]*grid["spacing_mm"][b]))

    def slices(self,dose):
        field=dose.reshape(self.shape)
        result=[]
        for p in self.planes:
            plane=field.take(p["index"],axis=p["axis"]).T
            result.append(plane if p["axis"]==2 else plane[::-1])
        return result

    def measurements(self,dose,record=None):
        check(dose.shape==self.mass.shape and np.isfinite(dose).all() and dose.min()>=0,
              "原始剂量网格无效。")
        volumes={k:_volume(dose,self.mass,ids,self.cell_ml) for k,ids in self.areas.items()}
        fixed={k:_weighted(dose,self.mass,ids) for k,ids in self.sites.items()}
        if record is not None:self._check_record(record,volumes,fixed)
        cores=[dict(ball=i+1,owner=self.owners[i],center_mm=pt,mean=fixed[i+1,None])
               for i,pt in enumerate(self.positions)]
        pairs=[]
        for line in self.lines:
            meta=line.info
            a,b=meta["a"],meta["b"]
            ends=.5*(fixed[a,None]+fixed[b,None])
            mid=fixed[a,b]
            profile=study_profiles.sample(meta,line.stencil,dose,np.zeros(3))
            pairs.append(dict(a=a,b=b,owner=meta["owner"],direction=meta["direction"],
                              pair_core=ends,midpoint=mid,fixed_ratio=_ratio(ends,mid),
                              line_peak=profile.get("peak_mean"),line_valley=profile.get("valley",{}).get("dose"),
                              line_status=profile["reason"] or "ok",pvdr=profile["pvdr"]))
        groups=_directions(pairs)
        metrics={k:v["mean"] for k,v in volumes.items()}
        metrics.update(core_mid_ratio=_ratio(metrics["core"],metrics["midpoint"]),
                       gtv_d95=volumes["gtv"]["d95"],gtv_d2=volumes["gtv"]["d2"],
                       outside_d2=volumes["outside"]["d2"],midpoint_gap=_gap(groups,"midpoint"),
                       pvdr_gap=_gap(groups,"pvdr"))
        for axis,r in groups.items():
            for key in ("midpoint","fixed_ratio","pvdr"):
                metrics[key+"_"+axis]=r[key]["median"]
        return dict(metrics=metrics,volumes=volumes,cores=cores,pairs=pairs,directions=groups,
                    core_spread=distribution([x["mean"] for x in cores]))

    @staticmethod
    def _check_record(record,volumes,fixed):
        # Compare F32-derived fixed locations against the independently stored
        # F64 signal means, at the tolerance used by study_measure.verify_means.
        checked=set()
        for loc in record["locations"]:
            if loc["role"]=="site" and loc["kind"] in ("core","midpoint"):
                key=loc["a"],loc["b"]
                value=fixed[key]
            elif loc["role"]=="target_union":
                key="gtv"
                value=volumes[key]["mean"]
            elif loc["role"]=="group" and loc["owner"] is None and loc["kind"] in ("core","midpoint"):
                key=loc["kind"]
                value=volumes[key]["mean"]
            else:continue
            check(key not in checked and loc["state"]=="full" and math.isclose(
                  value,loc["stats"]["gpu"]["mean"],rel_tol=1.e-7,abs_tol=1.e-43),
                  "原始剂量与区域计分均值不符。")
            checked.add(key)
        check(checked==set(fixed)|{"core","midpoint","gtv"},"归档缺少固定取样位置。")


def _sources(path):
    """Exclude display and offline analysis code from transport comparability."""
    v=st.read(records.regular(path/"version.json"))
    components={k:h for k,h in v["components"].items()
                if not k.startswith(("ui/","research/","beam_research","lattice_analysis"))}
    check(all(k in components for k in ("transport.py","beam_model.py","settings.py","study_job.py")),
          "计算程序的来源记录不完整。")
    return lm.digest(components)


def _job(folder):
    results=records.folder(folder,"results","results")
    found=[p for p in results.iterdir() if re.fullmatch(st.RUN_ID,p.name) and (p/records.RECEIPT).is_file()]
    check(len(found)==1,"每个方向须有且只有一个完成任务。")
    return records.folder(results,found[0].name)


def _open(root,entry,screen):
    folder=records.folder(root,entry["folder"],"baseline|candidate1|candidate2")
    marker=records.regular(folder/"queue-phantom.json")
    check(st.sha(marker)==entry["marker_sha256"],"试算输入与筛选清单不符。")
    info=st.read(marker)
    cfg=info["config"]
    check(cfg["case_id"]=="ctsynthetic" and cfg["phantom"]=="case" and cfg["engine"]=="gpu"
          and cfg["adaptive"] is False and cfg["flight"]=="grouped" and "plan" in cfg,
          "仅支持已保存方案、固定包数、优化调度的合成 CT。")
    case=records.folder(records.folder(folder,"cases","cases"),"ctsynthetic","ctsynthetic")
    ctx=layout_design.Context(case)
    check(st.validated(cfg,case.parent)==cfg and ctx.sha==info["case_sha"]==screen["case_sha256"]
          and info["shape"]==ctx.g["shape"] and lm.digest(cfg)==entry["request_sha256"]
          and cfg["plan_sha256"]==entry["plan_sha256"] and
          hashlib.sha256(lm.source_text(cfg["plan"])).hexdigest()==entry["source_table_sha256"],
          "病例、方案或原始射束输入与筛选清单不符。")
    layout_store.require_snapshot(ctx,cfg)
    for name in ("gtv.bits","ct-material.u8"):
        check(st.sha(records.regular(case/name))==ctx.meta["hashes"][name],"靶区或材料掩膜已改变。")
    archived=Archive(_job(folder),"gpu")
    m=archived.record
    grid=m["grid"]
    check(archived.cfg==cfg and archived.case_digest==ctx.sha and m["geometry"]==ctx.g
          and m["units"]==UNITS and grid["full"] and grid["native"]
          and grid==dosegrid.describe(ctx.g,cfg["scoring"]["grid"]),
          "需要同一合成病例的全域原生剂量和相同归一化单位。")
    protocol=screen["protocol"]
    dev=archived.device
    check(all(cfg[k]==protocol[k] for k in ("packets","flight","engine","spectrum","scoring","seed"))
          and st.segment_plan(cfg)==protocol["segments"] and dev["flight"]["mode"]==cfg["flight"]
          and all(e["pool_trial"]==st.ct_acceleration(cfg) for e in archived.entries)
          and dev["photons"]==protocol["incident_photons"]==dev["beam_sampling"]["photons"]
          and st.photons_per_packet(cfg["points"])==protocol["photons_per_packet"],
          "实际光子预算、种子、分段、能谱或追踪入口不符。")
    beam_model.check_samples(cfg["plan"]["beam"],dev["beam_sampling"]["counts"],dev["photons"])
    return archived,case


def _crosscheck(root,entry,archive,measured):
    """If a prior profile report exists, check it rather than trusting its plots."""
    path=root/("analysis-"+entry["folder"])/"lattice.json"
    if not path.exists():return None
    old=st.read(records.regular(path))
    src=old["sources"]["gpu"]
    check(old["schema"]=="lattice-analysis-1" and old["doses"]==UNITS
          and src["receipt_sha256"]==archive.receipt_hash and src["packet_digest"]==archive.packet_digest
          and len(old["pairs"])==len(measured["pairs"]),"原峰谷报告与本次归档不匹配。")
    for a,b in zip(old["pairs"],measured["pairs"],strict=True):
        check(all(a[k]==b[k] for k in ("a","b","owner","direction"))
              and a["arms"]["gpu"]["pvdr"]==b["pvdr"],"原峰谷报告与原始剂量重算不符。")
    return st.sha(path)


def _common(archive):
    cfg=archive.cfg
    plan=cfg["plan"]
    return dict(case=archive.case_digest,mass_sha256=archive.hashes[study_job.MASS],
                transport_sha256=_sources(archive.root),version=archive.record["version"],
                grid=archive.record["grid"],units=archive.record["units"],photons=archive.device["photons"],
                request={k:v for k,v in cfg.items() if k not in ("seed","plan","plan_sha256")},
                layout={k:v for k,v in plan.items() if k not in ("name","id","revision","beam")},
                beam={k:plan["beam"][k] for k in ("linked","diameter_mm","fluence","spectrum","preset")})


def _summary(series):
    values=[v for v in series if v is not None]
    if not values:return dict(count=0,mean=None,low=None,high=None)
    return dict(count=len(values),mean=float(np.mean(values)),low=min(values),high=max(values))


def _ranges(runs,reference):
    check([r["seed"] for r in runs]==[r["seed"] for r in reference],"重复实验未按相同种子配对。")
    ranges={}
    for key in runs[0]["metrics"]:
        values=[r["metrics"][key] for r in runs]
        refs=[r["metrics"][key] for r in reference]
        ranges[key]=dict(value=_summary(values),delta=_summary([
            x-y if x is not None and y is not None else None for x,y in zip(values,refs,strict=True)]))
    return ranges


def compare(roots):
    check(roots,"至少提供一组完整试算。")
    accepted=set()
    common=sites=None
    arms=[dict(folder=k,name=v,id=i,runs=[]) for (k,v),i in zip(NAMES.items(),DESIGN,strict=True)]
    totals=[None]*len(arms)
    frames=[]
    seeds=[]
    maximum=0.
    for root in roots:
        root=Path(root).resolve(strict=True)
        screen=st.read(records.regular(root/"screen.json"))
        check(screen["schema"]=="lattice-beam-screen-1" and screen["selected"]==DESIGN and
              [(e["folder"],e["path"]) for e in screen["arms"]]==list(zip(NAMES,DESIGN)),
              "需要同组 24 向、三正交弧和 30 斜弧试算。")
        group=None
        layers=[]
        for i,(arm,entry) in enumerate(zip(arms,screen["arms"],strict=True)):
            archive,case=_open(root,entry,screen)
            facts=_common(archive)
            history=[(e["seed"],e["photons"],e["incident_kev"]) for e in archive.entries]
            seed=archive.cfg["seed"]
            if group is None:
                check(not accepted.intersection(x[0] for x in history),"种子或分段随机流重复，不能计为独立重复。")
                accepted.update(x[0] for x in history)
                seeds.append(seed)
                group=history
            check(group==history,"同组各方向的分段种子、光子数或入射总能量不一致。")
            if common is None:
                common=facts
                sites=Sites(archive,case)
                base=archive.cfg["plan"]
                recomputed=beam_research.screen(base,archive.record["geometry"],facts["request"]["scoring"]["grid"])
                paths={r["id"]:r for r in recomputed["paths"]}
            check(facts==common,"不同试算的程序、剂量单位、网格、质量、能谱、球位或光子预算不一致。")
            check(screen["sites"]==recomputed["sites"] and screen["paths"]==recomputed["paths"]
                  and archive.cfg["plan"]["beam"]==beam_research.apply(base["beam"],paths[arm["id"]]["path"]),
                  "方向或几何筛选记录与实际射束不符。")
            arm["geometry_prediction"]=paths[arm["id"]]["targets"]
            dose=archive.dose
            measured=sites.measurements(dose,archive.record)
            checked=_crosscheck(root,entry,archive,measured)
            arm["runs"].append(dict(seed=seed,job=archive.root.name,profile_sha256=checked,
                                    provenance=archive.provenance(),**measured))
            if totals[i] is None:totals[i]=np.zeros(len(dose),dtype="f8")
            totals[i]+=dose
            maximum=max(maximum,float(dose.max()))
            layers.append(sites.slices(dose))
            del archive,dose
        frames.append(layers)
    pooled=[]
    for arm,dose in zip(arms,totals,strict=True):
        dose/=len(seeds)
        arm["pooled"]=sites.measurements(dose)
        arm["ranges"]=_ranges(arm["runs"],arms[0]["runs"])
        pooled.append(sites.slices(dose))
    check(maximum>0,"所有试算剂量均为零。")
    report=dict(schema="lattice-direction-comparison-1",synthetic=True,units=UNITS,seeds=seeds,
                description="合成 CT 科研短测。三维剂量按独立种子等权平均后重新取样。种子极差不是置信区间。",
                geometry_note="几何预测仅表示理想圆束直射覆盖，不是剂量。",
                protocol=common,photons_per_path=common["photons"]*len(seeds),
                planes=sites.planes,color_max=maximum,arms=arms)
    return report,[pooled,*frames]


def export(roots,output):
    from beam_research_compare_report import render
    output=Path(output).resolve()
    check(not output.exists() and output.parent.is_dir() and
          all(not output.is_relative_to(Path(r).resolve()) for r in roots),
          "请使用所有试算目录以外的新输出文件夹。")
    data,frames=compare(roots)
    page=render(data,frames)
    body=st.canonical(data)
    output.mkdir()
    st.write(output/"comparison.json",body)
    st.write(output/"index.html",page.encode("utf-8"))
    return output/"index.html"


def main():
    p=argparse.ArgumentParser(description="串行读取合成剂量归档，比较三种射束方向。")
    p.add_argument("--root",type=Path,action="append",required=True,help="每个种子对应一组输入，可重复传入")
    p.add_argument("--output",type=Path,required=True,help="新建比较目录")
    args=p.parse_args()
    try:print(export(args.root,args.output))
    except (OSError,ValueError,KeyError,TypeError,zipfile.BadZipFile) as exc:p.error(str(exc))


if __name__=="__main__":main()
