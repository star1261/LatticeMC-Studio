"""Portable, sealed layout snapshot. No NumPy is required by the WSL launcher."""
from __future__ import annotations

import hashlib
import math
import re
import secrets

import beam_model
import geometry as geo
import settings as st

check=st.check
PLAN_ID=r"p[0-9a-f]{16}"
BALL_ID=r"s[0-9a-f]{16}"
KINDS=("sc","bcc","fcc","hcp","random","custom")
MAX_SPHERES=64
EPS=1.e-9


def digest(obj):
    return hashlib.sha256(st.canonical(obj)).hexdigest()


def plan_id():
    return "p"+secrets.token_hex(8)


def sphere(target,center,*,source="manual",locked=None,diameter=None,beam=None,uid=None,weight=1.):
    return dict(uid=uid or "s"+secrets.token_hex(8),target=target,center_mm=list(center),
                diameter_mm=diameter,beam_mm=beam,source=source,weight=weight,
                locked=source!="auto" if locked is None else locked)


def targets(meta):
    rows=[r for r in meta.get("structures",{}).get("items",[]) if r["role"]=="GTV"]
    return rows or [dict(index=0,name="GTV",role="GTV")]


def target_default(i):
    return dict(index=i,kind="custom",diameter_mm=10.,spacing_mode="basic",spacing_mm=26.,
                pitch_mm=[26.]*3,layer_offset_mm=[0.,0.],gap_mm=0.,
                boundary="inside",inset_mm=0.,anchor_mm=None,count=64,seed=171003529+i)


def initial(case_id,meta,case_sha,name="新方案"):
    owners=meta.get("structures",{}).get("owners",[0]*len(meta["points"]))
    return dict(schema=1,id=plan_id(),revision=0,case_id=case_id,case_sha256=case_sha,
                name=name,targets=[target_default(row["index"]) for row in targets(meta)],
                spheres=[sphere(i,p,source="import") for i,p in zip(owners,meta["points"],strict=True)],
                sampling=dict(mode="fixed",ranges_mm=[[0.,5.],[5.,7.5]],midpoint_mm=5.),
                beam=beam_model.default())


def numeric(x,low=0.,high=1.e6):
    return type(x) in (float,int) and math.isfinite(x) and low<=x<=high


def vector(v,n=3,lo=-1.e6):
    return isinstance(v,list) and len(v)==n and all(numeric(x,lo) for x in v)


def diameter(plan,ball):
    return ball["diameter_mm"] if ball["diameter_mm"] is not None else plan["targets"][ball["target"]]["diameter_mm"]


def aperture(plan,ball):
    if ball["beam_mm"] is not None:return ball["beam_mm"]
    return diameter(plan,ball) if plan["beam"]["linked"] else plan["beam"]["diameter_mm"]


def shell_ranges(plan,ball):
    opts=plan["sampling"]
    r=diameter(plan,ball)*.5
    if opts["mode"]=="scaled":
        return [(0.,r),(r,2*r),(2*r,2.5*r)]
    edges=opts["ranges_mm"] if opts["mode"]=="custom" else ((0.,5.),(5.,7.5))
    return [(0.,r)]+[(r+a,r+b) for a,b in edges]


def required_spacing(plan,a,b):
    """Use the stricter of the two targets' surface and centre constraints."""
    limits=[plan["targets"][v["target"]] for v in (a,b)]
    surface=(diameter(plan,a)+diameter(plan,b))/2+max(t["gap_mm"] for t in limits)
    return max([surface]+[t["spacing_mm"] for t in limits
                if t["spacing_mode"]=="basic" and t["kind"]!="custom"])


def validate(plan,meta,key,case_sha,*,submitted=False):
    expected={"schema","id","revision","case_id","case_sha256","name","targets","spheres","sampling","beam"}
    check(type(plan) is dict and set(plan)==expected and type(plan["schema"]) is int and plan["schema"]==1,
          "方案字段不完整或版本不兼容。")
    check(plan["case_id"]==key and plan["case_sha256"]==case_sha and
          meta.get("geometry",{}).get("kind")==geo.KIND_NATIVE,"方案和原始 CT 病例版本不同。")
    check(type(plan["id"]) is str and re.fullmatch(PLAN_ID,plan["id"]) and
          type(plan["revision"]) is int and int(submitted)<=plan["revision"]<=99999999,
          "方案编号或版本号无效。")
    name=plan["name"]
    check(isinstance(name,str) and 1<=len(name)<=80 and name==name.strip() and name.isprintable(),
          "方案名称应为 1～80 个可见字符，首尾不含空格。")
    rows=plan["targets"]
    check(isinstance(rows,list) and len(rows)==len(targets(meta)),"靶区参数数量和病例不符。")
    for i,t in enumerate(rows):
        check(type(t) is dict and set(t)==set(target_default(i)) and type(t["index"]) is int
              and t["index"]==i and t["kind"] in KINDS,"靶区或排列方式无效。")
        check(t["spacing_mode"] in ("basic","advanced") and numeric(t["spacing_mm"],1.e-6)
              and vector(t["pitch_mm"],3,1.e-6) and vector(t["layer_offset_mm"],2)
              and numeric(t["gap_mm"]) and t["boundary"] in ("inside","inset","center")
              and numeric(t["inset_mm"]) and numeric(t["diameter_mm"],1.e-6)
              and (t["anchor_mm"] is None or vector(t["anchor_mm"]))
              and type(t["count"]) is int and 1<=t["count"]<=MAX_SPHERES
              and type(t["seed"]) is int and 0<=t["seed"]<=2**32-1,
              "请检查靶区的球径、间距、边界、球数、原点或随机种子。")
    opts=plan["sampling"]
    check(type(opts) is dict and set(opts)=={"mode","ranges_mm","midpoint_mm"}
          and opts["mode"] in ("fixed","scaled","custom") and numeric(opts["midpoint_mm"],1.e-6)
          and type(opts["ranges_mm"]) is list and 1<=len(opts["ranges_mm"])<=16,
          "球壳模式、中点半径或取样范围无效。")
    end=0.
    for interval in opts["ranges_mm"]:
        check(vector(interval,2,0.) and end<=interval[0]<interval[1],
              "自定义球壳须从球面开始按距离递增排列，不能反向或重复。")
        end=interval[1]
    beam=plan["beam"]
    beam_model.validate(beam)
    balls=plan["spheres"]
    check(type(balls) is list and int(submitted)<=len(balls)<=MAX_SPHERES,
          "计算至少需要一个球，当前输运引擎最多支持 64 个球。")
    ids=set()
    for i,b in enumerate(balls,1):
        check(type(b) is dict and set(b)=={"uid","target","center_mm","diameter_mm","beam_mm","source","locked","weight"}
              and type(b["uid"]) is str and re.fullmatch(BALL_ID,b["uid"]) and b["uid"] not in ids
              and type(b["target"]) is int and 0<=b["target"]<len(rows) and vector(b["center_mm"])
              and b["source"] in ("manual","import","auto") and type(b["locked"]) is bool
              and (b["diameter_mm"] is None or numeric(b["diameter_mm"],1.e-6))
              and (b["beam_mm"] is None or numeric(b["beam_mm"],1.e-6,149.9999)),
              f"第 {i} 个球的标识、靶区、坐标、球径、束径或锁定属性无效。")
        ids.add(b["uid"])
        # The launch box has a 75 mm air gap on each side of the source.
        check(aperture(plan,b)<150.,"束半径必须小于源平面到世界盒边界的 75 mm 间隙。")
    if balls:
        check(all(beam_model.positive(b["weight"]) for b in balls),"每个球的光子权重需要是正数。")
        beam_model.spot_weights(plan)
    return plan


def check_request(cfg,meta,case_sha):
    plan=validate(cfg["plan"],meta,cfg["case_id"],case_sha,submitted=True)
    balls=plan["spheres"]
    check(cfg["spectrum"]==("custom" if plan["beam"]["spectrum"] else plan["beam"]["preset"]),"方案能谱与任务参数不一致。")
    check(cfg["layout"]=="custom" and cfg["plan_sha256"]==digest(plan)
          and cfg["points"]==[b["center_mm"] for b in balls]
          and cfg.get("point_targets")==[b["target"] for b in balls],
          "方案快照与球心顺序、靶区或摘要不一致。")
    half=meta["geometry"]["half_mm"]
    for i,b in enumerate(balls):
        check(all(-h<=x<h for x,h in zip(b["center_mm"],half)),f"球 {i+1} 不在 CT 内。")
        for j,q in enumerate(balls[:i]):
            check(math.dist(q["center_mm"],b["center_mm"])+EPS>=required_spacing(plan,b,q),
                  f"球 {j+1} 与 {i+1} 间距不足。")


def configure(cfg,plan):
    balls=plan["spheres"]
    return dict(cfg,layout="custom",spectrum="custom" if plan["beam"]["spectrum"] else plan["beam"]["preset"],case_id=plan["case_id"],phantom="case",
                points=[b["center_mm"] for b in balls],point_targets=[b["target"] for b in balls],
                plan=plan,plan_sha256=digest(plan))


def source_text(plan):
    return beam_model.source_table(plan)
