"""Shared, deterministic inputs to the Studio transport and dose readers."""
from __future__ import annotations

import csv
import hashlib
from itertools import product
import json
import math
from pathlib import Path
import re

HOME=Path(__file__).resolve().parent
VERSION="0.15.0-native"
MAX_PACKETS=1_100_000
SEGMENT_LIMIT=8_000
LARGE_TRIALS={"fixed":"packed","combined":"packed","walk":"walk","major":"major"}
RESEARCH_SESSIONS={"--session-"+m:m for m in ("history","pool","positron",*LARGE_TRIALS)}
CT_ACCELERATION={"fast":"packed","fast-walk":"walk","fast-major":"major","fast-hybrid":"hybrid","fast-grouped":"hybrid"}
RESIDENT_FLIGHTS={"walk":"fast-walk","hybrid":"fast-hybrid","grouped":"fast-grouped"}
CT_DRIVERS={"standard":"fast","woodcock":"fast-major",**RESIDENT_FLIGHTS}
CT_SEGMENT_PACKETS=100
FLIGHT_LABELS={"standard":"标准追踪","woodcock":"Woodcock","walk":"同材料加速",
               "hybrid":"综合加速","grouped":"综合加速 · 优化调度"}
CT_SESSIONS={**RESEARCH_SESSIONS,**{"--session-"+m:m for m in CT_ACCELERATION}}
# Automatic stop limits are in basis points. Research review uses fractional RSE.
REGION_BP=125
LOCAL_BP=500
REVIEW_RSE=(.01,.02,.02,.02)
SEVEN=[[-47.25,15.75,9.5],[-25.5,-23.75,16.25],[-14.375,9.125,-22.375],
       [2.75,24.25,16.875],[6.,-10.375,-8.25],[28.25,12.75,-12.125],[34.5,-20.25,20.75]]
CUBE=[list(p) for p in product((-40.,0.,40.),repeat=3)]
PRESETS=dict(seven=SEVEN,cube=CUBE)
BASE=dict(phantom="water",layout="seven",points=SEVEN,spectrum="6mv",engine="gpu",
          packets=200,seed=171003529,threads=16,save_grid=False,adaptive=False)
DOSE_FACTOR=160217.6634
SPECTRA={"6mv":"f007bb93a0fae4b283c1d92fc2c7255648ab232f2af2658db861342025c27217",
         "6fff":"b9f6bb6f7b1ee10b657a9f91dcafc9c22b270190f658a0ded0e0c6a78d4a5cb9"}
CASE_ID=r"ct[a-z0-9]{2,32}"
RUN_ID=r"[0-9]{8}-[0-9]{6}-[a-f0-9]{8}"
SPECTRUM={"6mv":"常规光子谱 · 6 MV","6fff":"无均整器光子谱 · 6 MV","mono":"单能光子 · 6 MeV"}


def check(ok,message):
    if not ok:raise ValueError(message)


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for data in iter(lambda:f.read(1048576),b""):h.update(data)
    return h.hexdigest()


def canonical(data):
    return (json.dumps(data,sort_keys=True,indent=2,ensure_ascii=False,allow_nan=False)+"\n").encode("utf-8")


def read(path):
    return json.loads(path.read_bytes())


def write(path,body):
    if not isinstance(body,bytes):body=canonical(body)
    with path.open("xb") as fp:fp.write(body)


def seed2(s):
    # Bijective for the allowed seed range, and distinct from the first seed.
    return s+178708954


def photons_per_packet(points):
    return 24*len(points)*math.ceil(400/len(points))


def is_long(cfg):
    return "scoring" in cfg or cfg.get("long_run") is True or cfg["packets"]>SEGMENT_LIMIT


def segment_plan(cfg):
    """Fixed independent launches. Keep every 50-packet scoring batch intact."""
    remaining=cfg["packets"]
    check(type(remaining) is int and 100<=remaining<=MAX_PACKETS and remaining%50==0 and
          (not cfg["adaptive"] or remaining>=700 and remaining%100==0),"累计包数无效。")
    if "scoring" in cfg:
        import scoring
        return scoring.plan(cfg)
    if cfg["adaptive"]:
        plan=[600,100]
        remaining-=700
        size=200
    else:
        plan=[]
        # Provide an early checkpoint and a timing sample even on shorter jobs.
        size=min(1000,max(100,remaining//100*50))
    while remaining:
        n=min(remaining,size)
        if remaining-n==50:
            if n<SEGMENT_LIMIT:n+=50
            else:n-=50
        plan.append(n)
        remaining-=n
        size=min(SEGMENT_LIMIT,2*size)
    return plan


SEGMENT_STRIDE=618033989


def segment_config(cfg,index):
    plan=segment_plan(cfg)
    check(type(index) is int and 0<=index<len(plan),"计算段编号无效。")
    # Coprime stride on the accepted source seed range, distinct within a task.
    seed=1+(cfg["seed"]-1+SEGMENT_STRIDE*index)%1_000_000_000
    part=dict(cfg,seed=seed,packets=plan[index],adaptive=False,save_grid=True)
    part.pop("long_run",None)
    if "scoring" in part:
        part["scoring_grid"]=part.pop("scoring")["grid"]
    return part


def flight(cfg,arm="gpu"):
    if arm=="cpu":
        return "geant4"
    return cfg.get("flight","standard")


def session_flight(mode):
    for requested,driver in CT_DRIVERS.items():
        if mode==driver:
            return requested
    return "woodcock" if mode=="major" else "standard"


def flight_capabilities():
    """UI metadata only. Never add driver names to a plan or a saved request."""
    return dict(labels=FLIGHT_LABELS.copy(),fixed_gpu=list(RESIDENT_FLIGHTS),
                segment_packets=CT_SEGMENT_PACKETS)


def regional_precision(cfg):
    """An explicit request only. Old adaptive plans use their original rule."""
    opts=cfg.get("scoring")
    return (cfg.get("adaptive") is True and type(opts) is dict
            and opts.get("precision")=="regional-v1")


def regional_check(n,budget):
    """Segment already in flight, one-based. Shared with the NumPy-free worker."""
    return 20<=n<=budget and (n==budget or (n-20)%10==0)


def _resident_ct(cfg,segment=False):
    if cfg.get("phantom")!="case" or cfg.get("engine")!="gpu":
        return False
    if cfg.get("adaptive") is not False and (segment or not regional_precision(cfg)):
        return False
    if segment:
        return "scoring_grid" in cfg and cfg.get("packets") in (100,150)
    # The default planner appends a trailing 50 to the last 100. Respect an
    # explicit larger segment size even if the current run is short.
    scoring=cfg.get("scoring")
    if type(scoring) is not dict:return False
    size=scoring.get("segment_packets",CT_SEGMENT_PACKETS)
    return type(size) is int and size==CT_SEGMENT_PACKETS


def validate_flight(cfg,requested,*,segment=False):
    """Check the requested method before freezing a design or launching a job."""
    check(type(requested) is str and requested in CT_DRIVERS,"未知的 GPU 光子追踪方式。")
    if requested=="standard":return
    if requested=="woodcock":
        check(cfg.get("phantom")=="case" and cfg.get("engine") in ("gpu","pair"),
              "Woodcock 仅支持人体 CT 的 GPU 或双端对照任务。")
    else:
        check(_resident_ct(cfg,segment),
              f"{FLIGHT_LABELS[requested]}需要原生 CT、独立计分、固定光子数或晶格分区精度的单 GPU 任务和默认分段（{CT_SEGMENT_PACKETS} 包）。")


def ct_acceleration(cfg):
    """Only select a pooled driver for compatible 100/150-packet CT segments."""
    return CT_DRIVERS.get(flight(cfg)) if _resident_ct(cfg) else None


def modes(cfg):
    return ("gpu","cpu") if cfg["engine"]=="pair" else (cfg["engine"],)


def example(directory,case):
    import structures
    meta=read(directory/case/"case.json")
    cfg={**BASE,"phantom":"case","layout":"custom","case_id":case,"points":meta["points"]}
    owners=structures.point_groups(meta.get("structures"))
    if owners is not None:
        cfg["point_targets"]=owners
    return cfg


def validated(cfg,cases,*,segment=False):
    check(type(cfg) is dict,"请求内容有误。")
    clinical=cfg.get("phantom")=="case"
    extra={"long_run"} if cfg.get("long_run") is True else set()
    planned="plan" in cfg
    if planned:
        check(clinical and "plan_sha256" in cfg and ("scoring" in cfg or "scoring_grid" in cfg),
              "保存的布球方案需要原生 CT 和独立计分。")
        extra.update(("plan","plan_sha256"))
    if "point_targets" in cfg:
        check(clinical and type(cfg["point_targets"]) is list and
              all(type(i) is int and i >= 0 for i in cfg["point_targets"]),"球心靶区归属无效。")
        extra.add("point_targets")
    if "scoring" in cfg:
        check(clinical and "dose_grid" not in cfg and not segment,
              "单独计分需要原生 CT，不能同时请求第二份全域剂量。")
        extra.add("scoring")
    if "scoring_grid" in cfg:
        check(segment and clinical and "dose_grid" not in cfg and "scoring" not in cfg
              and cfg.get("save_grid") is True and cfg.get("adaptive") is False and "long_run" not in cfg,
              "计分分段必须由工作台创建。")
        extra.add("scoring_grid")
    if "dose_grid" in cfg:
        check(clinical, "独立剂量网格需要原生 CT 病例。")
        extra.add("dose_grid")
    if "flight" in cfg:
        # Standard has always been encoded by omission in signed requests.
        check(cfg["flight"]!="standard","标准追踪请沿用缺省的请求格式。")
        validate_flight(cfg,cfg["flight"],segment=segment)
        extra.add("flight")
    check(set(cfg)==set(BASE)|({"case_id"} if clinical else set())|extra,"输入选项不全或存在未知选项。")
    check(cfg["engine"] in ("gpu","cpu","pair") and cfg["layout"] in ("seven","cube","custom")
          and cfg["phantom"] in ("case","water","layers") and (cfg["spectrum"] in tuple(SPECTRUM) or planned and cfg["spectrum"]=="custom"),
          "模拟对象、引擎、布点或能谱超出范围。")
    check(all(type(cfg[x]) is bool for x in ["save_grid","adaptive"]) and
          all(type(cfg[x]) is int for x in ["threads","seed","packets"]),"参数类型不正确。")
    packets=cfg["packets"]
    check(1<=cfg["threads"]<=16 and 1<=cfg["seed"]<=10**9,"线程数或随机种子超出范围。")
    check(100<=packets<=MAX_PACKETS and packets%50==0 and (not cfg["adaptive"] or
          (packets>=700 and packets%100==0)),"固定包数为 100 至 110 万的 50 倍数，按精度时至少 700 包且为 100 的倍数。")
    pts=cfg["points"]
    check(type(pts) is list and (1 if planned else 2)<=len(pts)<=64 and all(type(p) is list and len(p)==3 and
          all(type(x) in (int,float) and math.isfinite(x) for x in p) for p in pts),
          "方案应有 1 至 64 个球心，坐标应为有限数。" if planned else
          "晶格应有 2 至 64 个球心，坐标应为有限数。")
    check(planned or all(math.dist(p,q)>=25.9-1.e-12 for i,p in enumerate(pts) for q in pts[:i]),
          "任意两个球心至少相距 25.9 毫米。")
    if clinical:
        key=cfg["case_id"]
        check(isinstance(key,str) and re.fullmatch(CASE_ID,key) and cfg["layout"]=="custom",
              "病例没有绑定晶格。")
        folder=cases/key
        check(not folder.is_symlink() and folder.is_dir() and folder.resolve().parent==cases.resolve()
              and not (folder/"case.json").is_symlink(),"找不到已核对的病例。")
        case=read(folder/"case.json")
        import structures
        if planned:
            import layout_model
            layout_model.check_request(cfg,case,sha(folder/"case.json"))
        else:
            owners=structures.point_groups(case.get("structures"))
            check(cfg.get("point_targets")==owners and (owners is None or len(owners)==len(pts)),
                  "球心所属靶区和病例记录不一致。")
            check(pts==case["points"],"病例与晶格坐标不一致，已阻止计算。")
        if "scoring" in cfg:
            import scoring
            scoring.validate(cfg,case)
        if "scoring_grid" in cfg:
            import dosegrid
            dosegrid.describe(case.get("geometry"),cfg["scoring_grid"])
        if "dose_grid" in cfg:
            import dosegrid
            dosegrid.describe(case.get("geometry"),cfg["dose_grid"])
        if "geometry" in case:
            half=case["geometry"].get("half_mm")
            check(isinstance(half,list) and len(half)==3 and
                  all(type(v) in (int,float) and math.isfinite(v) and v>0 for v in half),
                  "病例几何数据不完整。")
            check(planned or all(abs(x)<=half[a]-12.5+1e-9 for p in pts for a,x in enumerate(p)),
                  "球心距 CT 网格边界不足 12.5 毫米。")
        else:
            check(all(-130<=x<=130 for p in pts for x in p),
                  "晶格球心坐标范围为正负 130 毫米。")
    elif cfg["layout"] in PRESETS:
        check(pts==PRESETS[cfg["layout"]],"预设名称与球心坐标不一致。")
    else:
        check(all(-130<=x<=130 for p in pts for x in p),
              "晶格球心坐标范围为正负 130 毫米。")
    return {**cfg,**({"long_run":True} if is_long(cfg) else {}),"points":[[float(z) for z in p] for p in pts]}


def targets_text(owners):
    return "".join(str(n)+"\n" for n in owners).encode("ascii")


def centers_text(pts):
    return "".join(" ".join(format(x,".17g") for x in p)+"\n" for p in pts).encode("ascii")


def incident_spectrum(cfg):
    if cfg["spectrum"]=="custom":
        import beam_model
        return beam_model.spectrum_bytes(cfg["plan"])
    return spectrum_bytes(cfg["spectrum"])


def spectrum_bytes(key):
    path=HOME/"resources"/(key+".csv")
    v=path.read_bytes()
    check(hashlib.sha256(v).hexdigest()==SPECTRA[key],"能谱表已改变。")
    return v


def neighbors(points):
    nearest=[min(math.dist(a,b) for j,b in enumerate(points) if i!=j) for i,a in enumerate(points)]
    pairs=[]
    for i,a in enumerate(points):
        for j in range(i+1,len(points)):
            d=math.dist(a,points[j])
            if d<=max(nearest[i],nearest[j])+1.e-9:
                pairs.append((i,j,d<=min(nearest[i],nearest[j])+1.e-9))
    return pairs


def columns(p):
    with p.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
