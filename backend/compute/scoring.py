"""Selected grid for full-CT transport, with no second CT-sized dose grid.

Only the standard library is imported at the WSL launch boundary. One native
launch produces independent rows for consecutive 50-packet source blocks.
"""
from __future__ import annotations

import math

import dosegrid
import settings as st

check=st.check
STORAGE=("compact","standard","full")
DEFAULT_LIMITS=dict(core=.05,inner=.05,outer=.05,midpoint=.05,group=.0125,gtv=.0125)


def number(v):
    return type(v) in (int,float) and math.isfinite(v)


def validate(cfg,case):
    opts=cfg["scoring"]
    check(type(opts) is dict and "grid" in opts and set(opts)<=
          {"grid","storage","margin_mm","organs","limits","segment_packets","extra_boxes","precision"},
          "请选择计分范围、保存方式和精度要求。")
    g=case.get("geometry")
    spec=dosegrid.describe(g,opts["grid"])
    check(opts.get("storage","standard") in STORAGE,"请选择精简、标准或完整研究保存模式。")
    margin=opts.get("margin_mm",10.)
    check(number(margin) and margin>=0,"GTV 保存外扩距离应是非负的毫米数。")
    boxes=opts.get("extra_boxes",[])
    check(type(boxes) is list,"自定义保存范围格式错误。")
    for box in boxes:
        dosegrid.describe(g,dict(spacing_mm="native",bounds_rel_mm=box))
    rois=case.get("structures",{}).get("items",[])
    organs={r["name"] for r in rois if r["role"]=="OAR"}
    targets={r["name"] for r in rois if r["role"]=="GTV"} or {"GTV"}
    selected=opts.get("organs",[])
    check(type(selected) is list and all(type(k) is str and k in organs for k in selected)
          and len(selected)==len(set(selected)), "逐批保存器官与病例轮廓不符。")
    limits=opts.get("limits",{})
    check(type(limits) is dict and set(limits)<=set(DEFAULT_LIMITS)|{"targets","organs"},
          "精度项名称不正确。")
    for k,v in limits.items():
        if k in ("targets","organs"):
            check(type(v) is dict and set(v)<=(targets if k=="targets" else organs),
                  "精度项中的靶区或器官与病例不符。")
            items=v.values()
        else:
            items=[v]
        check(all(number(x) and x>0 for x in items),"相对标准误目标应为正数。")
    size=opts.get("segment_packets",100)
    check(type(size) is int and 100<=size<=st.SEGMENT_LIMIT and size%100==0,
          "每段包数应为 100 到 8000 的整百数。")
    if "precision" in opts:
        check(opts["precision"]=="regional-v1" and cfg.get("adaptive") is True,
              "晶格分区精度只适用于显式启用的提前停止任务。")
        check(size==100 and type(cfg.get("packets")) is int and
              cfg["packets"]>=4000 and cfg["packets"]%100==0,
              "晶格分区精度需要每段 100 包，至少 4,000 包，按整百包设置上限。")
        check(opts.get("storage","standard") in ("standard","full"),
              "晶格分区精度需要标准或完整保存，精简模式未记录连线体素。")
    return spec


def plan(cfg):
    """Use paired fixed-size launches. The last 50 packets never stand alone.

    For adaptive runs the two endpoints get exactly the same opportunities to
    stop. Re-evaluate every 100 packets after the 600-packet warmup.
    """
    remain=cfg["packets"]
    size=cfg["scoring"].get("segment_packets",100)
    output=[]
    while remain:
        step=min(remain,size)
        if cfg["adaptive"]:
            step=min(step,600-(cfg["packets"]-remain) if cfg["packets"]-remain<600 else 100)
        elif remain-step==50:
            step+=50 if step<st.SEGMENT_LIMIT else -50
        check(100<=step<=st.SEGMENT_LIMIT and step%50==0,"无效的逐批计分段。")
        output.append(step)
        remain-=step
    return output


def launch_bytes(spec,packets):
    return 8*(math.prod(spec["shape"])+1)*(packets//50)


def estimate(g,cfg,*,saved_cells=None):
    """Peak excludes the transport engine itself. No spacing is adjusted."""
    opts=cfg["scoring"]
    spec=dosegrid.describe(g,opts["grid"])
    n=math.prod(spec["shape"])
    native=math.prod(g["shape"])
    mode=opts.get("storage","standard")
    arms=len(st.modes(cfg))
    count=0 if mode=="compact" else n if mode=="full" or saved_cells is None else saved_cells
    check(type(count) is int and 0<=count<=n,"逐批保存体素数异常。")
    blocks=cfg["packets"]//50
    staging=launch_bytes(spec,max(plan(cfg)))
    kept=8*blocks*count*arms
    maps=(4+8*int(cfg["save_grid"]))*n*arms+8*n
    # Two rotating energy checkpoints, temporary staging and publication.
    # Chunk data stays until the final receipt is durable. Budget for the two
    # copies and the small CSVs and audit logs for every launch.
    audit=len(plan(cfg))*arms*(1_000_000+max(plan(cfg))*120)
    peak=maps+2*kept+arms*(24*n+staging+12*native+32_000_000)+2*audit+150_000_000
    return dict(cells=n,blocks=blocks,stored_cells=count,block_bytes=kept,final_map_bytes=maps,
                output_bytes=kept+maps,disk_bytes=peak,launch_bytes=staging,
                gpu_tally_bytes=staging if "gpu" in st.modes(cfg) else 0,
                analysis_bytes=max(80*n+36*native,72*native+40*n),
                upper_bound=mode=="standard" and saved_cells is None)
