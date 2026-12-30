"""Bounded support and source contract shared by the desktop and the WSL worker.

This file uses only the standard library and the request model. Ordinary jobs
never opt in implicitly. An influence session observes an unweighted full-grid
task and writes only the nonzero support entries in addition to normal output.
"""
from __future__ import annotations

import array
import hashlib
import math
import sys

import beam_model
import geometry
import settings as st
from settings import check

FORMAT="component-support-1"
LIMIT=128<<20
MAX_SLOTS=1<<25
GRID={"spacing_mm":"native"}


def sizes(cells,columns,spots):
    """Keep these physical storage bounds synchronized with src/Influence.cuh."""
    check(all(type(v) is int for v in (cells,columns,spots)) and
          1<=columns<=cells<=LIMIT and 2<=spots<=64,"体素范围或球数超出分量计分范围。")
    keys=24*spots*columns
    check(keys<=0xffffffff,"研究区域太大，无法完整表示分量索引。请减少可选分析区域。")
    slots=min(MAX_SLOTS,max(4096,1<<(2*keys-1).bit_length()))
    return dict(slots=slots,keys=keys,gpu_bytes=4*cells+12*slots+12*columns+4,
                segment_bytes=12*min(keys,slots)+24*columns,dense_bytes=8*keys)


def check_source(plan):
    balls=plan["spheres"]
    check(2<=len(balls)<=64 and plan["beam"]["mode"]=="preset" and
          len(set(beam_model.spot_weights(plan)))==1,
          "剂量分量需要 2 至 64 个等通量球和预设的 24 个方向。")


def check_request(cfg,g):
    check(g.get("kind")==geometry.KIND_NATIVE and cfg.get("scoring_grid")==GRID and
          cfg["engine"]=="gpu" and cfg["packets"]==100 and not cfg["adaptive"] and
          st.flight(cfg)=="grouped" and "plan" in cfg,
          "分量采集需要原生 CT 全域网格、固定光子数和已保存的布球方案。")
    check_source(cfg["plan"])


def signature(cfg,raw):
    return dict(schema=FORMAT,request=hashlib.sha256(st.canonical(cfg)).hexdigest(),
                support=hashlib.sha256(raw).hexdigest(),columns=len(raw)//4)


def read(owner,part,ct):
    check(sys.byteorder=="little" and ct and type(ct[0]) is dict,"分量计分需要已验证的 CT 几何。")
    g=ct[0]
    check_request(part,g)
    fp=owner/"support.u32"
    meta=owner/"influence.json"
    req=owner/"request.json"
    check(all(f.is_file() and not f.is_symlink() and f.resolve()==f for f in (fp,meta,req)) and
          meta.stat().st_size<1024 and req.stat().st_size<1<<20,"缺少分量计分的输入记录。")
    cfg=st.read(req)
    check(st.segment_config(cfg,0)==part and len(st.segment_plan(cfg))<=25 and
          set(st.segment_plan(cfg))=={100} and not cfg["adaptive"] and st.ct_acceleration(cfg)=="fast-grouped",
          "分量采集需要从已登记的首段开始。")
    size=fp.stat().st_size
    spec=sizes(math.prod(g["shape"]),size//4,len(part["points"]))
    check(size%4==0,"研究体素索引不完整。")
    raw=fp.read_bytes()
    check(len(raw)==size and meta.read_bytes()==st.canonical(signature(cfg,raw)),
          "分量计分与计划或研究区域不匹配。")
    ids=array.array("I")
    ids.frombytes(raw)
    check(ids.itemsize==4 and ids[-1]<math.prod(g["shape"]) and
          all(ids[i-1]<ids[i] for i in range(1,len(ids))),"研究索引越界或未严格递增。")
    return dict(spec,support=raw)
