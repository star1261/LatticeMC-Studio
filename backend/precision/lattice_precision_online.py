"""Adapter for explicit regional-v1 scoring requests.

A live job, a recovered checkpoint and a published archive all use the
same status transition. Only the live job caches previous rows in memory.
The authoritative history remains the ordinary immutable scoring chunks.
"""
from __future__ import annotations

from copy import copy
import hashlib
import json

import numpy as np

import lattice_analysis_archive as profiles
import lattice_precision_monitor as policy
from lattice_precision_live import LiveRSE
from lattice_precision_monitor import (SCHEMA, MAX_TAPS, MAX_METRICS, MIN_PACKETS, Monitor, is_check)
import records
import settings as st
import study_measure
from settings import check


UNAVAILABLE = dict(outside="连线超出计分范围",touching="相邻球面接触或重叠",
                   no_sample="两球表面间没有可用样本",coarse="当前网格不能分辨球间谷")


def _lines(ctx):
    return profiles.lines({"config":ctx.cfg, "grid":ctx.spec,
                           "locations":[r.meta for r in ctx.regions]})


def _support_issue(ctx):
    """Bound both trilinear stencils and padded windows before materialising them."""
    points = np.asarray(ctx.cfg["points"],dtype=float)
    pitch = np.asarray(ctx.spec["spacing_mm"],dtype=float)
    count = longest = total = required = 0
    for region in ctx.regions:
        row = region.meta
        required += int(row["role"] in ("target_union","GTV") or bool(row.get("limit")))
        if row["role"]!="site" or row["kind"]!="midpoint":
            continue
        # Same sample count as study_profiles.path. Treat out-of-grid lines
        # conservatively: those are not eligible for the joint target anyway.
        d = np.abs(points[row["a"]-1]-points[row["b"]-1])
        size = 1+2*max(1,int(np.ceil(np.max(d/pitch))))
        total += size
        longest = max(longest,size)
        count += 1
    if required+5*count>MAX_METRICS or total*8>MAX_TAPS:
        return "连线支撑或统计项超出在线精度内存限制。"
    # Fields pads extrema windows to their longest member. Cap this transient
    # separately for highly irregular lattices, before building any stencils.
    batch = max(1,min(512,1_000_000//max(8*total,1)))
    if count*longest*batch>MAX_TAPS:
        return "不规则连线长度差异超过在线精度内存限制。"
    return None


def extend_saved(ctx,keep):
    """Store only nonzero-weight stencil cells, including any gap outside a mask."""
    check(ctx.mode=="standard" and st.regional_precision(ctx.cfg),
          "连线扩展只适用于分区精度标准保存。")
    if _support_issue(ctx):
        return
    for line in _lines(ctx):
        if line.info["state"]=="full":
            keep[profiles._support(line.stencil)] = True


def _regions(ctx):
    active,indices,issues = [],[],[]
    for region in ctx.regions:
        row = region.meta
        role = row["role"]
        if role not in ("target_union","GTV") and not row.get("limit"):
            continue
        if role in ("target_union","GTV","OAR"):
            key = "organ" if role=="OAR" else "target"
            label = "并集" if role=="target_union" else str(row["owner"])
        else:
            key = row["kind"]
            if key.startswith("shell"):
                key = "shell"
            if role=="site":
                label = str(row["a"])
                if row.get("b") is not None:
                    label += "–"+str(row["b"])
            else:
                label = "靶区 "+str(row["owner"])+" 合并"
        if row["state"]!="full" or not row["grams"] or row.get("coverage",1.)<1.-1e-9:
            issues.append(f'第 {row["index"]+1} 个必需区域未完整覆盖或缺少有效体素。')
            continue
        active.append(dict(id=label,metric=key,grams=row["grams"],role=role))
        indices.append(row["index"])
    if not any(r["metric"]=="target" for r in active):
        issues.append("缺少完整的靶区剂量统计。")
    return active,np.array(indices,dtype=np.intp),issues


def _layout(ctx):
    regions,indices,issues = _regions(ctx)
    limit = _support_issue(ctx)
    if limit:
        issues.append(limit)
    paths = [] if limit else _lines(ctx)
    owners = {r.meta["owner"] for r in ctx.regions if r.meta["role"]=="site" and r.meta["kind"]=="core"}
    if not owners or owners - {p.info["owner"] for p in paths}:
        issues.append("至少一个已布球靶区没有可定义的同靶区近邻球对。")
    for line in paths:
        state = line.info["state"]
        if state!="full":
            issues.append(f'球 {line.info["a"]}–{line.info["b"]}，'+
                          UNAVAILABLE.get(state,"无法确认谷区")+"。")
    if sum(p.info["samples"] for p in paths)*8>MAX_TAPS:
        issues.append("插值支撑数量超出在线检查限制。")
    if issues:
        return indices,np.empty(0,dtype=int),dict(regions=regions,lines=[],mass=np.empty(0),
            lookup=np.empty((0,8),dtype=int),weights=np.empty((0,8)),issue=issues[0])
    cells = np.unique(np.concatenate([profiles._support(p.stencil) for p in paths]))
    selected = profiles._columns(ctx.saved,cells)
    reason = None if selected is not None else "逐批保存范围没有覆盖连线所需体素。"
    lookup,weights,lines = [],[],[]
    offset = 0
    for path in paths:
        ids,w,_,s,left,gap,right = path.stencil
        remapped = np.zeros(ids.shape,dtype="i4")
        remapped[w>0] = np.searchsorted(cells,ids[w>0])
        lookup.append(remapped)
        weights.append(w)
        # Match study_profiles.sample tie handling, including a flat valley.
        gap = gap[np.argsort(np.abs(gap-len(s)//2),kind="stable")]
        r = path.info
        lines.append(dict(id=f'{r["a"]}–{r["b"]}',owner=r["owner"],direction=r["direction"],
                          step_mm=r["step_mm"],offset=offset,samples=len(s),left=left.tolist(),
                          right=right[::-1].tolist(),gap=gap.tolist()))
        offset += len(s)
    return indices,selected,dict(regions=regions,lines=lines,mass=ctx.grams[cells],
                                 lookup=np.vstack(lookup),weights=np.vstack(weights),issue=reason)


def _legacy(ctx,signals,count):
    # Continue collecting the *unaltered* legacy 50-packet statistics after
    # they first pass. The fixed flag only suppresses the old extra-segment
    # assertion; both segmentation plans must be identical before this call.
    cfg = ctx.cfg
    check(cfg["adaptive"] is True and cfg["scoring"].get("precision")==SCHEMA and
          cfg["packets"]>=MIN_PACKETS and cfg["packets"]%100==0 and
          cfg["scoring"].get("segment_packets",100)==100 and ctx.mode in ("standard","full"),
          "在线晶格精度仅支持每段 100 包、至少 4,000 包的标准或完整保存任务。")
    shadow = copy(ctx)
    shadow.cfg = dict(cfg,adaptive=False)
    check(st.segment_plan(cfg)==st.segment_plan(shadow.cfg)==[100]*(cfg["packets"]//100),
          "新精度任务的分段计划与原统计不一致。")
    return study_measure.status(shadow,signals,count)


def _resources(m):
    """Estimate additional host memory only, excluding original CT arrays and file cache."""
    cells = len(m.grid["mass"])
    metrics = len(m.info["regions"])+5*len(m.info["lines"])
    row = len(m.arms)*m.width*8
    cap = policy.MAX_HISTORY//row if row and not m.issue else 0
    available = min(m.budget,cap)
    working = 0
    warning = None
    if available:
        if cap<m.budget:
            warning = (f"独立段历史最多保留 {cap} 段。之后若仍未达标，将继续到预算上限，"
                       "不再判定提前停止。")
        taps = m.grid["lookup"].size
        batch = max(1,min(512,1_000_000//max(taps,m.width)))
        padded = len(m.info["lines"])*max(line["samples"] for line in m.info["lines"])
        # Array growth or column stacking, index maps, RNG draws, quantile
        # workspaces and the largest padded interpolation batch, one arm at a time.
        working = (2*available*row+sum(x.nbytes for x in m.grid.values())+
                   16*min(2_000_000,available*policy.DRAWS)+32*metrics*policy.DRAWS+
                   8*batch*(3*m.width+2*taps+3*padded+3*metrics))
    return dict(supported=not bool(m.issue),reason=m.issue,warning=warning,cells=cells,
                regions=len(m.info["regions"]),lines=len(m.info["lines"]),metrics=metrics,
                max_segments=cap,history_bytes=row*m.budget,history_limit_bytes=policy.MAX_HISTORY,
                working_bytes=working)


def estimate(ctx):
    """Preflight an opt-in request. No archive, history, bootstrap or transport required."""
    check(st.regional_precision(ctx.cfg),"请先启用分区精度。")
    return _Run(ctx).resource


class _Run:
    def __init__(self,ctx):
        self.regions,self.cells,layout = _layout(ctx)
        self.arms = st.modes(ctx.cfg)
        self.monitor = Monitor(arms=self.arms,budget=ctx.cfg["packets"]//100,
                               scale=study_measure.factor(ctx.cfg),**layout)
        self.resource = _resources(self.monitor)
        self.digest = hashlib.sha256()
        self.refs = []
        self.live = None
        self.sums = [hashlib.sha256() for _ in self.arms]
        self.geometry = self._geometry()
        self.seal = self._state()

    def _geometry(self):
        h = hashlib.sha256(json.dumps(self.monitor.info,sort_keys=True,
                                      separators=(",",":"),allow_nan=False).encode())
        for a in self.monitor.grid.values():
            h.update(a)
        return h.digest()

    def _state(self):
        m = self.monitor
        h = hashlib.sha256(self.digest.digest())
        h.update(self.regions)
        if self.cells is not None:
            h.update(self.cells)
        h.update(m.totals)
        if m.previous is not None:
            h.update(np.asarray(m.previous,dtype="<f8"))
        h.update(repr((m.count,m.effective,m.streak,m.legacy,m.issue,m.budget,
                       m.arms,len(m.checks))).encode())
        for item in self.sums:
            h.update(item.digest())
        return h.digest()

    def validate_cache(self,*,deep):
        check(self._state()==self.seal,"分区精度缓存或累计值发生变化。")
        if deep:
            check(self._geometry()==self.geometry,"分区精度插值布局缓存发生变化。")
            if not self.monitor.issue:
                for a,h in enumerate(self.sums):
                    check(hashlib.sha256(self.monitor.raw[a,:self.monitor.count]).digest()==h.digest(),
                          "分区精度独立段缓存发生变化。")

    def _select(self,signals,raw,n):
        rows = np.empty((len(self.arms),2,self.monitor.width),dtype="<f8")
        for a,arm in enumerate(self.arms):
            rows[a,:,:len(self.regions)] = signals[arm][2*n:2*n+2,self.regions]
            rows[a,:,len(self.regions):] = raw[arm][:,self.cells]
        return rows

    def read(self,signals,raw,legacy):
        m = self.monitor
        n = m.count
        rows = None if m.issue else self._select(signals,raw,n)
        check(legacy["packets"]==(n+1)*100,"原有分区检查点错位。")
        m.advance(rows,legacy["streak"],legacy["remaining"])
        if not m.issue:
            self.digest.update(rows)
            for a,h in enumerate(self.sums):
                h.update(m.raw[a,n])
        self.seal = self._state()

    def regional(self):
        return dict(self.monitor.report(),resource=self.resource,warning=self.resource["warning"],
                    history_sha256=self.digest.hexdigest() if self.monitor.effective else None)


def _from_archive(ctx,signals,checks,root):
    import study_job
    # A recovered/live run may hold up to 128 MiB. Do not keep a second
    # copy during independent publication replay.
    vars(ctx).pop("_regional_run",None)
    run = _Run(ctx)
    stride = 2*ctx.saved_count*8
    files = {} if run.monitor.issue else {
        k:study_job.file(records.folder(root,k,k)/study_job.BLOCKS,stride*len(checks))
        for k in run.arms}
    for i,legacy in enumerate(checks):
        # Map exactly two rows at a time. Avoid retaining a mapping of all
        # archived observations when a support line crosses a large gap.
        rows = {} if run.monitor.issue else {
            k:np.memmap(v,mode="r",dtype="<f8",offset=i*stride,shape=(2,ctx.saved_count))
            for k,v in files.items()}
        run.read(signals,rows,legacy)
        del rows
    return run


def _from_chunks(ctx,signals,checks,work,refs,prior,run=None):
    import study_job
    check(len(refs)==len(checks) and len({r["id"] for r in refs})==len(refs),
          "在线精度分段数量或顺序错误。")
    # A live process may already have evaluated every look at publication.
    # Recheck the retained bytes, references, seed sequence and original
    # RSE afresh. Never reuse this path for an independent archive replay.
    reuse = prior is None and run is not None
    if run is None:
        vars(ctx).pop("_regional_run",None)
        run = _Run(ctx)
    if reuse:
        audit = hashlib.sha256()
    task = work.parent.parent
    base = records.folder(task,"chunks","chunks")
    for i in range(0 if reuse else run.monitor.count,len(checks)):
        ref = refs[i]
        folder = records.folder(base,ref["id"])
        check(st.read(records.regular(folder/".segment-owner"))==
              dict(owner=task.name,kind="chunks",id=folder.name),"晶格精度分段归属错误。")
        raw = {}
        needed = i<run.monitor.effective if reuse else not run.monitor.issue
        for arm in run.arms:
            path = records.regular(folder/(arm+".json"))
            check(st.sha(path)==ref["digests"][arm],"晶格精度分段摘要已改变。")
            meta = st.read(path)
            seed = 1+(ctx.cfg["seed"]-1+st.SEGMENT_STRIDE*i)%1_000_000_000
            check(meta["seed"]==seed and len(meta["inside"])==2 and
                  meta["photons"]==100*st.photons_per_packet(ctx.cfg["points"]),
                  "独立段种子或入射光子数不完整。")
            if needed:
                raw[arm] = study_job.array(folder/(arm+".f64"),(2,ctx.saved_count))
        if reuse:
            if needed:
                audit.update(run._select(signals,raw,i))
            continue
        run.read(signals,raw,checks[i])
        run.refs.append(ref)
        if prior is not None and i+1==prior["segments"]:
            check(prior.get("regional")==run.regional(),"分区精度检查点无法复现。")
    if reuse:
        check(audit.digest()==run.digest.digest(),"原始分区精度历史与实时检查点不一致。")
    ctx._regional_run = run
    return run


def status(ctx,signals,count,*,work=None,prior=None,ref=None,stored=None,root=None,digests=None):
    """Replay exactly the same decision at checkpoint, resume and publication."""
    if root is not None:
        original = _legacy(ctx,signals,count)
        run = _from_archive(ctx,signals,original["checks"],root)
    else:
        check(work is not None and ((stored is not None and prior is None and ref is None) or
              (stored is None and prior is not None and ref is not None)), "分区精度缺少分段记录。")
        refs = stored["chunks"] if stored is not None else [*prior["chunks"],ref]
        run = getattr(ctx,"_regional_run",None)
        previous = stored if stored is not None else prior
        check(len(refs)==count and len(previous["chunks"])==previous["segments"],
              "在线精度分段数量或顺序错误。")
        if (run is not None and (run.refs!=previous["chunks"] or
                                 run.monitor.count!=previous["segments"])):
            run = None
        if run is not None:
            check(previous.get("regional")==run.regional(),"前一分区精度检查点已改变。")
            run.validate_cache(deep=stored is not None or is_check(count,run.monitor.budget))
        if run is not None and prior is not None:
            if run.live is None:
                run.live = LiveRSE(ctx)
            hashes = None
            if digests is not None:
                from study_job import SIGNALS
                hashes = {k:digests[k][SIGNALS] for k in run.arms}
            original = run.live.extend(ctx,signals,count,prior,hashes)
        else:
            original = _legacy(ctx,signals,count)
            if run is not None:
                check(stored["checks"]==original["checks"],"原始逐段标准误历史无法复现。")
        run = _from_chunks(ctx,signals,original["checks"],work,refs,prior,run)
    regional = run.regional()
    check(regional["legacy_met"]==original["met"] and
          regional["legacy_remaining"]==len(original["pending"]),"原始停止判定不一致。")
    return dict(original,met=bool(run.monitor.met),regional=regional)
