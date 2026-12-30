"""Restartable, bounded-space orchestration of independent native jobs.

Only HEAD commits a segment. A stopped launch or half-written new grid
cannot increment the photon count. Each native invocation gets a unique
directory, including when retrying a segment with the same source seed.
"""
from __future__ import annotations

import contextlib
import hashlib
import json
import os
import re
import secrets
import shutil
import time

import geometry as geo
import longmeasure
import measure
import records
import settings as st
from settings import check, read, sha

HEAD="checkpoint-head.json"
OWNER=".segment-owner"
FIELDS=("packets","photons","core","mid","ratio","region_rse","worst_rse")


class Paused(Exception):
    pass


def space(path,cfg,cases=None,ctx=None,committed=0):
    if cases is None:
        cases=path.parent.parent/"cases"
    if cfg["phantom"]=="case":
        g=geo.from_case(cases/cfg["case_id"])
    else:
        g=geo.make_legacy(1,[300,300,300])
    if "scoring" in cfg:
        import dosegrid,scoring
        cost=ctx.cost if ctx else scoring.estimate(g,cfg)
        if ctx is None:
            dosegrid.verify_capacity(cost["analysis_bytes"],dosegrid.available_memory(),"网格分析内存")
        free=shutil.disk_usage(path).free
        if cost["upper_bound"] and cost["disk_bytes"]>free:
            from study_regions import Context
            cost=Context(cases,cfg).cost
        already=8*(committed//50)*cost["stored_cells"]*len(st.modes(cfg))
        dosegrid.verify_capacity(cost["disk_bytes"]-already,free,"逐批计分磁盘空间")
        return
    voxels=geo.count(g)
    # Peak: previous+new checkpoint energy grids, one segment energy grid, the
    # per-arm dose map, ledgers and report.  Old 300 mm cube keeps ~1.2 GB/arm.
    budget=len(st.modes(cfg))*(4*voxels*8+voxels*4+64_000_000)+500_000_000
    if voxels>=300**3:
        budget=max(budget,1_200_000_000*len(st.modes(cfg))+500_000_000)
    if "dose_grid" in cfg:
        import dosegrid
        spec=dosegrid.describe(g,cfg["dose_grid"])
        cost=dosegrid.estimate(g,spec,len(st.modes(cfg)))
        dosegrid.verify_capacity(cost["host_peak_bytes"],dosegrid.available_memory(),"独立计分内存")
        # Current segment (energy, dose and masses), last and next energy
        # checkpoints. Publication uses only one checkpoint plus the result.
        budget+=cost["disk_bytes"]+2*cost["energy_bytes"]*len(st.modes(cfg))
    check(shutil.disk_usage(path).free>=budget,
          f"累计任务需要约 {budget/10**9:.1f} GB 可用空间，腾出空间后可继续。")


def _atomic(path,value):
    temp=path.with_name("head-"+secrets.token_hex(6)+".tmp")
    with temp.open("xb") as f:
        f.write(st.canonical(value))
        f.flush()
        os.fsync(f.fileno())
    temp.replace(path)


def _directory(path,name):
    (path/name).mkdir(exist_ok=True)
    return records.folder(path,name,re.escape(name))


def _fresh(path,kind):
    folder=_directory(path,kind)/records.identifier()
    folder.mkdir()
    st.write(folder/OWNER,dict(owner=path.name,kind=kind,id=folder.name))
    return folder


def _drop(path,kind,folder):
    """Delete only our transient outputs after a newer durable commit."""
    base=records.folder(path,kind,re.escape(kind))
    checked=records.folder(base,folder.name)
    check(checked.resolve()==folder.resolve() and
          read(records.regular(checked/OWNER))==dict(owner=path.name,kind=kind,id=folder.name),
          "临时目录归属不明，保留在本机。")
    shutil.rmtree(checked)


def _prune(path,current=None,*,completed=False,in_flight=None):
    # Reclaim abandoned scratch space only after a new driver has returned
    # under the WSL exclusive lock, or after a verified final result.
    kinds=("staging","checkpoints","publishing")
    for kind in kinds+(("chunks",) if completed else ()):
        if not (path/kind).is_dir():continue
        parent=records.folder(path,kind,kind)
        for folder in parent.iterdir():
            if folder!=current and folder!=in_flight and re.fullmatch(st.RUN_ID,folder.name):
                with contextlib.suppress(OSError,ValueError):
                    _drop(path,kind,folder)
        with contextlib.suppress(OSError):
            parent.rmdir()


def completed(path):
    """The caller already persisted job.json with a verified final receipt."""
    _prune(path,completed=True)
    (path/HEAD).unlink(missing_ok=True)


class _SessionCase:
    """One fully verified native case for the lifetime of one resident job.

    Keep only the validated input manifest. A checkpoint must read and hash
    every input again, including original HU, every ROI and the plan. Given
    identical inputs, rebuilding the same density bins and unpacking masks
    cannot change the result. No state is trusted across a resume or publish.
    """
    bound=None

    def verify(self,cases,cfg,version):
        import anatomy, calibration, structures
        case=records.folder(cases,cfg["case_id"],st.CASE_ID)
        raw=records.regular(case/"case.json").read_bytes()
        digest=hashlib.sha256(raw).hexdigest()
        check(digest==version["case_digest"],"累计任务的病例已改变。")
        identity=(case,digest,st.canonical(cfg),version["input_digest"])
        result=self.bound
        if self.bound is not None:
            key,files=self.bound
            check(key==identity,"常驻任务的病例或计算方案已改变。")
            for source,expected in files:
                check(sha(records.regular(source))==expected,"常驻计算期间影像、材料或轮廓发生变化。")
        else:
            # Trust only a manifest that passed the complete existing
            # semantic checks, including layout, masks and CT calibration.
            check(measure.checked_case(cases,cfg)==case,"病例路径已改变。")
            summary=json.loads(raw)
            if summary.get("schema")==2 and summary["geometry"]["kind"]==geo.KIND_NATIVE:
                files=[(case/k,summary["hashes"][k]) for k in anatomy.FILES]
                model=summary.get("calibration")
                if model is not None:
                    files.extend((case/k,model["hashes"][k]) for k in calibration.FILES)
                files.extend((structures.path(case,item["index"]),item["sha256"])
                             for item in (summary.get("structures") or {}).get("items",()))
                result=identity,tuple(files)
        check(sha(records.regular(case/"case.json"))==digest,"核验期间病例摘要发生变化。")
        self.bound=result


def inputs(path,cases,cfg,*,session_case=None,experiment=None):
    request=records.regular(path/"request.json")
    version=read(records.regular(path/"version.json"))
    check(isinstance(version,dict) and version.get("version")==st.VERSION
          and isinstance(version.get("components"),dict) and "python" in version and "data_order" in version,
          "任务版本不同或计算凭据不完整。请用原版本和完整的原始记录续算。")
    check(st.is_long(cfg) and version["input_digest"]==sha(request) and cfg==st.validated(read(request),cases),
          "原始输入已变更，无法续算。")
    import research_trace
    engine=research_trace.compute_version(version)
    current=records.provenance(compute_only=True)
    check(engine==research_trace.compute_version(current),
          "累计计算程序已改变，无法混合不同版本的结果。旧进度已保留，请使用原版本续算，或载入参数重新计算。")
    if experiment is not None:
        check(engine==experiment.get("engine_sha256")==research_trace.compute_version(experiment["version"]),
              "任务与批量实验登记的计算版本不一致。请使用原版本及原始任务记录续算。")
    if cfg["phantom"]=="case":
        if session_case is not None:
            return session_case.verify(cases,cfg,version)
        case=measure.checked_case(cases,cfg)
        check(version["case_digest"]==sha(case/"case.json"),"累计任务的病例已改变。")


def _decision(status):
    if "streak" not in status:
        return None
    if "checks" in status:
        # Reuse the verified multi-region decision, including unavailable
        # values. A rounded maximum RSE alone cannot determine this.
        last=status["checks"][-1]
        check(last["streak"]==status["streak"] and last["remaining"]==len(status["pending"]),
              "检查点与最后一次精度判定不一致。")
        result=dict(streak=last["streak"],remaining=last["remaining"],limits=status.get("live_limits",{}))
        if "regional" in status:
            result["regional"]={k:v for k,v in status["regional"].items()
                                if k not in ("checks","summary","history_sha256")}
        return result
    return dict(streak=status["streak"],remaining=None,
                limits=dict(region_rse=st.REGION_BP/10000,worst_rse=st.LOCAL_BP/10000))


def _load(path,cfg,*,environment=None):
    if not os.path.lexists(path/HEAD):
        return None,dict(trend=[],seconds=[],compute=[],overhead=[])
    head=read(records.regular(path/HEAD))
    folder=records.folder(records.folder(path,"checkpoints","checkpoints"),head["id"])
    meta=records.regular(folder/"checkpoint.json")
    check(sha(meta)==head["digest"],"累计检查点摘要不一致。")
    status=read(meta)
    n=status["segments"]
    plan=st.segment_plan(cfg)
    check(1<=n<=len(plan) and len(head["trend"])==len(head["seconds"])==n and
          len(head["compute"])==len(head["overhead"])==n and
          head["trend"][-1]=={k:status[k] for k in FIELDS} and
          sum(plan[:n])==status["packets"] and
          status["photons"]==status["packets"]*st.photons_per_packet(cfg["points"]),
          "已记录的光子数或计算段不完整。")
    # A completed transport can retry publication without launching another
    # segment. History browsing has no device requirement either.
    if (environment is not None and st.flight(cfg)=="grouped" and n<len(plan)
            and not (cfg["adaptive"] and status.get("met"))):
        import study_job
        study_job.check_resume_device(folder,status,cfg,environment)
    return folder,dict(head,decision=_decision(status))


def _live(cfg,head,*,resident_start=None):
    plan=st.segment_plan(cfg)
    series=head["trend"]
    n=len(series)
    packets=sum(plan[:n])
    eta=None
    if n:
        # Estimate transport per packet and setup/verification per segment.
        # First-time compilation must not count again on every future launch.
        start=max(n-4,0)
        rate=sum(head["compute"][start:])/(packets-sum(plan[:start]))
        overhead=sum(head["overhead"][start:])/(n-start)
        eta=round(rate*(cfg["packets"]-packets)+overhead*(len(plan)-n))
    if resident_start is not None:
        # First use includes geometry construction. Overlapped GPU time and
        # validation must be priced once, from actual commit intervals.
        start=max(n-4,resident_start+1)
        eta=(round(sum(head["seconds"][start:])*(cfg["packets"]-packets)/sum(plan[start:n]))
             if n>start else None)
    # Display observed throughput only. Include validation and writing, but
    # never average in a previous resident session after resuming.
    first=max(n-4,0 if resident_start is None else resident_start)
    if resident_start is not None and n>resident_start+1:
        first=max(first,resident_start+1)
    duration=sum(head["seconds"][first:n])
    speed=sum(plan[first:n])*st.photons_per_packet(cfg["points"])/duration if duration>0 else None
    return dict(packets=packets,photons=packets*st.photons_per_packet(cfg["points"]),
                segments=n,total_segments=len(plan),trend=series,eta_s=eta,pausing=False,
                photons_per_s=speed,
                decision=head.get("decision"))


def restore_live(path,cfg,*,environment=None):
    _,head=_load(path,cfg,environment=environment)
    live=_live(cfg,head)
    live["eta_s"]=None
    return live


def _commit(path,work,status,head,started,marks):
    # Flush data before publishing the new checkpoint pointer. Do not
    # discard the previous generation until after the pointer is durable.
    for arm in ("gpu","cpu"):
        if (work/arm).is_dir():
            for file in (work/arm).iterdir():
                with records.regular(file).open("r+b") as f:
                    os.fsync(f.fileno())
    with (work/"checkpoint.json").open("r+b") as f:
        os.fsync(f.fileno())
    elapsed=time.monotonic()-started
    setup=marks.get(20,0)-marks.get(16,0) if 20 in marks and 16 in marks else 0
    compute=marks[75]-marks[23] if 75 in marks and 23 in marks else elapsed
    new=dict(id=work.name,digest=sha(work/"checkpoint.json"),
             trend=[*head["trend"],{k:status[k] for k in FIELDS}],
             seconds=[*head["seconds"],round(elapsed,3)],
             compute=[*head["compute"],round(compute,3)],
             overhead=[*head["overhead"],round(max(0,elapsed-setup-compute),3)])
    decision=_decision(status)
    _atomic(path/HEAD,new)
    return dict(new,decision=decision)


def _publish(path,cases,cfg,work,progress,ctx=None):
    if (path/records.RECEIPT).exists():
        return records.detail(records.verify(path,cases))
    # Same basename so the final receipt contains the correct run ID.
    temp=_fresh(path,"publishing")/path.name
    temp.mkdir()
    for name in ("request.json","version.json"):
        shutil.copyfile(records.regular(path/name),temp/name)
    if os.path.lexists(path/"experiment.json"):
        shutil.copyfile(records.regular(path/"experiment.json"),temp/"experiment.json")
    if ctx is not None:
        import study_job
        measurement=study_job.finish(temp,cases,cfg,work,ctx)
    else:
        measurement=longmeasure.finish(temp,cases,cfg,work)
    progress(90,"复算累计剂量、逐批误差和局部读数，正在生成切片报告。")
    detail=records.finalize(temp,cases,measurement,compact=True)
    inputs(path,cases,cfg)
    # A restart halfway through publishing may see a strict subset of the
    # same outputs. Never overwrite an unrelated or altered file.
    receipt=read(temp/records.RECEIPT)
    for key,digest in receipt["files"].items():
        src=temp/key
        dst=path/key
        if src.parent!=temp:
            _directory(path,src.parent.name)
        if os.path.lexists(dst):
            check(sha(records.regular(dst))==digest,"已有结果与本次输出不符，已保留两个版本。")
        else:
            src.rename(dst)
    progress(98,"保存累计任务的校验记录。")
    (temp/records.RECEIPT).rename(path/records.RECEIPT)
    return detail


def execute(path,cases,cfg,launch,progress,update):
    # Older adaptive requests and paired runs retain their original isolation.
    # Only regional-v1 has a stop schedule shared by both ends of the pipe.
    session=getattr(launch,"__dict__",{}).get("ct_session")
    mode=st.CT_SESSIONS.get(getattr(session,"driver_mode",None))
    flight=st.session_flight(mode)
    required=st.RESIDENT_FLIGHTS.get(st.flight(cfg))
    check(not required or mode==required,"此加速模式需要使用对应的常驻计算入口。")
    if (session and "scoring" in cfg and cfg["engine"]=="gpu"
            and (not cfg["adaptive"] or (st.regional_precision(cfg) and mode in st.CT_ACCELERATION))
            and st.flight(cfg)==flight and (mode in st.CT_ACCELERATION or len(st.segment_plan(cfg))>1)):
        with session() as submit:
            return _execute(path,cases,cfg,submit,progress,update,resident=True)
    return _execute(path,cases,cfg,launch,progress,update)


def _can_queue(path,ctx,g):
    # One host snapshot is shared by the writer and the next device run.
    # Budget only the *additional* host copies of material/mask inputs.
    # The ordinary analysis preflight still runs at job start.
    import dosegrid
    cells=geo.count(g)
    extra=ctx.cost["launch_bytes"]+16*cells+64_000_000
    available=dosegrid.available_memory()
    return (shutil.disk_usage(path).free>=ctx.cost["disk_bytes"]+extra and
            (available is None or available>=max(512<<20,4*cells+64_000_000)))


def _execute(path,cases,cfg,launch,progress,update,*,resident=False):
    """Run through pause, precision stop or limit. UI callbacks hold no I/O lock."""
    session_case=_SessionCase() if resident and st.flight(cfg)=="grouped" else None
    inputs(path,cases,cfg,session_case=session_case)
    work,head=_load(path,cfg,environment=getattr(launch,"environment",None) if resident else None)
    ctx=None
    if "scoring" in cfg:
        import dosegrid,scoring,study_regions,study_job
        g=geo.from_case(cases/cfg["case_id"])
        dosegrid.verify_capacity(scoring.estimate(g,cfg)["analysis_bytes"],
                                 dosegrid.available_memory(),"网格分析内存")
        ctx=study_regions.Context(cases,cfg)
        if st.regional_precision(cfg):
            import lattice_precision_online
            plan_cost=lattice_precision_online.estimate(ctx)
            dosegrid.verify_capacity(ctx.cost["analysis_bytes"]+plan_cost["working_bytes"],
                                     dosegrid.available_memory(),"晶格峰谷与计分分析内存")
            if text:=plan_cost["reason"] or plan_cost["warning"]:
                progress(0,text)
        status=study_job.verify_checkpoint(work,ctx) if work else {}
        trial=st.CT_SESSIONS.get(
            getattr(launch,"driver_mode",None)) if resident else None
        if trial in st.CT_ACCELERATION:
            check(trial==st.ct_acceleration(cfg),"CT 加速模式与原始任务不符。")
        if work:
            check(status.get("pool_trial")==trial,"检查点与本次调度模式不同，不能混用随机流。")
    else:
        status=longmeasure.verify_checkpoint(work,cases,cfg) if work else {}
    plan=st.segment_plan(cfg)
    resident_start=len(head["trend"]) if resident else None
    photons=cfg["packets"]*st.photons_per_packet(cfg["points"])
    live=_live(cfg,head,resident_start=resident_start)
    update(live)
    pending=None
    def prepare(i):
        folder=_fresh(path,"staging")
        st.write(folder/"request.json",st.segment_config(cfg,i))
        return folder

    def transport(i,folder,marks):
        def report(value,text):
            marks[value]=time.monotonic()
            done=live["packets"]
            pct=int(76*done/cfg["packets"])
            prefix=(f"GPU 连续计算 · 已核验 {live['photons']:,} / {photons:,} 个光子。" if resident else
                    f"第 {i+1}/{len(plan)} 段，{plan[i]:,} 包。")
            progress(pct,prefix+text)
        report(0,"正在核对输入。")
        if resident:
            launch(folder,report,pending)
        else:
            launch(folder,report)

    while live["segments"]<len(plan) and not (cfg["adaptive"] and status.get("met")):
        index=live["segments"]
        if (path/"pause.request").exists():raise Paused()
        started=time.monotonic()
        part=st.segment_config(cfg,index)
        if pending is None:space(path,cfg,cases,ctx,live["packets"])
        segment,marks=pending or prepare(index),{}
        pending=None
        # The driver can launch a queued field before this checkpoint is
        # published. At a possible stop wait for the verified joint decision.
        can_stop=st.regional_precision(cfg) and st.regional_check(index+1,len(plan))
        if (resident and not can_stop and index+1<len(plan) and not (path/"pause.request").exists()
                and _can_queue(path,ctx,g)):
            pending=prepare(index+1)
        transport(index,segment,marks)
        inputs(path,cases,cfg,session_case=session_case)
        progress(int(76*live["packets"]/cfg["packets"]),"核对剂量、材料和取样记录。")
        new=_fresh(path,"checkpoints")
        if ctx is not None:
            status=study_job.add(new,ctx,segment,work,pool_trial=trial)
        else:
            result=measure.evaluate(segment,cases,part)
            status=longmeasure.add(new,cases,cfg,segment,result,work)
        head=_commit(path,new,status,head,started,marks)
        work=new
        live=_live(cfg,head,resident_start=resident_start)
        update(live)
        _prune(path,work,in_flight=pending)
    # Close the native context before publishing a successful receipt.
    if resident:
        launch.finish()
    progress(78,"累计计算结束，核对检查点和全部批次。")
    return _publish(path,cases,cfg,work,progress,ctx)
