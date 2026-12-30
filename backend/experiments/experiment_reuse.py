"""Read-only references to existing work. Never clone archives or transfer ownership."""
from __future__ import annotations
import os
import re
import records
import research_trace as trace
import settings as st

check=st.check


def _identity(cfg):
    # Exact canonical input including seeds, source, plan revision, geometry,
    # scoring bounds/storage, transport and adaptive stopping conditions.
    return trace.digest(cfg)


def find(app,configs,version):
    """Index only matching jobs. Execution performs a full replay before reuse."""
    import experiment_plan as plan
    engine=trace.compute_version(version)
    found={}
    def add(key,job,batch,receipt):
        previous=found.get(key)
        if previous is None or (receipt and not previous["receipt"]):
            found[key]=dict(job=job,owner=batch,receipt=receipt,engine=engine)

    if os.path.lexists(app.root/"experiments"):
        for folder in sorted(plan.base(app).iterdir(),reverse=True):
            if not re.fullmatch(st.RUN_ID,folder.name):continue
            try:
                design,state=plan.read(app,folder.name)
                if trace.compute_version(design["version"])!=engine:continue
            except (OSError,KeyError,TypeError,ValueError,IndexError,OverflowError):
                # Damaged unrelated experiments remain visible in the queue,
                # but aren't a source of data or a blocker for other work.
                continue
            for row in design["tasks"]:
                key=row["digest"]
                if key not in configs or "reuse" in row:continue
                cfg=plan.cfg_for(design,row)
                check(cfg==configs[key],"实验输入摘要冲突。")
                job=row["job"]
                receipt=state["done"].get(job)
                if not receipt and state["state"]=="complete":
                    raise ValueError("旧实验完成状态与任务凭据不一致。")
                if receipt or state["state"] in ("running","ready","paused","error"):
                    add(key,job,design["id"],receipt)

    # _begin removes a running job from history and _terminal moves it
    # back. Snapshot both under the same lock, then do file I/O outside it.
    with app.lock:
        jobs=list(app.history)
        if app.active:
            jobs.append(app.active.copy())
    for item in jobs:
        if item.get("experiment") or item["state"] not in ("complete","running","paused"):continue
        cfg=item.get("config")
        if not cfg or "scoring" not in cfg:continue
        key=_identity(cfg)
        if key not in configs:continue
        job=records.folder(app.results,item["id"])
        proof=st.read(records.regular(job/"version.json"))
        if trace.compute_version(proof)!=engine:continue
        if proof["case_digest"]!=st.sha(app.cases/cfg["case_id"]/"case.json"):continue
        if "plan" in cfg and proof["case_digest"]!=cfg["plan"]["case_sha256"]:continue
        check(proof["input_digest"]==key and cfg==configs[key],"历史请求或计算凭据已改变。")
        receipt=st.sha(records.regular(job/records.RECEIPT)) if item["state"]=="complete" else None
        add(key,job.name,None,receipt)
    return found


def resolve(app,cfg,ref):
    """Fail closed if a source receipt goes missing. Never relaunch a borrowed job."""
    import experiment_plan as plan
    key=_identity(cfg)
    owner=ref["owner"]
    expected=ref["receipt"]
    if owner is not None:
        design,state=plan.read(app,owner)
        origin=next((r for r in design["tasks"] if r["job"]==ref["job"]),None)
        check(origin and "reuse" not in origin and plan.cfg_for(design,origin)==cfg
              and trace.compute_version(design["version"])==ref["engine"],
              "原实验的参数、版本或任务归属已改变。")
        published=state["done"].get(ref["job"])
        check(published,"相同任务已登记，请先完成原实验 "+owner+"。")
        check(not expected or published==expected,"原实验的完成凭据已改变。")
        expected=published
    job=records.folder(app.results,ref["job"])
    if owner is None and expected is None:
        check((job/records.RECEIPT).is_file(),"相同任务已存在，请先在运行记录中完成 "+job.name+"。")
    version=st.read(records.regular(job/"version.json"))
    check(trace.compute_version(version)==ref["engine"] and version["input_digest"]==key
          and version["case_digest"]==st.sha(records.regular(app.cases/cfg["case_id"]/"case.json"))
          and st.sha(records.regular(job/"request.json"))==key,"引用的计算版本或输入已改变。")
    if owner is not None:
        check(st.read(records.regular(job/"experiment.json"))==dict(experiment=owner,digest=key),
              "原任务的实验归属不一致。")
    else:
        check(not os.path.lexists(job/"experiment.json"),"任务归属已改变。")
    actual=st.sha(records.regular(job/records.RECEIPT))
    check(not expected or actual==expected,"引用的原始结果已改变。")
    return job


def desktop(app,cfg):
    """Return a verified completed ID, or leave creation to the normal path."""
    if "scoring" not in cfg:return
    key=_identity(cfg)
    ref=find(app,{key:cfg},records.provenance()).get(key)
    if ref is None:return
    job=resolve(app,cfg,ref)
    checked=records.verify(job,app.cases)
    check(checked["config"]==cfg,"已完成任务的参数与当前设置不符。")
    return job.name
