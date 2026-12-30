"""Frozen cross-product designs. All result jobs use the ordinary Studio engine."""
from __future__ import annotations

from copy import copy,deepcopy
import hashlib
import itertools
import math
import os
import re
import shutil

import dosegrid
import layout_api
import layout_model
import layout_store
import longjob
import records
import scoring
import settings as st
import study_regions
import study_report

check=st.check
SCHEMA="lattice-experiment-1"
CHOICES={"name","plans","grids","packets","seeds","flights","engine","threads",
         "storage","save_grid","segment_packets","adaptive","margin_mm"}


def digest(x):
    return hashlib.sha256(st.canonical(x)).hexdigest()


def base(app,create=False):
    if create:(app.root/"experiments").mkdir(exist_ok=True)
    return records.folder(app.root,"experiments","experiments")


def folder(app,key):
    return records.folder(base(app),key)


def plans(app,key):
    ctx=layout_api.context(app,key)
    return layout_store.catalog(ctx)


def list_values(q,k):
    values=q[k]
    check(isinstance(values,list) and values,"每个实验维度都需要至少一项。")
    check(len(set(digest(v) for v in values))==len(values),"实验参数有重复项。")
    return values


def requested(q):
    return q["budget"]["photons"] if "budget" in q else q["packets"]


def sample_table(q, nominal):
    """Resolve physical incident histories for one engine, per condition.

    Rounding up is per seed, to a full eligible block. Never use the number
    of GPU tracks, the engine count or the number of grids to meet the goal.
    """
    repetitions = len(q["seeds"])
    minimum, step = (700, 100) if q["adaptive"] else (100, 50)
    basis = q.get("budget", {}).get("basis")
    quantum = nominal*step*(repetitions if basis == "all_seeds" else 1)
    schedules = []
    for value in requested(q):
        count = max(minimum, (value+quantum-1)//quantum*step) if basis else value
        if "precision" in q:
            check(count>=4000,"峰谷检查的每个种子至少需要 4,000 包，请调整光子数上限或种子数。")
        check(count <= st.MAX_PACKETS, "目标光子数换算后超过单次包数上限。")
        schedules.append(dict(packets=count, per_seed=count*nominal, all_seeds=count*nominal*repetitions,
                              requested_photons=value if basis else None))
    check(len({v["packets"] for v in schedules}) == len(schedules),
          "不同目标光子数在当前方案下换算成了相同包数，请调整目标间隔。")
    return schedules


def inputs(q):
    check(type(q) is dict and set(q)-{"case_options","precision"} in (CHOICES,(CHOICES-{"packets"})|{"budget"}),
          "实验参数不完整或有未知字段。")
    check(type(q["name"]) is str and 0<len(q["name"])<=100 and q["name"]==q["name"].strip()
          and q["name"].isprintable(),"起一个不超过 100 字的实验名。")
    for field in ("plans","grids","seeds","flights"):list_values(q,field)
    check(q["engine"] in ("pair","cpu","gpu"),"实验计算引擎不支持。")
    # Every batch template is a saved CT layout with an independent tally.
    # Reject the entire incompatible cross-product before opening any case.
    profile=dict(phantom="case",engine=q["engine"],adaptive=q["adaptive"],
                 scoring=dict(segment_packets=q["segment_packets"]))
    if "precision" in q:
        check(q["precision"]=="regional-v1" and q["adaptive"] is True
              and q["storage"] in ("standard","full") and q["segment_packets"]==100,
              "峰谷检查需启用按精度停止、标准或完整保存和每段 100 包。")
        profile["scoring"]["precision"]=q["precision"]
    for mode in q["flights"]:st.validate_flight(profile,mode)
    check(all(type(s) is int and 1<=s<=10**9 for s in q["seeds"]),"随机种子应为 1 到 10 亿的整数。")
    if "budget" in q:
        budget = q["budget"]
        check(type(budget) is dict and set(budget) == {"basis", "photons"}
              and budget["basis"] in ("per_seed", "all_seeds"), "请选择每次或跨种子合计的光子数。")
        check(all(type(n) is int and 0 < n <= 2**53-1 for n in list_values(budget, "photons")),
              "目标光子数应为正整数。")
    else:
        check(all(type(n) is int and 100<=n<=st.MAX_PACKETS and n%50==0 and
                  (not q["adaptive"] or n>=700 and n%100==0) for n in list_values(q,"packets")),
              "包数需要是 50 的倍数且不少于 100。自适应上限至少 700 包并为整百数。")
    check(type(q["adaptive"]) is bool and type(q["save_grid"]) is bool and
          type(q["threads"]) is int and 1<=q["threads"]<=16 and q["storage"] in scoring.STORAGE,
          "保存选项、线程数或停止方式无效。")
    count=len(requested(q))*math.prod(len(q[k]) for k in ("plans","grids","seeds","flights"))
    check(count<=2048,"本次实验组合超过 2048 项，请拆分登记以控制本机任务清单大小。")
    seen=set()
    for p in q["plans"]:
        check(type(p) is dict and set(p)=={"case_id","id","revision","sha256"}
              and all(type(p[k]) is str for k in ("case_id","id","sha256"))
              and type(p["revision"]) is int,"请选择病例和已保存的方案版本。")
        key=(p["case_id"],p["id"],p["revision"])
        check(key not in seen,"请移除重复的病例方案版本。")
        seen.add(key)
    options=q.get("case_options",{})
    check(type(options) is dict and set(options)<={p["case_id"] for p in q["plans"]} and
          all(type(v) is dict and set(v)<={"organs","limits","extra_boxes"} and
              (q["storage"]=="standard" or not (v.get("organs") or v.get("extra_boxes")))
              for v in options.values()),"病例的逐批范围或精度设置有误。")
    return count


def cfg_for(batch,row):
    template=batch["templates"][row["template"]]
    cfg=deepcopy(template["cfg"])
    cfg.update(packets=row["packets"],seed=row["seed"])
    mode=row.get("flight")
    check("flight" not in cfg and mode in batch["spec"]["flights"],
          "模板或任务的光子追踪方式与实验设计不符。")
    st.validate_flight(cfg,mode)
    if mode!="standard":cfg["flight"]=mode
    if "digest" in row:check(row["digest"]==digest(cfg),"实验请求与登记摘要不一致。")
    return cfg


def prepare(app,raw):
    q=deepcopy(raw)
    count=inputs(q)
    total=retained=peak=ram=vram=histories=0
    compact=[]
    batch=dict(schema=SCHEMA,spec=q,templates=[],tasks=[])
    for p in q["plans"]:
        ctx=layout_api.context(app,p["case_id"])
        plan=layout_store.load(ctx,p["id"],p["revision"])
        check(layout_model.digest(plan)==p["sha256"],"所选方案已改变，请刷新实验选择。")
        ctx.require(plan)
        nominal = st.photons_per_packet(plan["spheres"])
        samples = sample_table(q, nominal)
        combos = list(itertools.product(samples, q["seeds"], q["flights"]))
        seen=set()
        for grid in q["grids"]:
            check(type(grid) is dict,"剂量网格需要独立的物理设置。")
            spec=dosegrid.describe(ctx.g,grid)
            physical=digest([spec["bounds_rel_mm"],spec["shape"],spec["spacing_mm"]])
            check(physical not in seen,"当前病例的扫描参数产生了相同的剂量网格，请去掉重复项。")
            seen.add(physical)
            opts=dict(storage=q["storage"],grid=grid,margin_mm=q["margin_mm"],segment_packets=q["segment_packets"])
            if "precision" in q:opts["precision"]=q["precision"]
            opts.update(q.get("case_options",{}).get(p["case_id"],{}))
            cfg=layout_model.configure(dict(st.BASE,threads=q["threads"],engine=q["engine"],
                adaptive=q["adaptive"],save_grid=q["save_grid"],scoring=opts,packets=samples[0]["packets"],
                seed=q["seeds"][0]),plan)
            cfg=st.validated(cfg,app.cases)
            est=scoring.estimate(ctx.g,cfg)
            dosegrid.verify_capacity(est["analysis_bytes"],dosegrid.available_memory(),"网格分析内存")
            regions=study_regions.Context(app.cases,cfg)
            i=len(batch["templates"])
            cover=[{k:r.meta.get(k) for k in ("role","label","state","coverage","owner")}
                   for r in regions.regions if r.meta["role"] in ("GTV","OAR","target_union")]
            view=dict(case_id=p["case_id"],id=p["id"],name=plan["name"],revision=p["revision"],
                      sha256=p["sha256"],cells=regions.n,stored_cells=regions.saved_count,
                      shape=spec["shape"],spacing_mm=spec["spacing_mm"],bounds_rel_mm=spec["bounds_rel_mm"],
                      unavailable=sum(r.meta["state"]!="full" and r.meta["limit"] is not None for r in regions.regions),
                      coverage=cover,balls=len(cfg["points"]),nominal=st.photons_per_packet(cfg["points"]))
            check(view["nominal"] == nominal, "方案球数与光子计划不一致。")
            if st.regional_precision(cfg):
                import lattice_precision_online
                # Evaluate the largest signed budget in this template. The
                # spatial stencil and selected voxel indices are unchanged.
                lens=copy(regions)
                lens.cfg=dict(cfg,packets=max(x["packets"] for x in samples))
                view["regional"]=lattice_precision_online.estimate(lens)
                dosegrid.verify_capacity(est["analysis_bytes"]+view["regional"]["working_bytes"],
                                         dosegrid.available_memory(),"峰谷检查与计分内存")
            if "budget" in q:
                view["samples"] = samples
            batch["templates"].append(dict(view=view,cfg=cfg))
            compact.append(view)
            for sample,seed,flight in combos:
                packets = sample["packets"]
                row=dict(template=i,packets=packets,seed=seed,flight=flight)
                if "budget" in q:
                    row["requested_photons"] = sample["requested_photons"]
                run=st.validated(cfg_for(batch,row),app.cases)
                cost=scoring.estimate(ctx.g,run,saved_cells=regions.saved_count)
                row.update(digest=digest(run),output_bytes=cost["output_bytes"],disk_bytes=cost["disk_bytes"],
                           block_bytes=cost["block_bytes"],segments=len(st.segment_plan(run)))
                # The ordinary per-job peak covers publication. Keep an
                # allowance for earlier reports, launch evidence and index maps.
                audit=row["segments"]*len(st.modes(run))*(1_000_000+max(st.segment_plan(run))*120)
                index=4*regions.saved_count if regions.mode=="standard" else 0
                row["archive_bytes"]=cost["output_bytes"]+study_report.BUDGET+12*1024**2+audit+index
                peak=max(peak,retained+cost["disk_bytes"])
                retained+=row["archive_bytes"]
                total+=cost["output_bytes"]
                ram=max(ram,cost["analysis_bytes"]+view.get("regional",{}).get("working_bytes",0))
                vram=max(vram,cost["gpu_tally_bytes"])
                histories+=view["nominal"]*packets*len(st.modes(run))
                batch["tasks"].append(row)
            del regions
    check(len({row["digest"] for row in batch["tasks"]})==count,"同一个计算不能重复登记。")
    # A start seed can otherwise coincide with a later segment of a different
    # repeat. Sort positions on the cyclic sequence, without expanding packets.
    modulus=10**9
    inverse=pow(st.SEGMENT_STRIDE,-1,modulus)
    starts=sorted((s-1)*inverse%modulus for s in q["seeds"])
    needed=max(t["segments"] for t in batch["tasks"])
    check(all(b-a>=needed for a,b in zip(starts,starts[1:]+[starts[0]+modulus])),
          "不同重复实验会使用相同的分段种子，请更换随机种子。")
    batch["cost"]=dict(jobs=count,photons=histories,output_bytes=total,archive_bytes=retained,disk_bytes=max(peak,retained),
                       analysis_bytes=ram,gpu_tally_bytes=vram)
    import experiment_reuse, research_trace
    version=records.provenance()
    batch["engine_sha256"]=research_trace.compute_version(version)
    by_key={row["digest"]:cfg_for(batch,row) for row in batch["tasks"]}
    matches=experiment_reuse.find(app,by_key,version)
    if matches:
        peak=retained=total=histories=waiting=0
        for row in batch["tasks"]:
            ref=matches.get(row["digest"])
            if ref:
                row["reuse"]=ref
                waiting+=int(not ref["receipt"])
                continue
            peak=max(peak,retained+row["disk_bytes"])
            retained+=row["archive_bytes"]
            total+=row["output_bytes"]
            view=batch["templates"][row["template"]]["view"]
            histories+=view["nominal"]*row["packets"]*len(st.modes(by_key[row["digest"]]))
        # The new summary is written even if all job directories are read-only.
        reserve=study_report.BUDGET
        batch["cost"].update(photons=histories,archive_bytes=retained+reserve,
                             output_bytes=total,disk_bytes=max(peak,retained+reserve),
                             referenced=len(matches),waiting=waiting)
    # Time-varying capacity is checked again at registration and at launch.
    preview=dict(templates=compact,cost=batch["cost"],digest=digest(batch),
                 free_bytes=shutil.disk_usage(app.results).free)
    return batch,preview


def create(app,q,expected,*,influence=None):
    batch,preview=prepare(app,q)
    check(preview["digest"]==expected,"预览后输入改变，请重新检查任务清单。")
    owners={r.get("reuse",{}).get("owner") for r in batch["tasks"]}
    if len(owners)==1 and None not in owners:
        owner=owners.pop()
        original,old=read(app,owner)
        if (batch["spec"]==original["spec"] and old["state"]!="complete" and
                (influence is None or influence==original.get("influence"))):
            return owner
    dosegrid.verify_capacity(batch["cost"]["disk_bytes"],preview["free_bytes"],"队列磁盘空间")
    import research_trace
    version=records.provenance()
    check(research_trace.compute_version(version)==batch["engine_sha256"],"登记时计算程序已改变，请重新预览。")
    key=records.identifier()
    root=base(app,True)/key
    root.mkdir()
    batch.update(id=key,version=version)
    if influence is not None:batch["influence"]=influence
    for row in batch["tasks"]:
        row["job"]=row["reuse"]["job"] if "reuse" in row else records.identifier()
    check(len(set(r["job"] for r in batch["tasks"]))==len(batch["tasks"]),"实验编号冲突。")
    st.write(root/"design.json",batch)
    state=dict(id=key,digest=digest(batch),state="ready",detail="已登记，等待启动。",attempts={},
               done={},active=None)
    longjob._atomic(root/"state.json",state)
    return key


def read(app,key):
    path=folder(app,key)
    data=st.read(records.regular(path/"design.json"))
    state=st.read(records.regular(path/"state.json"))
    check(data.get("schema")==SCHEMA and data["id"]==state["id"]==key and
          digest(data)==state["digest"]==st.sha(path/"design.json"),"实验登记内容与初始摘要不一致。")
    count=inputs(data["spec"])
    ids={v["job"] for v in data["tasks"]}
    check(all(row.get("flight") in data["spec"]["flights"] for row in data["tasks"]) and
          all(type(i) is str and re.fullmatch(st.RUN_ID,i) for i in ids) and
          len(ids)==count==len(data["tasks"]) and set(state["done"])<=ids and
          set(state["attempts"])<=ids and (state["active"] is None or state["active"] in ids)
          and state["state"] in ("ready","running","paused","error","complete"),
          "实验记录不完整、重复或状态异常。")
    return data,state


def ensure_ready(app,batch,row):
    """Create each result directory atomically, or reopen only its original job."""
    key=row["job"]
    check(type(key) is str and re.fullmatch(st.RUN_ID,key),"任务编号格式错误。")
    basepath=app.results/key
    cfg=cfg_for(batch,row)
    check(st.validated(cfg,app.cases)==cfg,"任务不再符合输入要求。")
    if "reuse" in row:
        import experiment_reuse, research_trace
        ref=row["reuse"]
        check(ref["job"]==key and ref["engine"]==batch["engine_sha256"]==
              research_trace.compute_version(batch["version"]),"引用任务与登记版本不一致。")
        return experiment_reuse.resolve(app,cfg,ref),cfg
    stamp=dict(experiment=batch["id"],digest=row["digest"])
    if not os.path.lexists(basepath):
        current=records.provenance()
        check(current==batch["version"],"排队期间软件版本发生改变，请使用登记时的版本。")
        check(st.sha(app.cases/cfg["case_id"]/"case.json")==cfg["plan"]["case_sha256"],"病例摘要有变。")
        staging=folder(app,batch["id"])/("init-"+records.identifier())
        staging.mkdir()
        # Prepare on the same local volume, then publish into the ordinary
        # result tree. A crash before publication leaves no partially ready job.
        request=records.request(staging,app.cases,cfg)
        st.write(request/"experiment.json",stamp)
        check(not os.path.lexists(basepath),"任务编号已被占用。")
        request.rename(basepath)
        staging.rmdir()
    job=records.folder(app.results,key)
    check(st.read(records.regular(job/"experiment.json"))==stamp and
          st.sha(records.regular(job/"request.json"))==row["digest"],
          "任务与原实验的关联或输入发生改变。")
    return job,cfg
