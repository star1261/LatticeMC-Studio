"""Local ideal-beam studies with saved-plan references and an explicit GPU start."""
from __future__ import annotations

from copy import deepcopy
import os
import re
import secrets
import shutil
import threading
import time
import traceback

import layout_api
import layout_model as lm
import layout_store
import records
import settings as st
from settings import check

LABELS={"uniformity":"核心均匀","direction":"方向均衡"}


def reference(plan):
    return dict(case_id=plan["case_id"],id=plan["id"],revision=plan["revision"],sha256=lm.digest(plan))


def load_plan(app,ref):
    check(type(ref) is dict and set(ref)=={"case_id","id","revision","sha256"} and
          type(ref["revision"]) is int and 1<=ref["revision"]<=99999999 and
          type(ref["id"]) is str and re.fullmatch(lm.PLAN_ID,ref["id"]),
          "请先保存并选择一个方案版本。")
    ctx=layout_api.context(app,ref["case_id"])
    plan=layout_store.load(ctx,ref["id"],ref["revision"])
    check(reference(plan)==ref,"原方案或病例已更新，请重新载入。")
    return ctx,plan


def options(ctx,plan,params):
    import influence_cache as cache
    import influence_input as contract
    import influence_regions as areas
    check(type(params) is dict and set(params)=={"seed","segments","selected","avoid","margin_mm"},
          "请核对分量采集选项。")
    n=params["segments"]
    check(type(n) is int and 4<=n<=100 and n%4==0,"请选择四个等长的样本组。")
    keys=cache.seeds(params["seed"],n)
    areas.select(ctx.meta,params["selected"],params["avoid"])
    check(lm.numeric(params["margin_mm"],0,100),"器官避让距离须在 0 至 100 mm 内。")
    contract.check_source(plan)
    check(all(b["weight"]==1 for b in plan["spheres"]),"请使用各球相对权重均为 1 的基线。")
    return keys


def estimate(ctx,plan,params):
    import influence_cache as cache
    import influence_regions as regions
    keys=options(ctx,plan,params)
    space=regions.Space(ctx.case,plan,params["selected"],params["avoid"],params["margin_mm"])
    root=cache.directory(space)
    # Count possible hits here. The worker validates every byte before use.
    present=sum((root/str(seed)/"receipt.sha256").is_file() for seed in keys)
    cost=cache.budget(space,len(keys)-present)
    cost.update(possible_hits=present,free_bytes=shutil.disk_usage(ctx.case).free,
                segments=len(keys),photons=space.segment_photons*len(keys))
    return dict(ok=True,cost=cost,geometry=space.review)


def _fresh(parent,key):
    path=parent/key
    path.mkdir(exist_ok=True)
    return records.folder(parent,key,key)


def folder(app,create=False):
    root=app.root
    for item in ("influence","reviews"):
        root=_fresh(root,item) if create else records.folder(root,item,item)
    return root


def read_review(app,key):
    path=records.folder(folder(app),key)
    data=records.regular(path/"review.json")
    check(records.regular(path/"review.sha256").read_bytes()==st.sha(data).encode(),
          "筛选记录的摘要校验失败。")
    review=st.read(data)
    check(review["id"]==key and review["schema"]=="influence-review-1" and
          review["ref"]["sha256"]==review["plan"],"筛选记录与计划版本不匹配。")
    return path,review


def _last(app,ref):
    if not (app.root/"influence"/"reviews").is_dir():return None
    parent=folder(app)
    for path in sorted(parent.iterdir(),reverse=True):
        if not re.fullmatch(st.RUN_ID,path.name):continue
        out=records.folder(parent,path.name)
        if not (out/"request.json").exists():continue
        cfg=st.read(records.regular(out/"request.json"))
        if cfg.get("ref")==ref:
            return dict(id=path.name,params=cfg["params"],complete=(out/"review.sha256").exists())
    return None


def _materialize(app,key,kind):
    """Only copy a reviewed, feasible server-generated proposal. Never trust UI weights."""
    import influence_weights as weights
    from types import SimpleNamespace
    path,review=read_review(app,key)
    check(type(kind) is str and kind in LABELS,"候选方案类型无效。")
    row=next((v for v in review["holdout"]["reviewed"] if v["kind"]==kind),None)
    check(row and row["accepted"] and not row["violations"] and row["improved"],
          "只有通过留出筛选的权重候选可以另存。")
    ctx,plan=load_plan(app,review["ref"])
    check(review["implementation"]==lm.digest(records.provenance(compute_only=True)),
          "计算程序的版本已改变，请重新核验后再复制候选。")
    draft=weights.proposed_plan(SimpleNamespace(plan=plan,spots=len(plan["spheres"]),editor=ctx),row)
    check(lm.digest(draft)==row["plan_digest"],"重建方案和原始筛选记录不符。")
    marker=path/(kind+".json")
    if os.path.lexists(marker):
        ref=st.read(records.regular(marker))
        _,copy=load_plan(app,ref)
        expected=dict(draft,id=copy["id"],revision=copy["revision"],name=copy["name"])
        check(copy==expected and copy["id"]!=plan["id"],"候选副本内容已改变。")
    else:
        label=plan["name"][:62].rstrip()+" · "+LABELS[kind]+" · 待复算"
        copy=layout_store.save(ctx,draft,copy_as=label)
        st.write(marker,reference(copy))
    return ctx,plan,copy,review


def verification_spec(plan,copy,review,segments):
    """Both arms use the same new histories and the ordinary queue's full domain."""
    check(type(segments) is int and 1<=segments<=1000,"完整复算应在 1 至 1000 个独立段内。")
    training={item["seed"] for item in review["records"]}
    check(len(training)==review["segments"] and all(type(x) is int for x in training),
          "原筛选样本不完整。")
    # Keep a fixed disjoint offset even if the user later extends their training sample.
    seed=1+(review["records"][0]["seed"]-1+100*st.SEGMENT_STRIDE)%10**9
    check(not training.intersection(1+(seed-1+i*st.SEGMENT_STRIDE)%10**9 for i in range(segments)),
          "复算种子与筛选样本有交集。")
    check(len(plan["spheres"])==len(copy["spheres"]),"参与复算的实际入射光子预算不一致。")
    return dict(name="理想圆束复算 · "+copy["name"],plans=[reference(plan),reference(copy)],
                grids=[dict(spacing_mm="native")],packets=[100*segments],seeds=[seed],flights=["grouped"],
                engine="gpu",threads=16,storage="standard",save_grid=True,segment_packets=100,adaptive=False,
                margin_mm=10.,case_options={plan["case_id"]:dict(organs=[o["label"] for o in review["holdout"]["baseline"]["organs"]])})


class Study:
    def __init__(self,app):
        self.app=app
        self.task=self.worker=self.owner=None
        self.busy=False
        self.stop=threading.Event()
        self.requests=threading.Lock()

    def status(self):
        with self.app.lock:
            return dict(ok=True,busy=self.busy,task=deepcopy(self.task))

    def action(self,data):
        op=data.get("action") if type(data) is dict else None
        args={"options":{"ref"},"estimate":{"ref","params"},"start":{"ref","params"},"cancel":{"id"},"status":set(),
              "review":{"id"},"copy":{"id","kind"},"verification":{"id","kind","segments"},
              "geometry":{"ref","params"},"register":{"id","kind","segments","digest"}}
        check(type(op) is str and op in args and set(data)=={"action"}|args[op],"优化请求格式错误。")
        if op=="status":return self.status()
        if op=="cancel":return self.cancel(data["id"])
        with self.requests:
            app=self.app
            if op=="review":
                _,review=read_review(app,data["id"])
                load_plan(app,review["ref"])
                return dict(ok=True,review=review)
            if op=="options":
                ctx,plan=load_plan(app,data["ref"])
                organs=[dict(index=r["index"],name=r["name"]) for r in
                        ctx.meta.get("structures",{}).get("items",[]) if r["role"]=="OAR"]
                return dict(ok=True,organs=organs,photons=100*st.photons_per_packet(plan["spheres"]),
                            locked=sum(b["locked"] for b in plan["spheres"]),seed=secrets.randbelow(10**9)+1,
                            previous=_last(app,data["ref"]),**{k:v for k,v in self.status().items() if k!="ok"})
            if op=="start":return self.start(data["ref"],data["params"])
            with app.lock:
                self._free()
            if op=="estimate":
                return estimate(*load_plan(app,data["ref"]),data["params"])
            if op=="geometry":
                import influence_geometry
                ctx,plan=load_plan(app,data["ref"])
                return dict(ok=True,screen=influence_geometry.explore(ctx,plan,data["params"]))
            if op in ("verification","register"):
                check(type(data["segments"]) is int and 1<=data["segments"]<=1000,
                      "完整复算应在 1 至 1000 个独立段内。")
            ctx,plan,copy,review=_materialize(app,data["id"],data["kind"])
            if op=="copy":
                return dict(ok=True,plan=copy,review=ctx.inspect(copy),sha256=lm.digest(copy))
            spec=verification_spec(plan,copy,review,data["segments"])
            if op=="register":
                import experiment_plan
                import influence_verify
                detail=influence_verify.descriptor(review,data["kind"],data["segments"])
                with app.experiments.preparing:
                    key=experiment_plan.create(app,spec,data["digest"],influence=detail)
                return dict(ok=True,id=key)
            # Freeze the digest on exactly the request used by registration.
            # JavaScript otherwise round-trips whole-number floats as integers.
            import experiment_queue
            preview=experiment_queue.action(app,dict(action="preview",spec=spec))
            return dict(ok=True,spec=spec,copy=reference(copy),preview=preview)

    def _free(self):
        app=self.app
        check(not self.busy and not app.linac.busy and not app.stopping.is_set() and
              not app.active and not app.experiments.key and app.picker["state"]!="open" and
              app.environment["state"]!="checking","请先完成或停止当前任务。")

    def start(self,ref,params):
        app=self.app
        ctx,plan=load_plan(app,ref)
        keys=options(ctx,plan,params)
        with app.lock:
            self._free()
            check(app.environment["state"]=="ready","请先完成本机计算环境检查。")
            key=records.identifier()
            path=folder(app,True)/key
            path.mkdir()
            st.write(path/"request.json",dict(ref=ref,params=params))
            self.stop.clear()
            self.task=dict(id=key,ref=ref,params=params,progress=0,state="running",
                           detail="正在核对基线和分析范围。",completed=0,total=len(keys))
            self.busy=True
            try:
                self.worker=threading.Thread(target=self._work,args=(path,ctx,plan,keys),daemon=False,
                                             name="fluence-study")
                self.worker.start()
            except Exception as exc:
                self.busy=False
                self.worker=self.owner=None
                detail="无法启动晶格优化线程。请检查本机资源后重试。"
                self.task.update(state="error",detail=detail)
                app.last=time.monotonic()
                raise ValueError(detail) from exc
            return self.status()

    def cancel(self,key):
        with self.app.lock:
            check(self.busy and self.task["state"]=="running" and key==self.task["id"],"本次筛选已经结束。")
            self.stop.set()
            self.task.update(state="cancelling",detail="正在停止，已核验的分量会保留。")
            self._attach(self.owner)
            return self.status()

    def _attach(self,owner):
        with self.app.lock:
            self.owner=owner
            if self.stop.is_set() and owner is not None and not (owner/"cancel.request").exists():
                st.write(owner/"cancel.request",b"")

    def _work(self,path,ctx,plan,keys):
        start=time.monotonic()
        result=dict(state="error",detail="筛选中断，已核验分量会保留。")
        try:
            import influence_cache as cache
            import influence_regions as regions
            import influence_screen
            params=self.task["params"]
            version=records.provenance(compute_only=True)
            space=regions.Space(ctx.case,plan,params["selected"],params["avoid"],params["margin_mm"],
                                version=version)
            def progress(done,n,pct,detail):
                with self.app.lock:
                    if not self.stop.is_set():
                        value=min(84,int(84*(done+min(pct/76,1.))/n))
                        self.task.update(progress=max(self.task["progress"],value),completed=done,detail=detail)
            def stage(text):
                with self.app.lock:
                    if not self.stop.is_set():
                        self.task.update(progress=min(98,self.task["progress"]+6),detail=text,completed=len(keys))
            entries=cache.acquire(space,keys,report=progress,attach=self._attach,stopped=self.stop.is_set)
            stage("正在复核影响矩阵。")
            review=influence_screen.screen(space,entries,stage,self.stop.is_set)
            check(records.provenance(compute_only=True)==version and st.sha(ctx.case/"case.json")==ctx.sha,
                  "筛选期间代码或病例发生变化，未发布结果。")
            review.update(id=path.name,ref=reference(plan),implementation=lm.digest(version),params=params)
            with self.app.lock:
                check(not self.stop.is_set(),"已停止。")
                st.write(path/"review.json",review)
                st.write(path/"review.sha256",st.sha(path/"review.json").encode())
                result=dict(state="complete",progress=100,detail="留出筛选完成。")
                self.task.update(result)
        except Exception as exc:
            import workbench
            if self.stop.is_set() or isinstance(exc,workbench.Cancelled):
                result=dict(state="cancelled",detail="筛选已停止，已核验分量可复用。")
            else:
                result["detail"]=workbench.error_text(exc)
                try:st.write(path/"error.log",traceback.format_exc().encode("utf8"))
                except OSError:pass
        finally:
            with self.app.lock:
                self.task.update(result,elapsed=round(time.monotonic()-start,2))
                self.busy=False
                self.owner=None
