"""A serial, restartable queue over the existing segmented Studio engine."""
from __future__ import annotations

import contextlib
from datetime import datetime,timezone
import os
import re
import threading
import time
import traceback

import experiment_plan as plan
import experiment_resources as resources
import longjob
import records
import settings as st

check=st.check


def now():
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


def ui_state(batch,state,live):
    status,detail=state["state"],state["detail"]
    if status=="running" and not live:
        status,detail="paused","上次工作台中断。继续时会先核验已完成的任务。"
    return dict(id=batch["id"],name=batch["spec"]["name"],state=status,detail=detail,
                total=len(batch["tasks"]),done=len(state["done"]),active=state["active"] if live else None)


class Manager:
    def __init__(self,app):
        self.app=app
        self.key=None
        self.stop_pending=threading.Event()
        self.current=None
        self.preparing=threading.Lock()

    def catalog(self):
        app=self.app
        items=[]
        if not os.path.lexists(app.root/"experiments"):return items
        for path in sorted(plan.base(app).iterdir(),reverse=True):
            if not re.fullmatch(st.RUN_ID,path.name):continue
            try:
                batch,state=plan.read(app,path.name)
                items.append(ui_state(batch,state,self.key==path.name))
            except (OSError,ValueError,KeyError,TypeError,IndexError,OverflowError):
                items.append(dict(id=path.name,name="记录异常",state="invalid",total=0,
                                  done=0,active=None,detail="登记内容或状态文件缺失、改变。"))
        return items

    def detail(self,key):
        batch,state=plan.read(self.app,key)
        info=ui_state(batch,state,self.key==key)
        tasks=[]
        for row in batch["tasks"]:
            k=row["job"]
            attempts=state["attempts"].get(k,[])
            tasks.append(dict(**row,attempts=attempts,complete=k in state["done"]))
        return dict(**info,cost=batch["cost"],spec=batch["spec"],tasks=tasks,
                    templates=[t["view"] for t in batch["templates"]])

    def save(self,batch,record,**changes):
        state=record
        state.update(**changes)
        longjob._atomic(plan.folder(self.app,batch["id"])/"state.json",state)
        with self.app.lock:
            self.current=ui_state(batch,state,True)

    def start(self,key):
        app=self.app
        with app.lock:
            check(not self.key and not app.active and not app.linac.busy and not app.stopping.is_set()
                  and not getattr(getattr(app,"influence",None),"busy",False) and
                  app.picker["state"]!="open" and app.environment["state"]=="ready",
                  "请等待计算环境就绪并完成当前任务。")
            batch,state=plan.read(app,key)
            check(state["state"]!="complete","本组实验已经完成。")
            self.stop_pending.clear()
            self.key=key
            try:
                self.save(batch,state,state="running",active=None,detail="正在复核已完成的任务。")
                worker=threading.Thread(target=self.run,args=(batch,state),name="experiment",daemon=False)
                app.worker=worker
                worker.start()
            except Exception as exc:
                app.worker=None
                detail="无法启动批量实验，请检查任务目录和本机资源后重试。"
                try:
                    self.save(batch,state,state="error",active=None,detail=detail)
                finally:
                    self.key=self.current=None
                raise ValueError(detail) from exc

    def pause(self,key):
        app=self.app
        with app.lock:
            check(self.key and self.key==key,"实验已结束或编号不符。")
            self.stop_pending.set()
            if app.active and app.active["progress"]<=76 and not (app.results/app.active["id"]/"cancel.request").exists():
                app.pause(app.active["id"])

    def recover(self,path,batch,result):
        """Crash between receipt publication and job/queue status publication."""
        app=self.app
        with app.lock:
            old=next((item for item in app.history if item["id"]==path.name),None)
            if old and old["state"]=="complete" and old.get("experiment")==batch["id"]:return
            info=records.terminal(dict(records.initial(path),experiment=batch["id"]),"complete",records.detail(result))
            records.persist(path,info)
            app.history[:]=[info]+[item for item in app.history if item["id"]!=path.name]
        with contextlib.suppress(OSError,ValueError):
            longjob.completed(path)

    def attempt(self,batch,state,job,cfg):
        app=self.app
        key=job.name
        longjob.inputs(job,app.cases,cfg,experiment=batch)
        live=longjob.restore_live(job,cfg,environment=app.environment)
        info=dict(records.initial(job),experiment=batch["id"],live=live)
        attempt=dict(started=now(),state="running",from_packets=info["live"]["packets"])
        with app.lock:
            if self.stop_pending.is_set():return False
            state["attempts"].setdefault(key,[]).append(attempt)
            self.save(batch,state,active=key,detail="按登记版本运行，已完成的整段会自动跳过。")
            for name in ("pause.request","cancel.request"):
                if os.path.lexists(job/name):records.regular(job/name).unlink()
            app._begin(job,info,inline=True)
        with resources.Sampler(job,"gpu" in st.modes(cfg)) as sample:
            app._work(job)
        with app.lock:
            status=next(i for i in app.history if i["id"]==key)
        attempt.update(state=status["state"],detail=status["detail"],finished=now(),resources=sample.data)
        if status["state"]!="complete":
            self.save(batch,state,active=None,state="error" if status["state"]=="error" else "paused",
                      detail=status["detail"])
            return False
        self.save(batch,state,active=None,detail="任务已结束，正在独立复核。")
        return True

    def run(self,batch,state):
        app=self.app
        try:
            root=plan.folder(app,batch["id"])
            import experiment_summary as summary
            rows=[]
            for attempts in state["attempts"].values():
                if attempts and attempts[-1]["state"]=="running":
                    attempts[-1].update(state="interrupted",detail="工作台中断，未记录本次完整用时。")
            for row in batch["tasks"]:
                if self.stop_pending.is_set():break
                key=row["job"]
                completed=state["done"].get(key)
                attempts=state["attempts"].get(key,[])
                if key in state["done"] or attempts:
                    path=records.folder(app.results,key)
                    if any(a["state"]=="complete" for a in attempts):
                        records.regular(path/records.RECEIPT)
                if key in state["done"]:
                    check(st.sha(records.regular(path/records.RECEIPT))==completed,"已完成任务的凭据发生改变。")
                job,cfg=plan.ensure_ready(app,batch,row)
                if not os.path.lexists(job/records.RECEIPT):
                    check("reuse" not in row,"复用的原始结果已丢失，本次不会重算。")
                    check(completed is None,"已完成任务的凭据丢失，已停止以免重算。")
                    if not self.attempt(batch,state,job,cfg):break
                result=records.verify(job,app.cases)
                check(result["config"]==cfg and st.sha(job/"request.json")==row["digest"],"复算配置与登记内容不符。")
                digest=st.sha(job/records.RECEIPT)
                check(completed is None or completed==digest,"已完成任务的凭据发生改变。")
                if "reuse" not in row:self.recover(job,batch,result)
                rows.append(summary.extract(job,row,result,state["attempts"].get(key,[])))
                state["done"][key]=digest
                self.save(batch,state,active=None,detail="已核验并登记结果。")
                del result
            if state["state"]!="running":return
            if len(rows)!=len(batch["tasks"]):
                self.save(batch,state,state="paused",active=None,detail="已暂停，继续时将复核完成记录。")
                return
            if "influence" in batch:
                import influence_verify
                self.save(batch,state,active=None,detail="正在复核两组全域剂量、独立段和峰谷差值。")
                comparison=influence_verify.evaluate(app,batch,state,rows)
                files=summary.write(root,batch,state,rows,comparison=comparison)
            else:
                files=summary.write(root,batch,state,rows)
            self.save(batch,state,state="complete",active=None,files=files,detail="全部任务已复核，汇总已保存。")
        except Exception as exc:
            from workbench import error_text
            with contextlib.suppress(OSError):
                st.write(plan.folder(app,batch["id"])/("error-"+records.identifier()+".log"),traceback.format_exc().encode("utf-8"))
            with app.lock:
                if app.active and app.active.get("experiment")==batch["id"]:
                    app._terminal(app.results/app.active["id"],"error",error_text(exc))
            self.save(batch,state,state="error",active=None,detail=error_text(exc))
        finally:
            with app.lock:
                app.last=time.monotonic()
                self.key=self.current=None


def action(app,data):
    op=data.get("action")
    choices=dict(list=set(),plans={"case_id"},preview={"spec"},register={"spec","digest"},
                 start={"id"},pause={"id"},detail={"id"})
    check(type(op) is str and op in choices and set(data)=={"action"}|choices[op],"未知实验命令或参数错误。")
    manager=app.experiments
    if op=="list":
        with app.lock:
            cases=[{k:e[k] for k in ("id","title","digest","structures")} for e in app.entries if e.get("geometry")]
            live=manager.current
            running=app.active or {}
            status=dict(ready=app.environment["state"]=="ready",busy=bool(manager.key or app.active or app.linac.busy
                    or getattr(getattr(app,"influence",None),"busy",False)),
                        message=app.environment["message"],active=live,pausing=bool(manager.key and manager.stop_pending.is_set()),
                        progress=running.get("progress"),phase=running.get("phase"),live=running.get("live"))
        return dict(cases=cases,queue=manager.catalog(),status=status,
                    flight_capabilities=st.flight_capabilities())
    if op=="plans":return dict(plans=plan.plans(app,data["case_id"]))
    if op in ("preview","register"):
        with manager.preparing:
            if op=="preview":return plan.prepare(app,data["spec"])[1]
            return dict(id=plan.create(app,data["spec"],data["digest"]))
    if op=="detail":return manager.detail(data["id"])
    (manager.start if op=="start" else manager.pause)(data["id"])
    return dict(ok=True)


def document(app,key,name):
    batch,state=plan.read(app,key)
    check(state["state"]=="complete" and name in ("summary.html","summary.csv","summary.json")
          and set(state["done"])=={r["job"] for r in batch["tasks"]},"实验尚未完成。")
    path=records.regular(plan.folder(app,key)/name)
    body=path.read_bytes()
    import hashlib
    check(hashlib.sha256(body).hexdigest()==state["files"][name],"汇总已发生改变，请检查实验目录。")
    return body
