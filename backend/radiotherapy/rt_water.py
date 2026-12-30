"""Local water laboratory. Never accept beam geometry, a path or CT data via HTTP."""
from __future__ import annotations

import hashlib
import os
import subprocess
import re
import shutil
import threading
import time

import records
import rt_water_native as native
import settings as st
from settings import check

SELECTION = {"ref", "plan_sha", "group", "beam", "spectrum"}
RUN = SELECTION | {"engine", "seed", "photons"}


def _source(app, ref):
    check(type(ref) is dict, "请选择计划。")
    if ref == {"demo": True} and ref["demo"] is True:
        import rt_machine
        data = rt_machine.example_plan()
        return data, hashlib.sha256(st.canonical(data)).hexdigest(), True, []
    check(set(ref) == {"case_id", "bundle", "plan"}, "请选择本机已导入的医院计划。")
    import layout_api
    import geometry as geo
    import rt_api
    import rt_store
    ctx = layout_api.context(app, ref["case_id"], browse=True)
    check(ctx.rows and ctx.g["kind"] == geo.KIND_NATIVE, "请选择原生 CT 与结构集。")
    directory, bundle = rt_store.manifest(ctx.case, ref["bundle"], ctx.sha)
    row = rt_api._at(bundle["plans"], ref["plan"])
    check("sha" in row, "此计划没有可回放的控制点。")
    path = rt_store.checked_file(directory, row["sha"], ".json")
    return st.read(path), row["sha"], False, row["doses"]


def _plan(app, ref):
    return _source(app, ref)[:3]


def inspect(app, ref):
    plan, sha, demo = _plan(app, ref)
    for b in plan["beams"]:
        # The water viewer needs only relative head geometry.
        for f in b["frames"]:
            for key in ("iso", "entry_check", "rate"):
                f.pop(key, None)
    return dict(ok=True, demo=demo, plan_sha=sha, photons=native.PHOTONS, **plan)


def compile_delivery(app, data, poll=lambda: None, *, preview=False):
    from rt_delivery import Delivery
    plan, sha, demo, doses = _source(app, data["ref"])
    check(sha == data["plan_sha"], "计划版本已变化，请重新打开水箱模拟。")
    delivery = Delivery(plan, data["group"], data["beam"], data["spectrum"], poll)
    if preview:
        import rt_scope
        return delivery, demo, rt_scope.water_preview(plan, delivery.summary, doses)
    return delivery, demo


def _config(data, sha):
    cfg = dict(format=native.FORMAT, engine=data["engine"], spectrum=data["spectrum"],
               photons=data["photons"], seed=data["seed"], rays_sha256=sha)
    native.validate(cfg)
    return cfg


def _identity(data, demo, head):
    import numpy as np
    from rt_water_report import digest
    prov = records.provenance()
    return dict(demo=demo, head=head, settings={k: data[k] for k in RUN-{"ref"}},
                implementation=digest(prov), numpy=np.__version__, version=prov["version"])


def _runtime():
    import workbench
    args = workbench.command(None)
    args[-1] = "--rt-water-check"
    probe = subprocess.run(args, cwd=workbench.HOME, env=dict(os.environ, WSL_UTF8="1"),
                           stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                           stderr=subprocess.DEVNULL, timeout=45,
                           creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    check(probe.returncode == 0, "复用前未能核对本机运行库，请检查计算环境。")
    match = re.findall(rb"^WATER_RUNTIME ([0-9a-f]{64})\r?$", probe.stdout, re.M)
    return match[0].decode("ascii") if len(match) == 1 else None


class Lab:
    def __init__(self, app):
        self.app = app
        self.parent = app.root/"linac"
        self.busy = False
        self.task = None
        self.worker = None

    def _directory(self, create=False):
        if create:
            self.parent.mkdir(exist_ok=True)
        check(self.parent.is_dir() and not self.parent.is_symlink() and self.parent.resolve() == self.parent,
              "水箱数据需要独立的本机目录。")
        return self.parent

    def _rows(self):
        import rt_water_report as report
        if not self.parent.exists():
            return
        for item in sorted(self._directory().iterdir(), reverse=True):
            if not re.fullmatch(st.RUN_ID, item.name):
                continue
            try:
                root = records.folder(self.parent, item.name)
                if root.resolve() == root and (root/"complete.json").exists():
                    yield root, report.row(root)
            except (OSError, TypeError, ValueError, KeyError):
                continue

    def _find(self, key):
        root = records.folder(self._directory(), key)
        check(root.resolve() == root, "水箱记录目录无效。")
        return root

    def status(self):
        with self.app.lock:
            return dict(ok=True, busy=self.busy, task=self.task.copy() if self.task else None,
                        ready=self.app.environment["state"] == "ready",
                        other=bool(self.app.active or self.app.experiments.key
                                   or getattr(getattr(self.app,"influence",None),"busy",False)
                                   or self.app.picker["state"] == "open"))

    def action(self, data):
        op = data.get("action") if type(data) is dict else None
        keys = {"plan": {"ref"}, "preview": SELECTION, "start": RUN, "cancel": {"id"},
                "status": set(), "history": set(), "report": {"id"}, "volume": {"id", "arm"},
                "profiles": {"id", "arm", "depth_mm"}}
        check(type(op) is str and op in keys and set(data) == keys[op] | {"action"},
              "水箱模拟请求参数不正确。")
        if op == "status":
            return self.status()
        if op == "history":
            return dict(ok=True, history=[row for _, row in self._rows()])
        if op == "plan":
            return inspect(self.app, data["ref"])
        if op == "preview":
            delivery, demo, reference = compile_delivery(self.app, data, preview=True)
            return dict(ok=True, demo=demo, delivery=delivery.summary, reference=reference)
        if op == "start":
            return self.start(data)
        if op == "cancel":
            return self.cancel(data["id"])
        import rt_water_report as report
        root = self._find(data["id"])
        meta = report.load(root)
        if op == "profiles":
            import rt_water_profiles
            return rt_water_profiles.profiles(root, meta, data["arm"], data["depth_mm"])
        if op == "volume":
            grid = report.verified_grid(root, meta, data["arm"])
            return grid.read_bytes()
        return dict(ok=True, report=meta)

    def start(self, data):
        app = self.app
        _config(data, "0"*64)
        with app.lock:
            check(not self.busy and not app.active and not app.experiments.key and
                  not getattr(getattr(app,"influence",None),"busy",False) and
                  not app.stopping.is_set() and app.picker["state"] != "open",
                  "请先完成或取消当前任务。")
            check(app.environment["state"] == "ready", "请先检查计算环境。")
            # Verify selection synchronously, then compile once on the worker.
            from rt_delivery import select
            plan, sha, demo = _plan(app, data["ref"])
            check(data["plan_sha"] == sha, "水箱模拟所选计划已发生变化。")
            select(plan, data["group"], data["beam"])
            key = records.identifier()
            self.task = dict(id=key, state="running", detail="正在核对射束。", progress=0)
            self.busy = True
            try:
                self.worker = threading.Thread(target=self._run, args=(data, plan, demo),
                                               name="linac-water", daemon=False)
                self.worker.start()
            except Exception as exc:
                self.busy = False
                self.worker = None
                detail = "无法启动水箱模拟线程。请检查本机资源后重试。"
                self.task.update(state="error", detail=detail)
                app.last = time.monotonic()
                raise ValueError(detail) from exc
            return self.status()

    def cancel(self, key):
        with self.app.lock:
            check(self.busy and self.task["id"] == key and self.task["progress"] < 94,
                  "水箱任务已结束或正在保存。")
            self.task.update(state="cancelling", detail="正在停止水箱模拟。")
            root = self.parent/key
            if root.exists():
                root = self._find(key)
                if not (root/"cancel.request").exists():
                    st.write(root/"cancel.request", b"cancel\n")
            return self.status()

    def _run(self, data, plan, demo):
        import workbench
        app = self.app
        task = self.task
        rays = None
        result = dict(state="error", detail="水箱模拟提前退出。")
        started = time.monotonic()

        def advance(value=None, detail=None):
            with app.lock:
                if task["state"] == "cancelling":
                    raise workbench.Cancelled()
                if value is not None:
                    task.update(progress=value, detail=detail)

        def progress(n, text):
            # WSL handles process-group cancellation via cancel.request.
            with app.lock:
                if task["state"] != "cancelling":
                    task.update(progress=16+int(n*.96), detail=text)

        try:
            import rt_water_report as report
            from rt_delivery import Delivery
            delivery = Delivery(plan, data["group"], data["beam"], data["spectrum"], advance)
            info = _identity(data, demo, delivery.head.description())
            key = report.digest(info)
            found = None
            advance(3, "正在查找相同计划与种子的已完成记录。")
            current = None
            for existing, row in self._rows():
                if row["key"] != key:
                    continue
                if current is None:
                    current = _runtime()
                    if not current:
                        break
                try:
                    saved = report.load(existing, verify_grids=True)
                    if saved.get("runtime") == current:
                        found = existing.name
                        break
                except (OSError, ValueError, KeyError, TypeError):
                    pass
            advance()
            if found:
                advance(94, "正在打开已复核的水箱结果。")
                result = dict(state="complete", progress=100, result=found, reused=True,
                              detail="已复用相同条件的水箱结果。")
            else:
                parent = self._directory(create=True)
                need = 48*data["photons"]+len(native.ENGINES[data["engine"]])*8*native.BINS**3
                check(shutil.disk_usage(parent).free > need+128*1024**2, "本机空间不足以生成水箱入射记录。")
                root = parent/task["id"]
                root.mkdir()
                rays = root/"water.rays"
                source = delivery.write_source(rays, data["photons"], data["seed"],
                       lambda n: advance(4+int(n*11/data["photons"]), "正在采样动态开口和入射方向。"))
                cfg = _config(data, source["rays_sha256"])
                st.write(root/"request.json", cfg)
                advance(16, "正在连接本机输运引擎。")
                workbench.launch(root, progress, water=True)
                advance(90, "正在核对入射光子、能谱和能量。")
                meta = report.collect(root, cfg, delivery.summary, source, info)
                advance(94, "正在保存三维水箱结果。")
                signature = st.read(records.regular(root/"runtime.json"))["signature"]
                check(re.fullmatch("[a-f0-9]{64}", signature), "水箱计算程序标识有误。")
                meta["runtime"] = signature
                report.save(root, meta)
                result = dict(state="complete", progress=100, result=root.name, reused=False,
                              detail="水箱计算完成，入射记录和能量已核对。")
        except workbench.Cancelled:
            result = dict(state="cancelled", detail="已取消水箱模拟。")
        except Exception as exc:
            result = dict(state="error", detail=workbench.error_text(exc))
        finally:
            if rays is not None:
                try:
                    if not rays.is_symlink() and rays.resolve() == rays:
                        rays.unlink(missing_ok=True)
                except OSError:
                    result["cleanup_warning"] = "临时入射文件仍在本地任务目录中。"
            with app.lock:
                task.update(result, elapsed_s=round(time.monotonic()-started, 2))
                self.busy = False
                app.last = time.monotonic()
