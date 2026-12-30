"""Loopback-only desktop UI. Never serve a user-supplied path."""
from __future__ import annotations

import argparse
import contextlib
import hashlib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import re
import secrets
import sys
import threading
import time
import webbrowser

import display
import dosegrid
import geometry as geo
from research import repeatability
import records
import settings as st
from settings import check, read
from ui import ASSETS
from ui.device_stats import GpuSampler
from workbench import Studio, error_text

HOST = "127.0.0.1"


def parse(body):
    def unique(items):
        d = dict(items)
        check(len(items) == len(d), "提交内容含重复字段。")
        return d
    def invalid_number(_):
        raise ValueError("输入值必须是有限数。")
    try:
        obj = json.loads(body.decode("utf-8"), object_pairs_hook=unique, parse_constant=invalid_number)
    except (UnicodeError, ValueError, RecursionError, OverflowError):
        raise ValueError("提交内容有误，请检查输入。") from None
    check(type(obj) is dict, "只接受一组任务选项。")
    return obj


def grid_preview(app, data):
    """Read only the selected case's verified geometry and packed ROI mask."""
    import numpy as np
    check(set(data) in ({"case_id", "dose_grid", "engine"},{"case_id","dose_grid","engine","config"}) and
          type(data["case_id"]) is str and re.fullmatch(st.CASE_ID, data["case_id"]) and
          data["engine"] in ("cpu", "gpu", "pair"), "网格预览参数有误。")
    key = data["case_id"]
    entry = app.case(key)
    root = records.folder(app.cases, key, st.CASE_ID)
    header = records.regular(root / "case.json")
    check(entry["digest"] == st.sha(header), "病例信息已改变，请重新选择。")
    case = read(header)
    g = geo.validate(case.get("geometry"))
    spec = dosegrid.describe(g, data["dose_grid"])
    cost = dosegrid.estimate(g, spec, 2 if data["engine"] == "pair" else 1)
    path = records.regular(root / "gtv.bits")
    check(path.stat().st_size == geo.mask_bytes(g) and st.sha(path) == case["hashes"]["gtv.bits"],
          "靶区掩膜与原始病例不一致。")
    bits = np.fromfile(path, dtype="u1")
    mask = np.unpackbits(bits, bitorder="little", count=geo.count(g)).reshape(geo.shape(g)).view(bool)
    result = {"ok": True, "grid": spec, "resources": cost, "coverage": dosegrid.coverage(g, spec, mask)}
    if case.get("structures"):
        import structures
        result["structures"] = structures.preview(root, g, spec, case["structures"])
    if "config" in data:
        import scoring,study_regions
        cfg=st.validated(data["config"],app.cases)
        check(cfg.get("case_id")==key and cfg["engine"]==data["engine"]
              and cfg.get("scoring",{}).get("grid")==data["dose_grid"],"保存预览和计分网格不一致。")
        dosegrid.verify_capacity(scoring.estimate(g,cfg)["analysis_bytes"],
                                 dosegrid.available_memory(),"网格分析内存")
        ctx=study_regions.Context(app.cases,cfg)
        if st.regional_precision(cfg):
            import lattice_precision_online
            result["regional"]=lattice_precision_online.estimate(ctx)
        result.update(scoring=ctx.cost,unavailable=sum(
            r.meta["state"]!="full" and r.meta["limit"] is not None for r in ctx.regions))
    return result


def change(app, action, data):
    if action == "influence":
        return app.influence.action(data)
    if action == "experiments":
        import experiment_queue
        return experiment_queue.action(app,data)
    if action == "layout":
        import layout_api
        return layout_api.action(app,data)
    if action == "grid-preview":
        if isinstance(data.get("config"),dict) and "plan" in data["config"]:
            import layout_api
            data=dict(data,config=layout_api.restored(app,data["config"]))
        return grid_preview(app, data)
    if action == "run":
        if "plan" in data:
            import layout_api
            data=layout_api.restored(app,data)
        return {"ok": True, "id": app.run(data)}
    if action in ("open", "cancel", "pause", "resume"):
        check(set(data) == {"id"} and type(data["id"]) is str and re.fullmatch(st.RUN_ID, data["id"]),
              "任务编号格式错误。")
        if action in ("pause","resume"):
            (app.pause if action=="pause" else app.resume)(data["id"])
            return {"ok":True,"id":data["id"]}
        elif action == "cancel":
            app.cancel(data["id"])
        else:
            path = app.completed(data["id"], require=False)
            check(os.name == "nt", "请从 Windows 打开目录。")
            os.startfile(str(path))
    elif action in ("doctor", "quit", "import"):
        check(not data, "该操作不接受参数。")
        if action == "doctor":
            app.doctor()
        elif action == "import":
            app.select_case()
        else:
            app.stop()
    else:
        raise ValueError("未知操作。")
    return {"ok": True}


def case_files(directory):
    files = [directory / key for key in ("case.json", *records.anatomy.FILES)]
    files.extend(sorted(directory.glob("roi-*.bits")))
    import calibration
    files.extend(directory / key for key in calibration.FILES if (directory / key).exists())
    return files


def signature(folder, cases, cfg):
    files = [folder / key for key in ("measurement.json", "request.json", "report.html", records.RECEIPT)]
    files += [folder / (key + ".f32") for key in st.modes(cfg)]
    if "scoring" in cfg:
        files+=list(records.recorded_paths(folder,cfg))
    if "dose_grid" in cfg:
        files.append(folder / "dose-grid-mass.f64")
        files += [folder / arm / name for arm in st.modes(cfg)
                  for name in ("dose-grid.json", "dose-grid-energy.f64", "dose-grid.f32", "run.log")]
    if cfg["phantom"] == "case":
        path = records.folder(cases, cfg["case_id"], st.CASE_ID)
        files += case_files(path)
    return tuple((s.st_size, s.st_mtime_ns, s.st_ino) for s in (records.regular(f).stat() for f in files))


class ResultView:
    """One verified memory-mapped result at a time. Revalidate after changes."""
    def __init__(self, app):
        self.app = app
        self.lock = threading.Lock()
        self.images = None
        self.stamp = None
        self.preview = self.image_stamp = None

    def preview_at(self, key, cell, plan=None):
        d = records.folder(self.app.cases, key, st.CASE_ID)
        entry = self.app.case(key)
        with self.lock:
            files = case_files(d)
            mark = (key, entry["digest"], tuple((s.st_size, s.st_mtime_ns, s.st_ino)
                                     for s in (records.regular(f).stat() for f in files)))
            if self.image_stamp != mark:
                self.preview = display.Preview(d, entry["digest"])
                self.image_stamp = mark
            p = self.preview
        return p.render(cell,plan) if plan is not None else p.render(cell)

    def resolve(self, key):
        folder = self.app.completed(key)
        with self.lock:
            cases = self.app.cases
            cfg = st.validated(read(records.regular(folder / "request.json")), cases)
            stamp = key, signature(folder, cases, cfg)
            if self.stamp != stamp:
                m = records.verify(folder, cases)
                if "scoring" in cfg:
                    import study_report
                    images = study_report.Images(folder, cases, m)
                else:
                    images = display.Images(folder, cases, m)
                check(stamp == (key, signature(folder, cases, cfg)), "读取期间任务文件发生改变。")
                self.stamp, self.images = stamp, images
            return folder, self.images


class LocalServer(ThreadingHTTPServer):
    allow_reuse_address = False
    request_queue_size = 20
    daemon_threads = True

    def __init__(self, app):
        super().__init__((HOST, 0), Handler)
        self.timeout = .35
        self.app = app
        self.view = ResultView(app)
        self.gpu = GpuSampler()
        self.repeat_lock = threading.Lock()
        import review_data
        self.review = review_data.Review(app, signature)
        self.host = HOST + ":" + str(self.server_port)
        self.origin = "http://" + self.host
        self.prefix = "/" + secrets.token_urlsafe(32) + "/"
        self.url = self.origin + self.prefix

    def handle_error(self, request, client_address):
        # Browser may close an open slice request. Never log a capability URL.
        return

    def serve(self, idle=1200):
        while not self.app.stopping.is_set():
            self.handle_request()
            if self.app.idle(idle):
                self.app.stop()


class Handler(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.0"
    server_version = "LatticeGPU"
    sys_version = ""
    timeout = 15

    def log_message(self, format, *args):
        return

    def output(self, body, mime, code=200, *, report=False):
        self.headers_for(mime,len(body),code,report=report)
        self.wfile.write(body)

    def headers_for(self,mime,length,code=200,*,report=False,download=None):
        self.send_response(code)
        self.send_header("Content-Type", mime)
        self.send_header("Content-Length", str(length))
        if download:self.send_header("Content-Disposition",f'attachment; filename="{download}"')
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "same-origin")
        self.send_header("X-Frame-Options", "DENY")
        self.send_header("Cross-Origin-Resource-Policy", "same-origin")
        self.send_header("Cross-Origin-Opener-Policy", "same-origin")
        self.send_header("Permissions-Policy", "camera=(), microphone=(), geolocation=()")
        script = "'unsafe-inline'" if report else "'self'"
        self.send_header("Content-Security-Policy", "default-src 'none'; script-src " + script +
                         "; style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; "
                         "connect-src 'self' blob:; base-uri 'none'; form-action 'none'; "
                         "frame-ancestors 'none'; object-src 'none'")
        self.end_headers()

    def json(self, value, code=200):
        self.output(json.dumps(value, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode("utf-8"),
                    "application/json; charset=utf-8", code)

    def allowed(self):
        h, s = self.headers, self.server
        if (self.client_address[0] != HOST or h.get_all("Host") != [s.host] or
                not self.path.startswith(s.prefix) or len(self.path) > 240 or
                h.get_all("Transfer-Encoding") or h.get("Sec-Fetch-Site", "none") not in ("same-origin", "none")):
            return False
        if "Origin" in h and h.get_all("Origin") != [s.origin]:
            return False
        if self.command == "POST" and h.get_all("Origin") != [s.origin]:
            return False
        return True

    def do_GET(self):
        self.dispatch(False)

    def do_POST(self):
        self.dispatch(True)

    def dispatch(self, post):
        try:
            if not self.allowed():
                return self.json({"error": "请从本机工作台打开。"}, 403)
            path = self.path[len(self.server.prefix):]
            app = self.server.app
            if (post or path.startswith("api/") or "/plane/" in path) and self.headers.get_all("X-Lattice") != ["1"]:
                return self.json({"error": "请求来自未知页面。"}, 403)
            app.tick()
            if post:
                if (len(self.headers.get_all("Content-Length", [])) != 1 or
                        self.headers.get_content_type() != "application/json"):
                    return self.json({"error": "请求格式错误。"}, 400)
                raw = self.headers["Content-Length"]
                limit=1_048_576 if path in ("api/layout","api/run","api/grid-preview","api/experiments","api/beam-evidence","api/influence") else 32768
                check(re.fullmatch(r"[0-9]{1,7}", raw) and 2 <= int(raw) <= limit, "提交的参数不完整或太长。")
                if path == "api/lattice":
                    # Serve a derived report only on a deliberate same-origin
                    # request. Never rewrite a signed historical report.
                    import lattice_analysis
                    data = parse(self.rfile.read(int(raw)))
                    check(type(data) is dict and set(data) == {"id"}
                          and type(data["id"]) is str and re.fullmatch(st.RUN_ID, data["id"]),
                          "晶格分析需要一份已完成的计分记录。")
                    with self.server.repeat_lock:
                        folder = app.completed(data["id"])
                        result = lattice_analysis.analyze(folder)
                        csv = lattice_analysis.profile_csv(result)
                    return self.json({"result": result, "csv": csv})
                if path == "api/report":
                    import report_data
                    data = parse(self.rfile.read(int(raw)))
                    check(isinstance(data, dict) and type(data.get("id")) is str
                          and re.fullmatch(st.RUN_ID, data["id"]), "模拟记录编号无效。")
                    with self.server.repeat_lock:
                        folder, images = self.server.view.resolve(data["id"])
                        check(hasattr(images, "detail_ids"), "这份报告没有独立计分数据。")
                        if data.get("action") == "open":
                            import study_report
                            check(set(data) == {"action", "id"}, "报告打开参数无效。")
                            result = study_report.fields(folder, app.cases, images.record, live_images=images)
                        else:
                            result = report_data.query(images, data)
                    if isinstance(result, bytes):
                        return self.output(result, "application/octet-stream")
                    return self.json(result)
                if path == "api/beam-evidence":
                    import rt_evidence
                    data = parse(self.rfile.read(int(raw)))
                    return self.json(rt_evidence.request(data))
                if path == "api/linac":
                    data = parse(self.rfile.read(int(raw)))
                    if type(data) is dict and data.get("action") in ("status", "cancel"):
                        return self.json(app.linac.action(data))
                    with self.server.repeat_lock:
                        result = app.linac.action(data)
                    if isinstance(result, bytes):
                        return self.output(result, "application/octet-stream")
                    return self.json(result)
                if path == "api/hospital":
                    import rt_api
                    data = parse(self.rfile.read(int(raw)))
                    with self.server.repeat_lock:
                        result = rt_api.action(app, data, self.server.review)
                    if isinstance(result, (bytes, memoryview)):
                        return self.output(result, "application/octet-stream")
                    return self.json(result)
                if path == "api/evaluation":
                    from ui.eval import data as evaluation
                    data = parse(self.rfile.read(int(raw)))
                    with self.server.repeat_lock:
                        result = evaluation.process(self.server.review, data)
                    if isinstance(result, (bytes, memoryview)):
                        return self.output(result, "application/octet-stream")
                    return self.json(result)
                if path == "api/review":
                    data = parse(self.rfile.read(int(raw)))
                    with self.server.repeat_lock:
                        result = self.server.review.process(data)
                    if isinstance(result, bytes):
                        return self.output(result, "application/octet-stream")
                    return self.json(result)
                action = re.fullmatch(r"api/(run|pause|resume|cancel|open|doctor|quit|import|grid-preview|layout|experiments|influence)", path)
                check(action, "未知操作。")
                result = change(app, action[1], parse(self.rfile.read(int(raw))))
                return self.json(result)
            volume = re.fullmatch("api/layout-volume/("+st.CASE_ID+")/([0-9]{1,5})",path)
            if volume:
                import layout_api
                ctx=layout_api.context(app,volume[1],browse=True)
                data=layout_api.view(app,ctx,part=int(volume[2]))
                return self.output(data,"application/octet-stream")
            if path == "api/state":
                return self.json(dict(app.snapshot(), gpu=self.server.gpu.snapshot()))
            if path in ASSETS:
                f, kind = ASSETS[path]
                return self.output(f.read_bytes(), kind)
            planned=re.fullmatch("cases/("+st.CASE_ID+")/plan/(p[0-9a-f]{16})/([0-9]{1,8})/z/([0-9]{1,6})[.]png",path)
            if planned:
                import layout_api,layout_store
                ctx=layout_api.context(app,planned[1])
                plan=layout_store.load(ctx,planned[2],int(planned[3]))
                return self.output(self.server.view.preview_at(planned[1],int(planned[4]),plan),"image/png")
            viewer = re.fullmatch("cases/(" + st.CASE_ID + ")/(?:plan/(p[0-9a-f]{16})/([0-9]{1,8})/)?view[.]html", path)
            if viewer:
                import ct_viewer
                entry = app.case(viewer[1])
                d = records.folder(app.cases, viewer[1], st.CASE_ID)
                check(entry["digest"] == st.sha(records.regular(d / "case.json")), "病例项目已改变。")
                plan = None
                if viewer[2]:
                    import layout_api, layout_store
                    ctx = layout_api.context(app,viewer[1])
                    plan = layout_store.load(ctx,viewer[2],int(viewer[3]))
                page = ct_viewer.from_case(d,plan).html()
                return self.output(page, "text/html; charset=utf-8", report=True)
            axial = re.fullmatch("cases/(" + st.CASE_ID + ")/z/([0-9]{1,6})[.]png", path)
            if axial:
                return self.output(self.server.view.preview_at(axial[1], int(axial[2])), "image/png")
            img = re.fullmatch("cases/(" + st.CASE_ID + ")/preview[.]png", path)
            if img:
                entry = app.case(img[1])
                d = records.folder(app.cases, img[1], st.CASE_ID)
                check(entry["digest"] == st.sha(records.regular(d / "case.json")), "病例项目已改变。")
                data = records.regular(d / "preview.png").read_bytes()
                check(hashlib.sha256(data).hexdigest() == read(d / "case.json")["hashes"]["preview.png"],
                      "预览图已改变。")
                return self.output(data, "image/png")
            experiment=re.fullmatch("experiments/("+st.RUN_ID+")/(summary[.](html|csv|json))",path)
            if experiment:
                import experiment_queue
                content=experiment_queue.document(app,experiment[1],experiment[2])
                mime=dict(html="text/html",csv="text/csv",json="application/json")[experiment[3]]
                return self.output(content,mime+"; charset=utf-8",report=experiment[3]=="html")
            group = re.fullmatch("compare/(" + st.RUN_ID + "(?:," + st.RUN_ID + "){1,5})[.]html", path)
            if group:
                keys = group[1].split(",")
                for key in keys:
                    app.completed(key)
                # One revalidation at a time bounds memory on a desktop.
                with self.server.repeat_lock:
                    results = repeatability.compare(app.root, keys)
                    body = repeatability.render(results)
                return self.output(body, "text/html; charset=utf-8", report=True)
            lattice = re.fullmatch("results/("+st.RUN_ID+")/lattice[.]html", path)
            if lattice:
                import lattice_analysis
                app.completed(lattice[1])
                return self.output(lattice_analysis.web_shell(), "text/html; charset=utf-8", report=True)
            volume=re.fullmatch("results/("+st.RUN_ID+")/dose[.]npz",path)
            if volume:
                import shutil,tempfile,volume_export
                folder=app.completed(volume[1])
                with self.server.repeat_lock,tempfile.TemporaryFile(dir=app.results) as temp:
                    size=volume_export.export(temp,folder,app.cases)
                    temp.seek(0)
                    self.headers_for("application/octet-stream",size,download="dose-"+volume[1]+".npz")
                    shutil.copyfileobj(temp,self.wfile,length=1048576)
                return
            page = re.fullmatch("results/(" + st.RUN_ID + ")/((?:report|comparison)[.]html|plane/((?:raw-|detail-)?(?:xy|xz|yz))/([0-9]{1,6}))", path)
            if page:
                if page[2] == "comparison.html":
                    import study_report
                    app.completed(page[1])
                    return self.output(study_report.render(), "text/html; charset=utf-8", report=True)
                d, images = self.server.view.resolve(page[1])
                if page[3]:
                    if page[3].startswith("detail-"):
                        check(hasattr(images, "detail_ids"), "此结果没有高分辨率切片。")
                        return self.output(images.bytes(page[3][7:], int(page[4]), detail=True),
                                           "application/octet-stream")
                    if page[3].startswith("raw-"):
                        check(hasattr(images,"raw"),"此结果不使用独立计分切片。")
                        return self.output(images.raw(page[3][4:],int(page[4])),"application/octet-stream")
                    return self.output(images.bytes(page[3], int(page[4])), "application/octet-stream")
                data = records.regular(d / "report.html").read_bytes()
                check(hashlib.sha256(data).hexdigest() == read(d / records.RECEIPT)["files"]["report.html"],
                      "报告已经变更。")
                return self.output(data, "text/html; charset=utf-8", report=True)
            return self.json({"error": "本机没有这个页面。"}, 404)
        except (ConnectionError, TimeoutError):
            return
        except (ValueError, TypeError, OverflowError, KeyError, IndexError) as exc:
            self.json({"error": error_text(exc)}, 400)
        except Exception as exc:
            self.json({"error": error_text(exc)}, 500)


@contextlib.contextmanager
def exclusive(root):
    """A second double-click should bring back the current window."""
    path = root / ".studio-lock"
    if path.exists():
        records.regular(path)
    with path.open("a+b") as lock:
        if lock.tell() == 0:
            lock.write(b" ")
            lock.flush()
        lock.seek(0)
        try:
            if os.name == "nt":
                import msvcrt
                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            yield False
        else:
            yield True


def browser(url):
    check(re.fullmatch(r"http://127[.]0[.]0[.]1:[0-9]{2,5}/[a-zA-Z0-9_-]{43}/", url), "工作台地址无效。")
    if os.name == "nt":
        os.startfile(url)
    else:
        webbrowser.open(url, new=2)


def main():
    parser = argparse.ArgumentParser(description="晶格放疗工作台")
    parser.add_argument("--no-browser", action="store_true", help="只启动本机服务")
    args = parser.parse_args()
    root = records.initialize(records.private_dir())
    session = root / ".studio-session"
    with exclusive(root) as owner:
        if not owner:
            for _ in range(40):
                if session.is_file():
                    url = records.regular(session).read_text(encoding="ascii")
                    if not args.no_browser:
                        browser(url)
                    print("本机工作台已经启动。", flush=True)
                    return 0
                time.sleep(.1)
            print("本机工作台正在初始化，请稍后再试。", flush=True)
            return 1
        if session.exists():
            records.regular(session)
            session.unlink()
        print("正在核对病例和本地记录。请保留此窗口。", flush=True)
        app = Studio(root)
        with LocalServer(app) as httpd:
            st.write(session, httpd.url.encode("ascii"))
            try:
                app.doctor()
                if not args.no_browser:
                    browser(httpd.url)
                print("工作台已启动，仅本机可见。", flush=True)
                print("浏览器未打开时，请复制以下本机地址到 Edge 或 Chrome。", flush=True)
                print(httpd.url, flush=True)
                print("运行时请保留本窗口。退出请用工作台右上方按钮。", flush=True)
                try:
                    httpd.serve()
                except KeyboardInterrupt:
                    if app.linac.busy:
                        app.linac.worker.join()
                    if app.influence.busy:
                        app.influence.worker.join()
                    if app.active:
                        print("正在等待当前计算保存。", flush=True)
                        app.worker.join()
                return 0
            finally:
                if session.exists() and records.regular(session).read_bytes() == httpd.url.encode("ascii"):
                    session.unlink()


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as problem:
        print(error_text(problem), file=sys.stderr, flush=True)
        raise SystemExit(1)
