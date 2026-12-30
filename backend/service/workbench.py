"""One local simulation at a time, controlled from the Windows application.

WSL receives only a known command and a newly allocated directory. It does
not read CT pixel data or the RT structure, only a verified material map.
"""
from __future__ import annotations

import contextlib
import errno
import json
import sys
import os
from pathlib import Path
import re
import subprocess
import threading
import time
import traceback

import measure
import longjob
import records
import settings as st
from settings import check, read, sha

HOME = Path(__file__).resolve().parent
DISTRIBUTION = "G4-Ubuntu"


class Cancelled(Exception):
    pass


def wsl_path(path):
    p = path.resolve()
    if os.name != "nt":
        return p.as_posix()
    check(re.fullmatch("[A-Za-z]:", p.drive) and not re.search(r"[\r\n]", str(p)),
          "程序和数据目录均需保存在本机磁盘。")
    return "/mnt/" + p.drive[0].lower() + "/" + p.relative_to(p.anchor).as_posix()


def runtime_dir():
    configured = os.environ.get("LATTICE_RUNTIME")
    if configured:
        path = Path(configured)
        check(path.is_absolute(), "LATTICE_RUNTIME 请使用本机的绝对路径。")
        return path.resolve()
    return HOME.parent.parent / "LatticeGPURuntime"


def command(path=None):
    runtime = os.environ.get("LATTICE_RUNTIME", "")
    if runtime.startswith("/") and not runtime.startswith("//"):
        check(not re.search(r"[\r\n\x00:;]", runtime) and ".." not in runtime.split("/"),
              "请使用规范的 WSL 运行库路径。")
    else:
        runtime = wsl_path(runtime_dir())
    args = ["env", "LATTICE_RUNTIME=" + runtime, "bash", "run.sh"]
    args += ["--doctor"] if path is None else ["--job", wsl_path(path)]
    if os.name != "nt":
        return args
    wsl = Path(os.environ["SystemRoot"]) / "System32" / "wsl.exe"
    check(wsl.is_file(), "找不到 Windows 的 WSL 组件。")
    distro = os.environ.get("LATTICE_WSL") or DISTRIBUTION
    check(re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9._-]{0,127}", distro), "请检查 WSL 发行版名称。")
    return [str(wsl), "-d", distro, "-u", "root", "--cd", wsl_path(HOME), "--exec", *args]


class _CTSession:
    """One WSL driver per job, with at most one uncommitted successor."""
    driver_mode = "--session"
    proc = None
    queued = None

    def __enter__(self):
        return self

    def __call__(self, path, report, following=None):
        return launch(path, report, self, following)

    def start(self, path, env, following=None):
        if following is not None:
            check(following.parent==path.parent and following!=path and
                  re.fullmatch(st.RUN_ID,following.name),"预备计算目录无效。")
        messages=[]
        if self.proc is None:
            args = command(path)
            args[-2] = self.driver_mode
            self.proc = subprocess.Popen(args, cwd=HOME, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                         stderr=subprocess.STDOUT, env=env,
                                         creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
            self.parent = path.parent
        else:
            check(path.parent==self.parent and re.fullmatch(st.RUN_ID,path.name),
                  "常驻进程不能跨任务使用。")
            if self.queued is None:
                messages.append(path.name)
            else:
                check(self.queued==path,"已排队计算的任务次序改变。")
        # Each request grants permission for only ONE advance. The next
        # grant is sent after the previous checkpoint becomes durable.
        self.queued=following
        messages.append(following.name if following else "WAIT")
        self.proc.stdin.write(("\n".join(messages)+"\n").encode("ascii"))
        self.proc.stdin.flush()
        return self.proc

    def __exit__(self, kind, value, tb):
        self.finish(kind is None)

    def finish(self, check_exit=True):
        if self.proc:
            with self.proc as proc:
                self.proc=None
                proc.communicate()
                if check_exit:
                    check(proc.returncode==0,"常驻 GPU 进程没有正常退出。")


def launch(path, report, session=None, following=None, *, water=False):
    """Stream only progress emitted by our own driver. Keep stderr local."""
    error = ""
    progress = -1
    env = dict(os.environ, WSL_UTF8="1", PYTHONUTF8="1")
    with contextlib.ExitStack() as stack:
        sink = err = None
        if path:
            sink = stack.enter_context((path / "driver.log").open("xb", buffering=0))
            err = stack.enter_context((path / "driver-errors.log").open("xb", buffering=0))
        args = None if session else command(path)
        if water:
            check(not session and path and path.parent.name == "linac" and args[-2] == "--job",
                  "水箱任务目录有误。")
            args[-2] = "--rt-water"
        p = session.start(path, env, following) if session else stack.enter_context(subprocess.Popen(
            args, cwd=HOME, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
            stderr=err or subprocess.DEVNULL, env=env, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)))
        for line in p.stdout:
            if sink:
                sink.write(line)
            text = line.decode("utf-8", "replace").strip()
            if session and text.startswith("FIELD_DONE "):
                check(text=="FIELD_DONE "+path.name,"显卡返回的任务次序有误。")
                break
            m = re.fullmatch(r"PROGRESS ([0-9]{1,2}) (.{1,512})", text)
            if m:
                value = int(m[1])
                if 0 <= value <= 76 and value >= progress:
                    report(value, m[2])
                    progress = value
            elif text.startswith("ERROR "):
                error = text[6:480]
        else:
            if session and not error:
                error="常驻进程未返回完整的本轮记录。"
        code = 0 if session else p.wait()
    if path and ((path / "cancel.request").exists() or
                 path.parent.name == "staging" and (path.parent.parent / "cancel.request").exists()):
        raise Cancelled()
    check(not error and code == 0 and progress == 76,
          error or "WSL 计算环境没有返回完整记录。请检查所选 WSL 发行版和项目配置。")


launch.ct_session = _CTSession


def desktop_driver(cfg,*,environment=None):
    mode=st.ct_acceleration(cfg)
    if not mode:
        return launch

    class AcceleratedSession(_CTSession):
        driver_mode="--session-"+mode

    AcceleratedSession.environment=environment
    def submit(*args):
        raise ValueError("原生 CT 加速需要常驻计算进程。")
    submit.ct_session=AcceleratedSession
    return submit


def error_text(exc):
    if isinstance(exc, ValueError):
        content = str(exc)
        if re.search(r"[\u4e00-\u9fff]", content) and len(content) <= 512:
            return content
    if isinstance(exc, OSError) and exc.errno == errno.ENOSPC:
        return "本机剩余空间不足。已保留已有数据。"
    if isinstance(exc, PermissionError):
        return "无法读取程序或写入任务目录，请检查目录和权限。"
    if isinstance(exc, MemoryError):
        return "内存不足，请关闭其他大型程序后重试。"
    return "未能完成检查。请查看任务目录中的本地记录。"


class Studio:
    def __init__(self, root):
        self.root = records.initialize(root)
        self.results = self.root / "results"
        self.cases = self.root / "cases"
        self.lock = threading.RLock()
        self.entries, self.invalid = records.catalog(self.cases)
        self.history = records.read_history(self.results, self.cases)
        self.active = self.worker = None
        self.eta_at = None
        self.picker = dict(serial=0, state="idle", id="", message="")
        self.environment = dict(state="waiting", message="正在连接本机计算环境。")
        self.stopping = threading.Event()
        self.last = time.monotonic()
        from experiment_queue import Manager
        self.experiments=Manager(self)
        from rt_water import Lab
        self.linac = Lab(self)
        from influence_api import Study
        self.influence = Study(self)

    def snapshot(self):
        with self.lock:
            default = dict(st.BASE)
            if self.entries:
                chosen = self.entries[0]
                default.update(phantom="case", layout="custom", case_id=chosen["id"], points=chosen["points"])
            running=self.active.copy() if self.active else None
            if running and self.eta_at is not None and running.get("live"):
                seconds=round(self.eta_at-time.monotonic())
                running["live"]=dict(running["live"],eta_s=seconds if seconds>0 else None)
            return dict(cases=self.entries, defaults=default, history=self.history[:],
                        flight_capabilities=st.flight_capabilities(),
                        presets=st.PRESETS, output=str(self.results.resolve()),
                        running=running,experiment=self.experiments.current,
                        linac=self.linac.task.copy() if self.linac.busy else None,
                        influence=self.influence.task.copy() if self.influence.busy else None,
                        environment=self.environment.copy(), invalid=self.invalid, version=st.VERSION,
                        picker=self.picker.copy(), report_view=True)

    def tick(self):
        with self.lock:
            self.last = time.monotonic()

    def idle(self, timeout):
        with self.lock:
            return (not self.linac.busy and not self.influence.busy and not self.active and not self.experiments.key and self.environment["state"] != "checking" and self.picker["state"] != "open"
                    and time.monotonic() - self.last > timeout)

    def case(self, key):
        with self.lock:
            entry = next((q for q in self.entries if q["id"] == key), None)
        check(entry, "本机没有这一病例。")
        return entry

    def completed(self, key, *, require=True):
        with self.lock:
            job = next((j for j in self.history if j["id"] == key), None)
            check(job and (not require or job["state"] == "complete"), "任务尚未完成或记录不存在。")
        return records.folder(self.results, key)

    def doctor(self):
        with self.lock:
            check(not self.linac.busy and not self.influence.busy and not self.stopping.is_set() and not self.experiments.key and self.active is None and
                  self.environment["state"] != "checking" and self.picker["state"] != "open", "正在执行其他操作。")
            self.environment = dict(state="checking", message="正在核对 Windows 和 WSL 计算环境。")
            try:
                self.doctor_thread = threading.Thread(target=self._doctor, daemon=True, name="doctor")
                self.doctor_thread.start()
            except Exception:
                # The initial probe also runs before the HTTP server starts.
                # Leave browsing and a manual retry available in that case.
                self.doctor_thread = None
                self.environment.update(state="error", message="无法启动环境检查线程。请检查本机资源后重新检查。")
                self.tick()

    def _doctor(self):
        gpu = []
        def notify(value, detail):
            if value == 5:
                gpu.append(detail)
            with self.lock:
                self.environment["message"] = detail
        try:
            launch(None, notify)
            entries, invalid = records.catalog(self.cases)
            message = "".join(gpu) + "已检查 Geant4 11.4.3、Celeritas 0.7.1、CT 体素库、数据集和能谱。"
            if invalid:
                message += f"有 {invalid} 个本机项目未通过核对，已跳过。"
            with self.lock:
                self.entries, self.invalid = entries, invalid
                self.environment = dict(state="ready", message=message)
        except Exception as exc:
            with self.lock:
                self.environment = dict(state="error", message=error_text(exc))
        finally:
            self.tick()

    def select_case(self):
        with self.lock:
            check(not self.linac.busy and not self.influence.busy and not self.stopping.is_set() and not self.experiments.key and not self.active and self.picker["state"] != "open"
                  and self.environment["state"] != "checking", "正在执行其他操作。")
            self.picker = dict(serial=self.picker["serial"] + 1, state="open", id="",
                               message="请选择病例文件夹，软件会自动扫描 CT 和放疗对象。")
            try:
                self.import_thread = threading.Thread(target=self._import, name="importer", daemon=False)
                self.import_thread.start()
            except Exception as exc:
                self.import_thread = None
                message = "无法启动影像导入线程。请检查本机资源后重试。"
                self.picker.update(state="error", message=message)
                self.tick()
                raise ValueError(message) from exc

    def _import(self):
        try:
            proc = subprocess.run([sys.executable, "-s", "-B", "-X", "utf8", str(HOME / "import_case.py")],
                                  cwd=HOME, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                  stderr=subprocess.DEVNULL, env=dict(os.environ, LATTICE_DATA=str(self.root)),
                                  creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            check(proc.returncode == 0, "无法打开导入窗口，请检查本机的 Tk 组件。")
            result = json.loads(proc.stdout) if proc.stdout.strip() else None
            entries, invalid = records.catalog(self.cases)
            key = result["id"] if result else ""
            if result:
                check(any(c["id"] == key and len(c["points"]) == result["count"] for c in entries),
                      "新项目没有通过复核。")
            with self.lock:
                self.entries, self.invalid = entries, invalid
                self.picker.update(state="ready" if result else "closed", id=key,
                                   message=("未找到 RTSTRUCT，当前仅可浏览 CT。" if
                                            any(c.get("read_only") and c["id"]==key for c in entries)
                                            else "影像已核对，已进入晶格布点三视图。") if result else "已关闭导入窗口。")
        except Exception as exc:
            with self.lock:
                self.picker.update(state="error", message=error_text(exc))
        finally:
            self.tick()

    def run(self, cfg):
        # Share the registration lock with batch preview/create. A full
        # readback of a previous result must not hold the UI state lock.
        with self.experiments.preparing:
            return self._submit_or_reuse(cfg)

    def _submit_or_reuse(self, cfg):
        with self.lock:
            check(not self.linac.busy and not self.influence.busy and not self.stopping.is_set() and not self.experiments.key and not self.active, "已有任务在运行，请稍候。")
            check(self.picker["state"] != "open", "请先完成影像导入。")
            check(self.environment["state"] == "ready", "请先检查计算环境。")
            cfg = st.validated(cfg, self.cases)
            if cfg["phantom"] == "case":
                current = self.case(cfg["case_id"])
                check(current["digest"] == sha(self.cases / current["id"] / "case.json"),
                      "病例摘要已改变，请重新检查环境。")
        if "scoring" in cfg:
            import experiment_reuse
            previous=experiment_reuse.desktop(self,cfg)
            if previous:return previous
        with self.lock:
            check(not self.linac.busy and not self.influence.busy and not self.stopping.is_set() and not self.experiments.key
                  and not self.active and self.picker["state"]!="open" and self.environment["state"]=="ready",
                  "工作台状态已改变，请检查当前任务。")
            path = records.request(self.results, self.cases, cfg)
            job = records.initial(path)
            return self._begin(path,job)

    def _begin(self,path,job,*,inline=False):
        self.eta_at=None
        records.persist(path,job)
        self.active=job
        self.history=[x for x in self.history if x["id"]!=path.name]
        if inline:return job["id"]
        try:
            self.worker=threading.Thread(target=self._work,args=(path,),name="simulation",daemon=False)
            self.worker.start()
        except Exception as exc:
            self.worker=None
            detail="无法启动计算线程。请检查本机资源并重试。"
            self._terminal(path,"error",detail)
            raise ValueError(detail) from exc
        return job["id"]

    def resume(self,key):
        with self.lock:
            check(not self.linac.busy and not self.influence.busy and not self.stopping.is_set() and not self.experiments.key and not self.active and self.picker["state"]!="open"
                  and self.environment["state"]=="ready","请等计算环境就绪并完成当前操作。")
            old=next((x for x in self.history if x["id"]==key),None)
            check(old and old.get("resumable") and old["state"] in ("paused","cancelled","error")
                  and st.is_long(old["config"]),"此任务无法续算。")
            path=records.folder(self.results,key)
            check(not old.get("experiment") and not os.path.lexists(path/"experiment.json"),"请在批量实验页继续本组实验。")
            job=records.initial(path)
            check(old["config"]==job["config"],"原任务输入发生改变。")
            longjob.inputs(path,self.cases,job["config"])
            job["live"]=longjob.restore_live(path,job["config"],environment=self.environment)
            for flag in ("pause.request","cancel.request"):
                if os.path.lexists(path/flag):
                    records.regular(path/flag).unlink()
            return self._begin(path,job)

    def pause(self,key):
        with self.lock:
            check(self.active and self.active["id"]==key and st.is_long(self.active["config"]) and
                  self.active["progress"]<=76,"只能暂停正在计算的累计任务。")
            path=records.folder(self.results,key)
            check(not (path/"cancel.request").exists(),"正在取消本次计算。")
            flag=path/"pause.request"
            if not flag.exists():st.write(flag,b"pause\n")
            if self.experiments.key:self.experiments.stop_pending.set()
            self.active.update(phase="等待本段结束",detail="本段完成并保存后暂停。")
            self.active["live"]=dict(self.active.get("live",{}),pausing=True)

    def cancel(self, key):
        with self.lock:
            check(self.active and self.active["id"] == key, "该任务已经结束。")
            check(self.active["progress"] <= 76, "输运已经结束，正在完成保存与复核。")
            flag = records.folder(self.results, key) / "cancel.request"
            if not flag.exists():
                st.write(flag, b"cancel\n")
            if self.experiments.key:self.experiments.stop_pending.set()
            self.active.update(phase="正在取消", detail="正在等待本次计算退出。")

    def stop(self):
        with self.lock:
            check(not self.linac.busy and not self.influence.busy and not self.active and not self.experiments.key and self.picker["state"] != "open", "请先完成或取消当前任务。")
            self.stopping.set()

    def _advance(self, path, value, text):
        with self.lock:
            check(self.active and self.active["id"] == path.name, "任务已改变。")
            if (path / "cancel.request").exists():
                if value > 76:
                    raise Cancelled()
                return
            if st.is_long(self.active["config"]) and value<=76:
                if (path/"pause.request").exists():return
                step="连续计算" if text.startswith("GPU 连续计算") else "累计计算"
            elif value < 13:
                step = "核对输入和环境"
            elif value <= 20:
                step = "准备模拟程序"
            elif value <= 75:
                step = "三维粒子输运"
            elif value <= 85:
                step = "核对模拟结果"
            else:
                step = "保存剂量和报告"
            self.active.update(progress=value, phase=step, detail=text)

    def _work(self, path):
        if st.is_long(self.active["config"]):
            self._long(path)
            return
        cfg = self.active["config"]
        def progress(n, info):
            self._advance(path, n, info)
        def same_inputs():
            ver = read(path / "version.json")
            check(sha(path / "request.json") == original and cfg == read(path / "request.json"),
                  "计算期间输入发生改变。")
            if cfg["phantom"] == "case":
                case_dir = measure.checked_case(self.cases, cfg)
                check(sha(case_dir / "case.json") == ver["case_digest"], "计算期间病例版本发生改变。")
        try:
            try:
                original = sha(records.regular(path / "request.json"))
            except OSError as exc:
                raise ValueError("无法读取本次任务输入，请检查任务目录和权限后重试。") from exc
            same_inputs()
            launch(path, progress)
            progress(77, "核对影像、材料和模拟参数。")
            same_inputs()
            progress(81, "按材料质量换算三维剂量，核对局部与整体验证记录。")
            record = measure.evaluate(path, self.cases, cfg)
            progress(90, "反向复算总沉积和全部取样位置，生成三维切片报告。")
            detail = records.finalize(path, self.cases, record, compact=True)
            progress(99, "剂量文件和报告已写入本机。")
            status = "complete"
        except Cancelled:
            status, detail = "cancelled", "已取消本次任务。已有文件保留在本机。"
        except Exception as exc:
            status, detail = "error", error_text(exc)
            with contextlib.suppress(OSError):
                st.write(path / "local-error.log", traceback.format_exc().encode("utf8"))
        self._terminal(path,status,detail)

    def _long(self,path):
        def progress(n,text):
            if n<=76 and (path/"cancel.request").exists():raise Cancelled()
            self._advance(path,n,text)
        def update(live):
            with self.lock:
                self.eta_at=(time.monotonic()+live["eta_s"]) if live["eta_s"] else None
                self.active["live"]=dict(live,pausing=(path/"pause.request").exists())
                self.active["progress"]=int(76*live["packets"]/self.active["config"]["packets"])
                records.persist(path,self.active)
            if (path/"cancel.request").exists():raise Cancelled()
        try:
            cfg=self.active["config"]
            driver=desktop_driver(cfg,environment=self.environment)
            detail=longjob.execute(path,self.cases,cfg,driver,progress,update)
            status="complete"
        except longjob.Paused:
            status,detail="paused","已保存完成的计算段，可从运行记录继续。"
        except Cancelled:
            status,detail="cancelled","已停止，继续计算时仅重做尚未保存的计算段。"
        except Exception as exc:
            status,detail="error",error_text(exc)
            with contextlib.suppress(OSError):
                st.write(path/("error-"+records.identifier()+".log"),traceback.format_exc().encode("utf8"))
        self._terminal(path,status,detail)

    def _terminal(self,path,status,detail):
        with self.lock:
            job = records.terminal(self.active, status, detail)
            try:
                records.persist(path, job)
            except OSError:
                job = records.terminal(self.active, "error", "任务状态未写入，现有文件仍保存在任务目录。")
            self.history.insert(0, job)
            self.active = None
            self.eta_at = None
            self.last = time.monotonic()
        if job["state"]=="complete" and st.is_long(job["config"]):
            with contextlib.suppress(OSError,ValueError):
                longjob.completed(path)
