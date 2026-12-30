"""Linux backend for LatticeGPU Studio. Standard library only.

Inputs are the Windows job request and a checked, local material map. No
patient identifiers, raw scans or RT objects are used by the simulation.
"""
from __future__ import annotations

import errno
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import select
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import traceback

import settings as st
import source_receipt
import geometry as geo
from rect import rect_input
from rect.nav import overlay, density_geometry
import calibration


SRC = Path(__file__).resolve().parent
CACHE_TRIALS = {"--session-cache-reuse": 1, "--session-cache-verify": 2}
POOL_TRIALS = st.CT_SESSIONS
LIBS = ("libaccel.so", "libceleritas.so", "libcorecel.so", "libgeocel.so", "liborange.so")
IMPORTS = {
    "GeantImporter.cc": "eb51e315ed572e4a05b639cf4418971066e92420e4b1e015eae87af87439bc3a",
    "GeantMicroXsCalculator.cc": "6eaa069018523c9753afe09ff1c9379752f79592eb4bab866db92f5089b78b50",
    "MaterialParams.cc": "7d1f8bb3c63670222e54e2910f14c1cbf0c23ebf5dc919e5ec01b9f187e310d1",
}
LOSS = {"src/celeritas/ext/detail/GeantProcessImporter.cc":
        "13c177148e6025b2b1c5124d675e43ccb36dab7d5d16f07f91bbdb9e1e641586"}
ORANGE = {
    "format": "studio-orange-1",
    "upstream": "f56dd04b5c34e18ba15e0e3a23bdbc93326f1772e6ec3934807140aa9b9b37c1",
    "patched": "816996b1b1ce020be875b46641bcba308e156b86f7d87411cdd00a9d425c18a5",
    "writer": "1024b8aa00a3e24e3d3c6de438d21448ac1bba5260d94458d6b48f7f65ec8736",
    "probe": "848d41915223a2012c66b7e3e911c30144e0780c62247f4596221510e98f7fff",
}
ORANGE_BASE = "53e7c58c0ae587ab66bd51fe9b24ff6a29d7fce304df6daf1b16faf214ae6f22"
ORANGE_RELEASE = "0ba4c21a44c5627db6ed7845358d0b049090b9bc59c6e31e75af771ef933ba34"
DEFINES = {
    "USE_CUDA": "1", "USE_GEANT4": "1", "REAL_TYPE": "CELERITAS_REAL_TYPE_DOUBLE",
    "UNITS": "CELERITAS_UNITS_CGS", "CORE_GEO": "CELERITAS_CORE_GEO_ORANGE",
    "VERSION": "0x000701", "RESEED": "CELERITAS_RESEED_TRACKSLOT",
    "CORE_RNG": "CELERITAS_CORE_RNG_XORWOW",
}
GRID_BYTES = 300**3 * 8
CT_ABI = 0x5A100002
DENSITY_ABI = 0x5A100003
LEGACY_BUILDER_SHA = "a6bc1ff5a6e7d026f738818f7be5a40e0fbcf6facd81cd31dccf336acd7ff2d5"
CT_NATIVE_SHA = {
    (7, 5, 4): "fba688ebf74b3541d88141cd7633d9fd632af3d6f8385d7fc5bea5a7bb5573cf",
    (61, 45, 39): "f24245a3721f7011aa61d281e4237ee61a5fdceb9ffdfe8627a2e39dee30083c",
}
CT_HEADERS = {
    "orange/OrangeTrackView.hh": "7f07cd125d09da2f8072694e049ab6d6e18b25bb81680d52cea38bd9591685e2",
    "orange/StudioCtNav.i.hh": "16845ceb8c7d8ea7c0566219ef36005861ccffae9da18ff8f3ae9d155f55173d",
}


DENSITY_HEADERS = {**CT_HEADERS,
    "orange/StudioCtNav.i.hh": "0882d296ba98133afecc7a4d899d7982a6d414f12b748820635b6169b093104a"}


class Problem(Exception):
    """A message suitable for the local desktop application."""


class Cancelled(Exception):
    pass


def need(ok, message):
    if not ok:
        raise Problem(message)


def progress(value, message):
    print("PROGRESS", value, " ".join(message.splitlines()), flush=True)


def clean_environment():
    # Control flags from other experiments must never silently change a job.
    return {k: v for k, v in os.environ.items()
            if not k.startswith(("LAB_", "CELER_")) and k not in ("LD_PRELOAD", "LD_AUDIT")}


def regular(path, message):
    need(not path.is_symlink() and path.is_file(), message)
    return path


def checked_json(path, title):
    def unique(pairs):
        obj = dict(pairs)
        need(len(obj) == len(pairs), title + "包含重复字段。")
        return obj
    regular(path, "缺少" + title + "。")
    need(path.stat().st_size <= 1024 * 1024, title + "过大。")
    try:
        data = json.loads(path.read_bytes(), object_pairs_hook=unique)
    except (UnicodeError, ValueError, RecursionError) as exc:
        raise Problem(title + "格式有误。") from exc
    need(type(data) is dict, title + "应为一个对象。")
    return data


def version(text):
    match = re.search(r"(?<!\d)(\d+)\.(\d+)", text)
    need(match, "无法识别编译工具版本。")
    return tuple(map(int, match.groups()))


def checked_directory(env, key):
    value = env.get(key, "")
    path = Path(value)
    need(path.is_absolute() and path.is_dir() and not any(c in value for c in "\n\r:;"),
         "请检查 WSL 配置中的 " + key + " 目录。")
    return path.resolve()


def pool_slots(primaries):
    # Aim for about ten refills, rounded up to one
    # of the measured slot counts. Never resize a live resident context.
    need(type(primaries) is int and primaries>0,"粒子池大小无效。")
    return min(4,(primaries+327679)//327680)*32768


def native_settings(cfg, arm, *, cache_trial=0, pool_trial=None, capacity=None):
    gpu = arm == "gpu"
    required=st.RESIDENT_FLIGHTS.get(st.flight(cfg))
    need(not required or pool_trial==required,"加速任务缺少匹配的常驻计算入口。")
    adaptive = cfg["adaptive"]
    spectrum = cfg["spectrum"] != "mono"
    flags = dict(PHANTOM="ct" if cfg["phantom"] == "case" else cfg["phantom"],
                 THREADS=cfg["threads"], SLOTS=65536, CUT_UM=700, SIDE=0, SPACING_MM=26,
                 BEAM_MM=10, ROI_MM=10, POINT_COUNT=len(cfg["points"]), EM_ONLY=1, EM_BINS=7,
                 SPECTRUM=int(spectrum), ENERGY_KEV=0 if spectrum else 6000,
                 SITE_BP=st.LOCAL_BP if adaptive else 0, MID_BP=st.LOCAL_BP if adaptive else 0,
                 PRECISION_BP=st.REGION_BP if adaptive else 0)
    if cfg["phantom"] == "case":
        flags.update(CT_TALLY=2 if cfg["save_grid"] else 1)
        if "point_targets" in cfg:
            flags["POINT_TARGETS"] = 1
    if gpu:
        flags.update(WOODCOCK=int(st.flight(cfg,arm) in ("woodcock","hybrid","grouped")), PACKET=50, SOURCE_ENGINE=2, DEVICE_LOOP=2, SHARDS=256, CACHE_REGIONS=1,
                     SCHEDULE=6, PHOTON_SPEED=7, KN_PORT=1, PAIR_PORT=1, URBAN_PORT=1,
                     GAMMA_EXPORT=1, GAMMA_PORT=1, CHECK_LOSS=1, COMBINE_PATHS=1,
                     REACTION_MASK=255, SCORE_PATH=1, CHARGE_PATH=4)
    else:
        flags.update(PACKET=1, SOURCE_ENGINE=1)
    if "scoring_grid" in cfg:
        # Site and organ statistics are evaluated on these blocks. Do not
        # allocate the native dose, dose conversion or site label grids.
        if "plan" in cfg:flags["PLANNED_BEAMS"]=1
        flags.update(CT_TALLY=2,SCORING_ONLY=1,SITE_BP=-1,MID_BP=-1,SCORE_PATH=0,PRECISION_BP=0)
    if cache_trial:
        # Research launcher only. Desktop requests cannot opt in via a
        # setting in the plan, the inherited environment or a case folder.
        need(cache_trial in CACHE_TRIALS.values() and gpu and cfg["engine"]=="gpu"
             and cfg.get("case_id")=="ctsynthetic" and cfg["phantom"]=="case"
             and "scoring_grid" in cfg and not adaptive and st.flight(cfg)=="standard",
             "查表复用实验仅接受合成 CT 的固定光子数标准 GPU 验证任务。")
        flags["CT_FLIGHT_CACHE"]=cache_trial
    if pool_trial is not None:
        maximum=cfg["packets"] if capacity is None else capacity
        accelerated=pool_trial in st.CT_ACCELERATION
        need(pool_trial in POOL_TRIALS.values() and not cache_trial and gpu
             and cfg["engine"]=="gpu" and (accelerated or cfg.get("case_id")=="ctsynthetic")
             and cfg["phantom"]=="case" and "scoring_grid" in cfg and not adaptive
             and st.flight(cfg)==st.session_flight(pool_trial)
             and cfg["packets"] in (100,150)
             and maximum in (100,150) and cfg["packets"]<=maximum,
             "连续调度需要匹配的固定光子数 CT 任务，研究模式仅接受合成数据。")
        if pool_trial in st.LARGE_TRIALS:
            need(len(cfg["points"])==33 and maximum==cfg["packets"]==100
                 and cfg["spectrum"]=="6mv" and cfg["scoring_grid"]=={"spacing_mm":"native"},
                 "大样本实验仅使用已登记的 33 球合成 CT 原始网格。")
            flags["CT_LARGE"]=pool_trial
        if accelerated:
            flags["CT_ACCEL"]=pool_trial
        if accelerated or pool_trial in st.LARGE_TRIALS:
            path=(st.CT_ACCELERATION if accelerated else st.LARGE_TRIALS)[pool_trial]
            flags.update(CT_QUEUE="separate",CT_FLIGHT_TEST=path)
            if path=="packed":flags["CT_FLIGHT_CACHE"]=1
        if pool_trial!="fixed":flags["CT_HISTORY"]=1
        if pool_trial not in ("history","fixed"):
            flags.update(CT_POOL=1,SLOTS=pool_slots(maximum*st.photons_per_packet(cfg["points"])))
            if pool_trial!="pool":flags["CHARGE_PATH"]=6
    return {"LAB_" + k: str(v) for k, v in flags.items()}


def _base_materials(raw):
    """Check every CT material byte before any density-table remapping."""
    # No NumPy on the WSL worker. bytes.translate scans in C, while the
    # bounded slices avoid another CT-sized allocation even on corrupt data.
    size=1<<20
    return bool(raw) and not any(raw[i:i+size].translate(None,b"\x00\x01\x02\x03\x04")
                                 for i in range(0,len(raw),size))


class _SessionMedia:
    """Keep the already loaded, immutable bytes, never just file timestamps."""
    bound=None

    def verify(self,folder,model,tissue,tissue_sha):
        key=(folder,st.canonical(model),tissue_sha)
        if self.bound is None:
            ids,table=calibration.transport_inputs(folder,model,tissue)
            # Bind the actual loaded bytes as well as the on-disk inputs.
            need(hashlib.sha256(ids).hexdigest()==model["hashes"][calibration.MEDIUM_FILE],
                 "读取时密度材料索引发生变化。")
            self.bound=key,ids,table
        else:
            previous,ids,table=self.bound
            need(key==previous,"常驻计算期间密度标定或组织材料发生变化。")
            # Re-hash HU, media and table for every pre/post check. Same
            # bytes and metadata imply the exact same mapping and histogram.
            calibration.check_inputs(folder,model,len(tissue))
        return ids,table


def material_map(cases, cfg, *, media=None):
    if cfg["phantom"] != "case":
        return None
    folder = cases / cfg["case_id"]
    summary = checked_json(folder / "case.json", "病例摘要")
    if summary.get("schema") == 2:
        g = geo.validate(summary.get("geometry"))
        need(summary.get("geometry_sha256") == geo.sha256(g), "病例几何摘要不一致。")
        need(("plan" in cfg or summary.get("points") == cfg["points"]) and type(summary.get("hashes")) is dict,
             "晶格或病例摘要不一致，请重新导入。")
        n = geo.material_count(g)
        source = regular(folder / "ct-material.u8", "病例中缺少 CT 材料表。")
        need(source.stat().st_size == n, "CT 材料网格尺寸不一致。")
        raw = source.read_bytes()
        need(len(raw) == n and _base_materials(raw) and
             hashlib.sha256(raw).hexdigest() == summary["hashes"].get("ct-material.u8"),
             "CT 的材料编号或文件校验值不一致，请重新导入。")
        target = regular(folder / "gtv.bits", "缺少靶区掩膜。")
        need(target.stat().st_size == geo.mask_bytes(g), "靶区掩膜大小不正确。")
        gtv = target.read_bytes()
        need(hashlib.sha256(gtv).hexdigest() == summary["hashes"].get("gtv.bits"), "靶区掩膜校验失败。")
        if "calibration" in summary:
            need(g["kind"]==geo.KIND_NATIVE, "密度标定需要原生 CT 网格。")
            if media is None:
                ids,table=calibration.transport_inputs(folder,summary["calibration"],raw)
            else:
                ids,table=media.verify(folder,summary["calibration"],raw,summary["hashes"]["ct-material.u8"])
            return g,ids,gtv,table
        return g, raw, gtv
    pitch = summary.get("grid_mm")
    need(type(pitch) is int and pitch > 0 and 300 % pitch == 0 and
         300 // pitch in rect_input.SHAPES, "病例的材料网格分辨率不受支持。")
    need(summary.get("points") == cfg["points"] and type(summary.get("hashes")) is dict,
         "晶格或病例摘要不一致，请重新导入。")
    n = 300 // pitch
    source = regular(folder / "ct-material.u8", "病例中缺少 CT 材料表。")
    need(source.stat().st_size == n**3, "CT 材料网格尺寸不一致。")
    raw = source.read_bytes()
    need(len(raw) == n**3 and _base_materials(raw) and
         hashlib.sha256(raw).hexdigest() == summary["hashes"].get(source.name),
         "CT 的材料编号或文件校验值不一致，请重新导入。")
    target = regular(folder / "gtv.bits", "缺少靶区掩膜。")
    need(target.stat().st_size == 300**3 // 8, "靶区掩膜大小不正确。")
    gtv = target.read_bytes()
    need(hashlib.sha256(gtv).hexdigest() == summary["hashes"].get(target.name), "靶区掩膜校验失败。")
    return n, raw, gtv


def run_root(root):
    """Map a native launch to its owning desktop job, without searching ancestors."""
    if root.parent.name != "staging":
        return root
    owner = root.parent.parent
    need(owner.parent.name == "results" and re.fullmatch(st.RUN_ID, owner.name)
         and re.fullmatch(st.RUN_ID, root.name) and not owner.is_symlink()
         and not root.parent.is_symlink() and not root.is_symlink(), "长任务分段目录格式有误。")
    return owner


def cancellation_requested(root):
    if root is None:
        return False
    owner = run_root(root)
    return (os.path.lexists(root / "cancel.request")
            or (root != owner and os.path.lexists(owner / "cancel.request")))


def job_config(root, *, media=None):
    owner = run_root(root)
    cases = owner.parent.parent / "cases"
    request = checked_json(root / "request.json", "模拟请求")
    if request.get("phantom") == "case":
        need(cases.is_dir() and not cases.is_symlink(), "病例目录不可用。")
        key = request.get("case_id")
        need(isinstance(key, str) and re.fullmatch(st.CASE_ID, key), "病例编号格式有误。")
        need(not (cases / key).is_symlink(), "病例目录不能是链接。")
        checked_json(cases / key / "case.json", "病例摘要")
    try:
        cfg = st.validated(request, cases, segment=owner!=root)
    except (ValueError, TypeError, KeyError, OverflowError) as exc:
        raise Problem(str(exc) if type(exc) is ValueError else "模拟请求参数不完整。") from exc
    # The desktop orchestrator owns the potentially 64-bit totals. Keep each
    # native launch within RunLimits.hh and the 32-bit per-source ray ordinal.
    need(not st.is_long(cfg), f"长任务必须由工作台分段提交，每段最多 {st.SEGMENT_LIMIT} 包。")
    if owner != root:
        need(cfg["save_grid"] and not cfg["adaptive"],
             "分段计算必须保存双精度能量网格，停止条件由累计任务判断。")
    arms = st.modes(cfg)
    for arm in ("gpu", "cpu"):
        need(not os.path.lexists(root / arm), "已有模拟目录，请创建新任务。")
    ct = material_map(cases, cfg, media=media)
    if ct is None:
        needed = GRID_BYTES * len(arms)
        message = "可用空间不足，每个引擎需要先写出约 216 MB 的三维网格。"
    else:
        first = ct[0]
        vox = geo.count(first) if isinstance(first, dict) else 300**3
        needed = (12 * vox + 16_000_000) * len(arms) + 100_000_000
        message = "可用空间不足，每个引擎需要先写出三维能量与剂量网格。"
    if "scoring_grid" in cfg:
        import scoring,dosegrid
        spec=dosegrid.describe(ct[0],cfg["scoring_grid"])
        block_bytes=scoring.launch_bytes(spec,cfg["packets"])
        needed=(block_bytes+12*geo.count(ct[0])+16_000_000)*len(arms)+100_000_000
        dosegrid.verify_capacity(block_bytes,dosegrid.available_memory(),"WSL 逐批计分内存")
    if "dose_grid" in cfg:
        import dosegrid
        spec = dosegrid.describe(ct[0], cfg["dose_grid"])
        cost = dosegrid.estimate(ct[0], spec, len(arms))
        needed += cost["disk_bytes"]
        dosegrid.verify_capacity(cost["energy_bytes"] + 8, dosegrid.available_memory(), "WSL 计分内存")
    need(shutil.disk_usage(root).free >= needed, message)
    return cfg, ct


class Backend:
    def __init__(self, root=None):
        self.root = root
        self.log = None
        self.interrupted = False
        self.env = clean_environment()
        self.g4 = checked_directory(self.env, "Geant4_DIR")
        tag = hashlib.sha256(str(SRC).encode("utf-8")).hexdigest()[:12]
        runtime = Path(self.env.get("LATTICE_RUNTIME") or SRC.parent.parent / "LatticeGPURuntime")
        need(runtime.is_absolute() and runtime.resolve() == runtime and
             not any(c in str(runtime) for c in "\n\r:;"), "LATTICE_RUNTIME 需要使用本机绝对路径。")
        self.fresh = None
        self.ready = None
        self.verified = {}
        receipt = runtime / "fresh-v1" / "ready.json"
        if os.path.lexists(receipt):
            need(receipt.resolve() == receipt, "独立源码安装清单不能使用链接。")
            self.ready = checked_json(receipt, "独立源码安装记录")
            self.fresh = receipt.parent
            self.verified[receipt] = st.sha(receipt)
            self.env["CELERPREFIX"] = str(self.fresh / "prefix")
            self.env["Celeritas_DIR"] = str(self.fresh / "prefix/lib/cmake/Celeritas")
            self.lab = runtime
        else:
            self.lab = checked_directory(self.env, "G4LAB")
        self.cel = checked_directory(self.env, "CELERPREFIX")
        self.density_nav = False
        self.nav = (self.fresh or runtime) / "ct-nav-v2"
        cache = runtime / "cache"
        need(cache.is_absolute() and not cache.is_symlink() and cache.resolve() == cache, "无效的编译缓存目录。")
        self.build = cache / (("studio-src-" if self.fresh else "studio-ct-") + tag)
        self.exe = self.build / "lattice_gpu"
        base = self.fresh or self.lab / "install" / "lattice-03"
        self.libs = {"cpu": base / "combined", "gpu": base / "loss-spline"}
        self.orange = self.fresh / "orange" if self.fresh else self.lab / "install" / "lattice-ct-orange"
        self.arch = self.env.get("LATTICE_ARCH") or "native"
        if self.fresh:
            arch = self.ready.get("arch")
            need(isinstance(arch, str) and self.arch in ("native",arch), "源码安装的 CUDA 架构与配置不一致。")
            self.arch = arch
        self.session = None
        self.influence = None
        self.cache_trial = 0
        self.pool_trial = None
        self.jobs = self.env.get("LATTICE_JOBS") or "3"
        need(re.fullmatch(r"native|[1-9]\d{1,2}", self.arch), "请检查 LATTICE_ARCH。")
        need(self.jobs.isascii() and self.jobs.isdigit() and 1 <= int(self.jobs) <= 32,
             "请将 LATTICE_JOBS 设为 1 至 32。")

    def use_density_nav(self):
        need(not self.density_nav and (not self.fresh or
             source_receipt.DENSITY_REQUIRED.issubset(self.ready.get("files", {}))),
             "此 CT 几何或密度标定需要独立安装的 CT-v3 运行库。")
        self.density_nav = True
        self.nav = self.nav.with_name("ct-nav-v3")
        self.build = self.build.with_name(self.build.name+"-media")
        self.exe = self.build / "lattice_gpu"

    def note(self, message):
        if self.log:
            self.log.write((message + "\n").encode("utf-8", "replace"))
            self.log.flush()

    def interrupt(self, signum, frame):
        self.interrupted = True

    def cancelled(self):
        return self.interrupted or cancellation_requested(self.root)

    def check_cancel(self):
        if self.cancelled():
            raise Cancelled()

    def capture(self, *cmd, env=None):
        self.check_cancel()
        try:
            with subprocess.Popen(cmd, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT, cwd=SRC, env=env or self.env,
                                  text=True, errors="replace") as p:
                deadline = time.monotonic() + 15
                try:
                    while True:
                        self.check_cancel()
                        try:
                            text, _ = p.communicate(timeout=0.5)
                            break
                        except subprocess.TimeoutExpired:
                            if time.monotonic() >= deadline:
                                raise
                finally:
                    if p.poll() is None:
                        p.kill()
                        p.wait()
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise Problem("无法完成环境检查，请核对 " + Path(cmd[0]).name + "。") from exc
        self.check_cancel()
        if p.returncode:
            self.note(text)
            raise Problem("环境检查失败，请核对 " + Path(cmd[0]).name + "。")
        return text.strip()

    def check_tools(self, require_gpu):
        need(sys.version_info >= (3, 9), "WSL 端需要 Python 3.9 或更新版本。")
        missing = [t for t in ("cmake", "ninja", "g++", "nvcc", "ldd", "geant4-config")
                   if not shutil.which(t, path=self.env["PATH"])]
        need(not missing, "WSL 端缺少工具 " + "、".join(missing) + "。")
        cmake = version(self.capture("cmake", "--version"))
        cuda = version(self.capture("nvcc", "--version").split("release")[-1])
        gcc = self.capture("g++", "-dumpfullversion")
        ninja = self.capture("ninja", "--version")
        need(cmake >= (3, 24) and cuda >= (12, 4), "需要 CMake 3.24 及 CUDA Toolkit 12.4 或更新版本。")
        if self.arch != "native":
            codes = self.capture("nvcc", "--list-gpu-code").split()
            need("sm_" + self.arch in codes, "当前 nvcc 不支持目标显卡架构，请检查 LATTICE_ARCH。")
        progress(4, f"编译工具已就绪，CMake {cmake[0]}.{cmake[1]}，Ninja {ninja}，GCC {gcc}，CUDA {cuda[0]}.{cuda[1]}。")
        if require_gpu:
            smi = shutil.which("nvidia-smi", path=self.env["PATH"]) or "/usr/lib/wsl/lib/nvidia-smi"
            need(os.access(smi, os.X_OK), "找不到 nvidia-smi，请检查 NVIDIA 驱动和 WSL 显卡支持。")
            info = self.capture(smi, "--query-gpu=name,driver_version,memory.total,compute_cap",
                                "--format=csv,noheader,nounits")
            rows = [line.rsplit(",", 3) for line in info.splitlines()]
            need(rows and all(len(row) == 4 and row[2].strip().isdigit() for row in rows),
                 "没有找到可用的 NVIDIA 显卡。")
            for row in rows:
                name, driver, mem, cap = map(str.strip, row)
                progress(5, f"{name}，驱动 {driver}，显存 {mem} MiB，计算能力 {cap}。")

    def check_physics(self):
        need((self.g4 / "Geant4Config.cmake").is_file() and
             (self.g4 / "Geant4ConfigVersion.cmake").is_file() and
             'set(PACKAGE_VERSION "11.4.3")' in (self.g4 / "Geant4ConfigVersion.cmake").read_text()
             and self.capture("geant4-config", "--version") == "11.4.3" and
             Path(self.capture("geant4-config", "--prefix")).resolve() in self.g4.parents,
             "请加载 Geant4 11.4.3，确保命令行和编译配置来自相同安装。")
        for feature in ("multithreading", "gdml"):
            need(self.capture("geant4-config", "--has-feature", feature).lower() == "yes",
                 "Geant4 未开启 " + feature + "。")
        datasets = self.capture("geant4-config", "--datasets").splitlines()
        em = None
        for line in datasets:
            parts = line.split(None, 2)
            need(len(parts) == 3, "Geant4 数据集清单不完整。")
            name, key, path = parts
            location = Path(self.env.get(key) or path)
            if key not in self.env and self.env.get("GEANT4_DATA_DIR") and not location.is_dir():
                location = Path(self.env["GEANT4_DATA_DIR"]) / location.name
            need(location.is_dir() and any(location.iterdir()), "缺少 Geant4 数据集 " + name + "。")
            if key == "G4LEDATA":
                em = location
        need(em and all((em / p).is_dir() for p in ("brem_SB", "epics2017/phot", "comp")),
             "缺少电磁物理数据，请检查 G4LEDATA。")
        progress(7, f"Geant4 11.4.3 多线程和 GDML 已开启，已检查 {len(datasets)} 个数据目录。")
        folder = self.cel / "include" / "corecel"
        text = "\n".join(regular(folder / file, "缺少 Celeritas 配置头文件。").read_text()
                         for file in ("Config.hh", "Version.hh"))
        for key, expected in DEFINES.items():
            values = re.findall(r"^[ \t]*#[ \t]*define[ \t]+CELERITAS_" + key +
                                r"\b([^\r\n]*)", text, re.M)
            need([v.strip() for v in values] == [expected],
                 "Celeritas 0.7.1 配置不匹配，请检查 CELERITAS_" + key + "。")
        progress(8, "Celeritas 0.7.1 已核对，支持双精度、CUDA、ORANGE 和按轨迹槽位重设种子。")

    def recorded(self, path, expected):
        self.check_cancel()
        regular(path, "缺少依赖文件 " + path.name + "。")
        need(st.sha(path) == expected, path.name + " 的校验值不一致，请检查安装。")
        self.verified[path] = expected

    def check_libraries(self, include_nav=False):
        if self.fresh:
            source_receipt.validate(self, SRC, self.ready, need)
            progress(9, "已核对独立源码安装清单和私有 Celeritas 编译目录。")
        fingerprints = {}
        for arm, folder in self.libs.items():
            fp = folder / "fingerprint.json"
            record = checked_json(fp, folder.name + " 修正库清单")
            hashes = record.get("libraries")
            need(record.get("label") == folder.name and record.get("source") == IMPORTS and
                 type(hashes) is dict and set(hashes) == set(LIBS),
                 folder.name + " 修正库与指定源码版本不符。")
            for name in LIBS:
                self.recorded(folder / name, hashes[name])
            self.verified[fp] = st.sha(fp)
            fingerprints[arm] = hashes
        changes = self.libs["gpu"] / "changes.json"
        need(checked_json(changes, "能损样条补丁记录") == LOSS and
             {k for k in LIBS if fingerprints["gpu"][k] != fingerprints["cpu"][k]} ==
             {"libceleritas.so"}, "能损样条修正与对照库不匹配。")
        self.verified[changes] = st.sha(changes)
        path = self.orange / "rect.json"
        mark = checked_json(path, "CT 体素几何库记录")
        base = fingerprints["cpu"]
        need(mark.get("base") == base and all(mark.get(k) == v for k, v in ORANGE.items())
             and type(mark.get("objects")) is int and mark["objects"] > 60,
             "CT 体素几何库与基础库、几何生成器或源补丁不匹配。")
        self.verified[path] = st.sha(path)
        for name, key in (("rect_input.py", "writer"), ("probe.cc", "probe")):
            self.recorded(SRC / "rect" / name, ORANGE[key])
        # An independently rebuilt base can produce a different ELF. Require
        # its own receipt on top of the same patch and probe source hashes.
        expected = mark.get("library")
        need(isinstance(expected, str) and re.fullmatch("[0-9a-f]{64}", expected) and
             expected != base["liborange.so"] and
             (base["liborange.so"] != ORANGE_BASE or expected == ORANGE_RELEASE),
             "CT 体素几何库无法和安装记录对应。")
        self.recorded(self.orange / "liborange.so", expected)
        progress(11, "材料、元素顺序、能损样条和 CT 体素几何库已按安装记录逐件核对。")

        if include_nav:
            self.check_navigation(fingerprints["gpu"])

    def check_navigation(self, release):
        message = "CT 导航运行库缺失或与程序不符，请检查 LATTICE_RUNTIME 并运行 support 的导航安装检查。"
        def manifest(rel):
            path = self.nav / rel
            need(path.resolve() == path and path.is_file(), message)
            data = checked_json(path, "CT 导航库记录")
            self.verified[path] = st.sha(path)
            return data
        plan = manifest("plan.json")
        fp = manifest("lib/fingerprint.json")
        receipt = manifest("verified.json")
        indexed = getattr(self, "density_nav", False)
        headers = DENSITY_HEADERS if indexed else CT_HEADERS
        abi = DENSITY_ABI if indexed else CT_ABI
        scripts = plan.get("scripts")
        hashes = fp.get("libraries")
        replacements = fp.get("substitutions")
        if self.fresh:
            source_receipt.inspect_plan(plan, fp, self.ready, need, indexed=indexed)
            replacements = {}
            script_root = SRC
        else:
            need(fp.get("label") == "studio-ct-exact" and type(scripts) is dict
                 and set(scripts) == ({"build.py", "overlay.py", "StudioCtNav.i.hh"} |
                     ({"density_header.py"} if indexed else set()))
                 and type(replacements) is dict and len(replacements) == 140
                 and sorted(replacements) == plan.get("objects"), message)
            script_root = SRC / "rect" / "nav"
        need(fp.get("abi") == plan.get("abi") == abi
             and fp.get("plan") == self.verified[self.nav / "plan.json"]
             and receipt.get("manifest") == self.verified[self.nav / "lib/fingerprint.json"]
             and plan.get("release") == release and plan.get("overlay") == headers
             and fp.get("headers") == headers["orange/OrangeTrackView.hh"]
             and type(hashes) is dict and set(hashes) == set(LIBS)
             and fp.get("loss_spline_process") == plan.get("marker_object")
             and fp.get("v1_mapping") == plan.get("v1_object")
             and all(isinstance(v,str) and re.fullmatch(r"[0-9a-f]{64}",v) for v in
                     [fp.get("loss_spline_process"), fp.get("v1_mapping"), *replacements.values()]), message)
        try:
            rows = receipt["geometry"]
            need([row["n"] for row in rows] == [50, 100], message)
            for row in rows:
                trial = row["trial"]
                need(trial["enabled"] is True and trial["n"] == row["n"] and
                     row["full_probe"].startswith(f"Verified {row['n']**3} centers,"), message)
                for key, count in (("exact_edge_corner_ties",32), ("ordinary_and_near_edges",136)):
                    data = trial["navigation"][key]
                    need(data["tested"] == data["passed"] == count and data["wrong_interior_medium"] == 0, message)
                need(all(0 <= item["max_above_g4_mm"] < 1.e-9 and
                         0 <= item["max_below_g4_mm"] < 1.e-9 and item["zero"] == 0
                         for item in trial["shell"].values()) and trial["shell"], message)
            native = receipt.get("native")
            need(isinstance(native, list)
                 and [(row["shape"], row["spacing_mm"]) for row in native] ==
                     [([7, 5, 4], [2.0, 3.0, 4.0]), ([61, 45, 39], [6.0, 8.0, 10.0])], message)
            for row in native:
                shape = row["shape"]
                result = row["result"]
                need(row.get("tagged_sha256") == CT_NATIVE_SHA[tuple(shape)] and
                     result.get("centres") == shape[0] * shape[1] * shape[2]
                     and result.get("columns") == 3 and result.get("face_ties") == 6
                     and result.get("oblique") == 8
                     and 0 <= result.get("max_edge_error_cm", 1.) < 1.e-13
                     and 0 <= result.get("max_safety_error_cm", 1.) < 1.e-9
                     and 0 <= result.get("max_step_error_cm", 1.) < 1.e-9
                     and 0 <= result.get("max_oblique_extra_error_cm", 1.) < 1.e-9, message)
        except (KeyError, AttributeError, TypeError, ValueError) as err:
            raise Problem(message) from err
        if indexed:
            from rect.nav.density_geometry import verify_receipt
            verify_receipt(receipt.get("density"), need)
        elif not self.fresh and scripts.get("build.py") == LEGACY_BUILDER_SHA:
            # The installed v2 transport predates multi-density support.
            # Verify its exact archived build recipe in addition to its binaries.
            scripts = dict(scripts)
            scripts["v2-build.py.txt"] = scripts.pop("build.py")
        for folder, mapping in ((self.nav / "include", headers), (self.nav / "lib", hashes),
                                (script_root, scripts)):
            for name, expected in mapping.items():
                need((folder / name).resolve() == folder / name, message)
                self.recorded(folder / name, expected)
        if indexed:
            progress(11, "已核对 CT-v3 外边界修正、历史与原生几何，以及 8、37、256 种材料的导航记录。")
        else:
            progress(11, "已核对 CT 专用导航库、两组历史网格和两组原生网格的穿棱角测试记录和编译头文件。")

    def library_env(self, arm, exact=False):
        need(not exact or arm == "gpu", "CT 导航库只供显卡输运使用。")
        paths = [str(self.nav / "lib")] if exact else [str(self.orange), str(self.libs[arm])]
        paths.extend(p for p in self.env.get("LD_LIBRARY_PATH", "").split(os.pathsep)
                     if p and os.path.isabs(p))
        return dict(self.env, LD_LIBRARY_PATH=os.pathsep.join(paths), CELER_LOG="info",
                    CELER_LOG_LOCAL="info", LC_ALL="C")

    @staticmethod
    def _revision(path):
        regular(path, "常驻计算程序或依赖文件不可用。")
        s=path.stat()
        return s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns,s.st_ctime_ns

    def precheck_runtime(self):
        # One full read per advance, on the same WSL driver thread as
        # links(). This can overlap the current field and the previous
        # checkpoint. Never reuse evidence from an earlier field.
        checked={}
        for path in (self.exe,*(self.nav/"lib"/name for name in LIBS)):
            before=self._revision(path)
            expected=self.verified[path]
            self.recorded(path,expected)
            need(before==self._revision(path),"核验过程中常驻计算程序或运行库发生变化。")
            checked[path]=(expected,before)
        return checked

    def links(self, target, arm, folder=None, exact=False, *, checked=None):
        text = self.capture("ldd", str(target), env=self.library_env(arm, exact))
        if folder:
            st.write(folder / "libraries.log", (text + "\n").encode())
        need("not found" not in text, "运行库依赖缺失，请检查 WSL 动态库路径。")
        resolved = {}
        for name, raw in re.findall(r"^\s*(\S+)\s+=>\s+(/.+?)\s+\(0x[\da-fA-F]+\)", text, re.M):
            if name not in LIBS:
                continue
            expected = (self.nav / "lib" if exact else self.orange if name == "liborange.so" else self.libs[arm]) / name
            need(name not in resolved and Path(raw).resolve() == expected.resolve(),
                 "实际加载的 " + name + " 并非已核对的库，请检查链接顺序。")
            resolved[name] = expected
        need({"liborange.so", "libceleritas.so"} <= set(resolved),
             "没有加载目标几何库或物理库。")
        if exact or self.fresh:
            need(set(resolved) == set(LIBS) - {target.name}, "五个指定的动态库未完整加载。")
        if folder:
            paths = [target, *resolved.values(), self.orange / "rect.json",
                     self.libs[arm] / "fingerprint.json"]
            if arm == "gpu":
                paths.append(self.libs[arm] / "changes.json")
            if self.fresh:
                paths.append(self.fresh / "ready.json")
            if exact:
                paths.extend(self.nav / name for name in ("plan.json", "lib/fingerprint.json", "verified.json"))
            lines = []
            # Resolve the actual dependencies afresh after the desktop
            # authorizes this field. A replaced file is checked again.
            for path in paths:
                proof=checked.pop(path,None) if checked is not None else None
                if proof is None or proof!=(self.verified[path],self._revision(path)):
                    self.recorded(path, self.verified[path])
                lines.append(f"{self.verified[path]}  {path}\n")
            need(not checked,"常驻运行库与预先核验的文件不一致。")
            st.write(folder / "proof.txt", "".join(lines).encode("utf-8"))

    def doctor(self, require_gpu=True, include_nav=False):
        progress(2, "正在核对 WSL 编译工具和计算环境。")
        self.check_tools(require_gpu)
        self.check_physics()
        self.check_libraries(include_nav)
        for key in st.SPECTRA:
            st.spectrum_bytes(key)
        for arm in self.libs:
            # Read-only check, including a fresh installation with no binary.
            self.links(self.libs[arm] / "libaccel.so", arm)
        if include_nav:
            self.links(self.nav / "lib" / "libaccel.so", "gpu", exact=True)
        progress(12, "已核对物理库与 CT 几何库的实际链接，以及两份能谱表。")

    def lock(self):
        self.build.parent.mkdir(parents=True, exist_ok=True)
        path = (self.build.parent if self.fresh else self.lab / "build") / "lattice-d-03.lock"
        fd = os.open(path, os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW, 0o600)
        handle = os.fdopen(fd, "r+b")
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            handle.close()
            raise Problem("本机已有一项模拟或编译，请等它结束后重新提交。") from exc
        return handle

    def step(self, cmd, cwd, env, output, failure, compiling=False):
        self.check_cancel()
        self.note("COMMAND " + json.dumps([str(x) for x in cmd], ensure_ascii=False))
        # The transport binary is a single direct child. Never signal WSL,
        # the desktop process, another job or an unrelated executable.
        child = subprocess.Popen(cmd, cwd=cwd, env=env, stdin=subprocess.DEVNULL,
                                 stdout=output, stderr=subprocess.STDOUT,
                                 start_new_session=True)
        high=0
        try:
            while child.poll() is None:
                self.check_cancel()
                if not compiling:
                    try:
                        for line in Path(f"/proc/{child.pid}/status").read_text().splitlines():
                            if line.startswith("VmHWM:"):
                                high=max(high,int(line.split()[1])*1024)
                    except (OSError, ValueError):
                        pass
                try:
                    child.wait(timeout=0.5)
                except subprocess.TimeoutExpired:
                    continue
        finally:
            if child.poll() is None:
                # CMake starts Ninja and compilers. Stop only the fresh
                # session created above so a cancellation cannot leave
                # another compiler mutating this cache after lock release.
                def stop(sig):
                    if child.poll() is not None:
                        return
                    try:
                        if compiling:
                            os.killpg(child.pid, sig)
                        else:
                            child.send_signal(sig)
                    except ProcessLookupError:
                        pass
                stop(signal.SIGINT if compiling else signal.SIGTERM)
                try:
                    child.wait(timeout=6)
                except subprocess.TimeoutExpired:
                    stop(signal.SIGKILL)
                    child.wait()
            self.note("EXIT " + str(child.returncode))
        self.check_cancel()
        need(child.returncode == 0, failure + f"（退出码 {child.returncode}）")
        return high or None

    def compile(self):
        self.check_cancel()
        need(not self.build.is_symlink() and self.build.resolve() == self.build,
             "编译缓存目录不能是链接。")
        self.build.mkdir(exist_ok=True)
        cache = self.build / "CMakeCache.txt"
        if os.path.lexists(cache):
            lines = regular(cache, "编译缓存不是普通文件。").read_text().splitlines()
            need("CMAKE_HOME_DIRECTORY:INTERNAL=" + str(SRC) in lines,
                 "编译缓存指向另一份程序，请检查安装目录。")
        progress(14, "正在核对编译配置和已有缓存。")
        where = "任务目录的 build.log" if self.root else str(self.log.name)
        cmd = ["cmake", "-S", SRC, "-B", self.build, "-G", "Ninja",
               "-DCMAKE_BUILD_TYPE=Release", "-DCMAKE_PREFIX_PATH=" + str(self.cel),
               "-DGeant4_DIR=" + str(self.g4), "-DCMAKE_CUDA_ARCHITECTURES=" + self.arch,
               "-DCeleritas_DIR=" + str(self.cel / "lib/cmake/Celeritas"),
               "-DCMAKE_PROJECT_INCLUDE=" + str(SRC / "rect" / "nav" / "StudioCt.cmake"),
               "-DSTUDIO_CT_ROOT=" + str(self.nav),
               "-DSTUDIO_INFLUENCE=" + ("ON" if self.influence else "OFF")]
        self.step(cmd, SRC, self.env, self.log, "编译配置失败，详情见" + where, True)
        progress(16, "正在准备计算程序，首次编译需要一些时间。")
        cmd = ["cmake", "--build", self.build, "--target", "lattice_gpu", "--parallel", self.jobs]
        self.step(cmd, SRC, self.env, self.log, "编译失败，详情见" + where, True)
        regular(self.exe, "未找到编译后的模拟程序。")
        need(os.access(self.exe, os.X_OK), "模拟程序没有执行权限。")
        self.verified[self.exe] = st.sha(self.exe)
        for arm in self.libs:
            self.links(self.exe, arm)
        self.links(self.exe, "gpu", exact=True)
        progress(20, "计算程序已就绪，两个引擎的动态链接均已核对。")

    def free_vram(self):
        smi = shutil.which("nvidia-smi", path=self.env["PATH"]) or "/usr/lib/wsl/lib/nvidia-smi"
        free = self.capture(smi, "--query-gpu=memory.free", "--format=csv,noheader,nounits")
        values = [int(x.strip()) for x in free.splitlines() if x.strip().isdigit()]
        need(values, "无法确认显卡可用内存。")
        return min(values)*2**20

    def prepare(self, cfg, ct, arm, root, *, checked=None):
        started=time.monotonic()
        gpu = arm == "gpu"
        self.check_cancel()
        folder = root / arm
        folder.mkdir(exist_ok=False)
        st.write(folder / "centers.txt", st.centers_text(cfg["points"]))
        if "plan" in cfg:
            import layout_model
            st.write(folder/"apertures.txt",layout_model.source_text(cfg["plan"]))
        if "point_targets" in cfg:
            st.write(folder / "point-targets.txt", st.targets_text(cfg["point_targets"]))
        if cfg["spectrum"] != "mono":
            st.write(folder / "spectrum.csv", st.incident_spectrum(cfg))
        geom = None
        if ct is not None:
            first, values, target = ct[:3]
            if len(ct)==4:
                st.write(folder/calibration.TABLE_FILE,ct[3])
            geom = first if isinstance(first, dict) else None
            n = None if geom is not None else first
            st.write(folder / "ct-material.u8", values)
            st.write(folder / "ct-target.bits", target)
            if geom is not None:
                cases = run_root(root).parent.parent / "cases"
                case_digest = st.sha(regular(cases / cfg["case_id"] / "case.json",
                                             "病例摘要文件缺失。"))
                st.write(folder / "ct-geometry.json",
                         dict(schema=1, format="studio-ct-geometry-1",
                              case_digest=case_digest, geometry_sha256=geo.sha256(geom),
                              geometry=geom))
            if gpu and not (self.session and self.session.reuse_geometry(folder)):
                if self.density_nav:
                    count=int(ct[3].splitlines()[0]) if len(ct)==4 else 5
                    st.write(folder / "phantom.json", density_geometry.geometry_bytes(
                        values,geom["shape"],geom["spacing_mm"],count))
                elif geom is not None:
                    st.write(folder / "phantom.json",
                             overlay.geometry_bytes_native(values, geom["shape"], geom["spacing_mm"]))
                else:
                    st.write(folder / "phantom.json", overlay.geometry_bytes(values, n))
        exact = gpu and ct is not None
        self.links(self.exe, arm, folder, exact, checked=checked)
        flags = native_settings(cfg, arm, cache_trial=self.cache_trial,pool_trial=self.pool_trial,
                                capacity=self.session.capacity if self.pool_trial else None)
        if ct is not None and len(ct)==4:
            flags["LAB_CT_DENSITY"]="1"
        spec=None
        primary="scoring_grid" in cfg
        if primary or "dose_grid" in cfg:
            import dosegrid,scoring
            spec = dosegrid.describe(geom, cfg["scoring_grid" if primary else "dose_grid"])
            st.write(folder / "dose-grid.json", spec)
            flags["LAB_DOSE_GRID"] = "1"
            if gpu:
                if self.session:
                    flags["LAB_CT_CAPACITY"]=str(self.session.capacity//50)
                minimum = (scoring.launch_bytes(spec,self.session.capacity if self.session else cfg["packets"]) if primary else
                           14*geo.count(geom) + dosegrid.estimate(geom, spec)["gpu_bytes"])
                if self.pool_trial in st.RESIDENT_FLIGHTS.values():
                    minimum+=geo.count(geom)  # One device byte per original material voxel.
                if self.pool_trial in ("fast-hybrid","fast-grouped"):
                    # Full 256-row double tables and row lists fit in 1 MiB.
                    minimum+=1<<20
                if self.pool_trial=="fast-grouped":
                    # 16 charged bins, two reused pre-step/photon buffers, CT planes and counters.
                    minimum+=18*int(flags["LAB_SLOTS"])*4+(32<<10)
                if self.influence:
                    minimum+=self.influence["gpu_bytes"]
                    # VRAM is reserved once. Every field, including a queued
                    # successor, still has to prove the exact same support.
                    st.write(folder/"support.u32",self.influence["support"])
                reserved = self.session.reserved if self.session else 0
                if minimum > reserved:
                    dosegrid.verify_capacity(minimum-reserved, self.free_vram(), "计分显存")
                if self.session:
                    self.session.reserved = minimum
        env = self.library_env(arm, exact)
        env.update(flags)
        if geom is not None:
            env["LAB_CT_GEOMETRY"] = "ct-geometry.json"
        packets = cfg["packets"] // int(flags["LAB_PACKET"])
        cmd = [self.exe, "pipeline" if gpu else "mt", "300", str(packets),
               str(cfg["seed"]), str(st.seed2(cfg["seed"])), "grid"]
        if self.session and self.pool_trial in st.CT_ACCELERATION:
            self.session.prepared_at[folder]=time.monotonic()-started
        return cmd,folder,env,geom,spec,flags

    def simulate(self, cfg, ct, arm, start, end, prepared=None):
        gpu = arm == "gpu"
        label = ({"woodcock":"显卡 Woodcock","walk":"显卡同材料加速","hybrid":"显卡综合加速","grouped":"显卡综合加速 · 优化调度"}.get(st.flight(cfg,arm),"显卡")
                 if gpu else f"Geant4 · {cfg['threads']} 线程")
        primary="scoring_grid" in cfg
        if primary or "dose_grid" in cfg:
            import dosegrid,scoring
        self.check_cancel()
        progress(start, f"正在准备{label}的输入和运行库。" if prepared is None else "已在上一次输运期间核对后续输入。")
        cmd,folder,env,geom,spec,flags=prepared or self.prepare(cfg,ct,arm,self.root)
        need(folder==self.root/arm,"预先提交的计算目录不匹配。")
        self.note("FLAGS " + json.dumps(flags, sort_keys=True))
        progress(start + 2, f"{label}正在输运光子和次级粒子。")
        with (folder / "run.log").open("xb", buffering=0) as output:
            if self.session:
                peak=self.session.field(cmd,folder,env,output,prepared is not None)
            else:
                peak=self.step(cmd, folder, env, output, f"{label}计算中断，详情见 {arm}/run.log")
        if primary:
            st.write(folder/"resources.json",dict(rss_bytes=peak,method="sampled /proc/PID/status VmHWM"))
        if gpu:
            charge = regular(folder / "urban-actions.csv", "未找到带电粒子边界记录。")
            with charge.open("rb") as f:
                need(f.readline(2048).rstrip().endswith(b"subcut,boundary_carry_MeV,subcut_carry_MeV"),
                     "带电粒子边界记录不完整，请核对编译缓存。")
        if "dose_grid" in cfg:
            extra = regular(folder / "dose-grid-energy.f64", "缺少独立计分结果。")
            need(extra.stat().st_size == dosegrid.estimate(geom, spec)["energy_bytes"],
                 "独立计分输出尺寸异常。")
        vox = geo.count(geom) if geom is not None else 300**3
        if gpu and ct is not None and not primary:
            dose = regular(folder / "dose.f32", "GPU 未写出三维剂量。")
            dest = self.root / "gpu.f32"
            need(dose.stat().st_size == vox * 4 and not os.path.lexists(dest),
                 "GPU 剂量网格尺寸不一致或文件已存在。")
            regular(folder / "ct-dose.csv", "GPU 未输出各材料的能量。")
            dose.rename(dest)
        if primary:
            block=regular(folder/"scored-blocks.f64","缺少计分范围内的逐批能量。")
            need(block.stat().st_size==scoring.launch_bytes(spec,cfg["packets"]) and
                 all(not os.path.lexists(folder/name) for name in
                     ("energy.f64","dose.f32","dose-grid-energy.f64","gtv-blocks.csv","ct-dose.csv")),
                 "计分块尺寸异常或产生了额外网格。")
        elif gpu and ct is not None and not cfg["save_grid"]:
            need(not os.path.lexists(folder / "energy.f64"), "精简模式意外写出原始网格。")
        else:
            grid = regular(folder / "energy.f64", f"{label}未写出三维能量网格。")
            need(grid.stat().st_size == vox * 8, f"{label}三维能量网格尺寸不一致。")
        if "plan" in cfg:
            regular(folder / "beam-sampling.csv",f"{label}结果中缺少射束角度计数。")
        for required in ("resident.csv", "batches.csv", "packet-hashes.csv"):
            regular(folder / required, f"{label}结果中缺少 " + required + "。")
        if ct is not None:
            if not primary:regular(folder / "gtv-blocks.csv", "未写出靶区逐批统计。")
            need((folder / "ct-material.u8").read_bytes() == ct[1]
                 and (folder / "ct-target.bits").read_bytes() == ct[2], "计算期间 CT 材料表或靶区发生变化。")
            if len(ct)==4:
                need(regular(folder/calibration.TABLE_FILE,"密度表丢失。").read_bytes()==ct[3],
                     "模拟期间 CT 密度表发生变化。")
            if geom is not None:
                saved = checked_json(folder / "ct-geometry.json", "运行几何摘要")
                need(saved.get("geometry") == geom and
                     saved.get("geometry_sha256") == geo.sha256(geom),
                     "计算期间 CT 几何发生变化。")
        progress(end, f"{label}已写出所选范围的逐批能量。" if primary else f"{label}已写出完整的三维剂量数据。")

    def execute(self, mode):
        if mode == "--build-media":
            self.use_density_nav()
            mode = "--build"
        if mode == "--rt-water-check":
            import rt_water_native
            with self.lock():
                self.doctor(require_gpu=False, include_nav=True)
                if self.exe.is_file() and not self.exe.is_symlink():
                    print("WATER_RUNTIME "+rt_water_native.runtime_signature(self), flush=True)
            return
        if mode == "--doctor":
            self.doctor(include_nav=True)
            if self.fresh and source_receipt.DENSITY_REQUIRED.issubset(self.ready["files"]):
                self.use_density_nav()
                release = checked_json(self.libs["gpu"] / "fingerprint.json", "能损样条记录")
                self.check_navigation(release["libraries"])
                self.links(self.nav / "lib" / "libaccel.so", "gpu", exact=True)
            progress(76, "计算环境检查通过。此次没有编译或运行模拟。")
            return
        if self.root:
            self.log = (self.root / "build.log").open("xb", buffering=0)
        try:
            self.check_cancel()
            with self.lock():
                if mode == "--rt-water":
                    import rt_water_native
                    return rt_water_native.execute(self, checked_json, regular, progress)
                if self.root:
                    request = regular(self.root / "request.json", "缺少模拟请求。")
                    need(request.stat().st_size <= 1024 * 1024, "模拟请求过大。")
                    original = st.sha(request)
                    components=mode=="--influence"
                    if components:
                        mode="--session-fast-grouped"
                    media=_SessionMedia() if POOL_TRIALS.get(mode)=="fast-grouped" else None
                    cfg, ct = job_config(self.root,media=media)
                    if mode in CACHE_TRIALS:
                        self.cache_trial=CACHE_TRIALS[mode]
                        native_settings(cfg,"gpu",cache_trial=self.cache_trial)
                        mode="--session"
                    if mode in POOL_TRIALS:
                        self.pool_trial=POOL_TRIALS[mode]
                        native_settings(cfg,"gpu",pool_trial=self.pool_trial)
                        mode="--session"
                    if ct is not None and (len(ct)==4 or
                            ("gpu" in st.modes(cfg) and isinstance(ct[0],dict) and density_geometry.needs_v3(ct[0]))):
                        self.use_density_nav()
                        need(self.nav.is_dir(), "该 CT 的外边界或密度分档需要已验证的 CT-v3 运行库。")
                    if components:
                        import influence_input
                        self.influence=influence_input.read(run_root(self.root),cfg,ct)
                        self.build=self.build.with_name(self.build.name+"-influence")
                        self.exe=self.build/"lattice_gpu"
                    need(original == st.sha(request), "读取时模拟请求发生变化。")
                    arms = st.modes(cfg)
                else:
                    self.log = tempfile.NamedTemporaryFile(prefix="studio-build-", suffix=".log",
                                                           dir=self.build.parent, delete=False)
                    progress(1, "此次编译记录保存在 " + self.log.name)
                    arms = ()
                self.doctor(not arms or "gpu" in arms, include_nav=True)
                self.compile()
                if mode=="--session":
                    self.session = CTWorker(self,media=media)
                    try:
                        self.session.serve(cfg,ct,original)
                    finally:
                        self.session.close()
                    return
                for i, arm in enumerate(arms):
                    need(original == st.sha(self.root / "request.json"), "计算请求已改变，已停止。")
                    self.simulate(cfg, ct, arm, 21 + (27 * i), 47 if len(arms) == 2 and not i else 75)
                self.check_cancel()
                if self.root:
                    need(original == st.sha(self.root / "request.json"), "计算期间任务请求发生变化。")
                    if ct is not None:
                        cases = run_root(self.root).parent.parent / "cases"
                        need(material_map(cases, cfg) == ct, "计算期间病例发生变化。")
                    progress(76, "原始模拟完成，准备核对材料、剂量与统计误差。")
                else:
                    progress(76, "编译与两个引擎的动态链接检查完成。")
        except BaseException:
            self.note(traceback.format_exc())
            raise
        finally:
            if self.log is not None:
                self.log.close()


class CTWorker:
    """Single-use CT worker. The desktop remains the only checkpoint owner."""
    def __init__(self, backend, *, media=None):
        self.driver=backend
        self.media=media
        self.child=None
        self.inputs=None
        self.header=b""
        self.records={}
        self.index=0
        self.cache=None
        self.reserved=0
        self.prepared_at={}

    def reuse_geometry(self, folder):
        # The caller has compared CT bytes and the complete fixed request.
        # Give the desktop verifier the original file for every field, even
        # after the previous staging directory has been reclaimed.
        if self.cache is None:
            return False
        path=regular(Path(self.cache.name)/"phantom.json","常驻 CT 几何文件丢失。")
        os.link(path,folder/"phantom.json")
        return True

    def serve(self, cfg, ct, digest):
        d=self.driver
        owner=run_root(d.root)
        flight=st.session_flight(d.pool_trial)
        need(owner!=d.root and cfg["engine"]=="gpu" and st.flight(cfg)==flight
             and "scoring_grid" in cfg and ct and isinstance(ct[0],dict),
             "常驻计算仅支持原生 CT 固定计分任务。")
        plan=checked_json(owner/"request.json","累计任务")
        need("scoring" in plan and plan["engine"]=="gpu" and
             (not plan["adaptive"] or (st.regional_precision(plan) and d.pool_trial in st.CT_ACCELERATION))
             and st.flight(plan)==flight,"常驻任务类型不匹配。")
        if d.pool_trial in st.LARGE_TRIALS:
            need(plan.get("case_id")=="ctsynthetic" and plan["packets"] in (200,9800)
                 and plan["scoring"]["storage"]=="full","大样本实验应完整保留分块计分。")
        if d.pool_trial in st.CT_ACCELERATION:
            need(st.ct_acceleration(plan)==d.pool_trial,"CT 加速模式与原始任务不匹配。")
        self.plan=plan
        sizes=st.segment_plan(plan)
        self.capacity=max(sizes)
        self.first_ct=ct
        self.owner=owner
        self.first_index=next((i for i in range(len(sizes)) if
            1+(plan["seed"]-1+i*st.SEGMENT_STRIDE)%1_000_000_000==cfg["seed"]),None)
        need(self.first_index is not None and cfg==st.segment_config(plan,self.first_index),
             "常驻起始位置与原始任务不匹配。")
        prepared=None
        while True:
            d.check_cancel()
            need(digest==st.sha(d.root/"request.json"),"任务请求已改变。")
            self.following=None
            d.simulate(cfg,ct,"gpu",21,75,prepared)
            d.check_cancel()
            need(digest==st.sha(d.root/"request.json") and
                 material_map(owner.parent.parent/"cases",cfg,media=self.media)==self.first_ct,
                 "计算期间输入已改变。")
            d.log.close()
            d.log=None
            progress(76,"本次输运和输入核验完成。")
            print("FIELD_DONE",d.root.name,flush=True)
            if self.following is None:
                line=sys.stdin.buffer.readline(64)
                if not line:
                    return
                path,cfg,ct,digest=self.request(line,self.index)
                prepared=None
            else:
                (path,cfg,ct,digest),prepared=self.following
            d.root=path
            d.log=(path/"build.log").open("xb",buffering=0)
            d.note("SESSION continuing checked build and CT geometry")
            progress(16,"复用已核验的 GPU 环境与常驻 CT。")
            progress(20,"已核对常驻计算输入。")

    def request(self,line,offset):
        key=line.decode("ascii").strip()
        need(re.fullmatch(st.RUN_ID,key),"常驻进程收到无效的项目编号。")
        path=self.owner/"staging"/key
        need(run_root(path)==self.owner and path.resolve(strict=True)==path and path.is_dir(),
             "常驻任务目录异常。")
        request=regular(path/"request.json","缺少请求。")
        need(request.stat().st_size<=1024*1024,"模拟请求过大。")
        digest=st.sha(request)
        cfg,ct=job_config(path,media=self.media)
        need(cfg==st.segment_config(self.plan,self.first_index+offset) and
             ct==self.first_ct and digest==st.sha(request),
             "常驻计算的顺序、几何、材料或方案已改变。")
        return path,cfg,self.first_ct,digest

    def _can_precheck(self):
        if self.driver.pool_trial!="fast-grouped" or (self.owner/"pause.request").exists():
            return False
        done=self.first_index+self.index+1
        total=len(st.segment_plan(self.plan))
        return done<total and not (st.regional_precision(self.plan) and st.regional_check(done,total))

    def prime(self):
        # Only examine the already-running immutable executable and its
        # mapped CT libraries. Receive a credit before touching any next
        # request, CT, score file or device. WAIT discards this local proof.
        checked=None
        extra=0.
        if self._can_precheck():
            start=time.monotonic()
            checked=self.driver.precheck_runtime()
            extra=time.monotonic()-start
        # One credit from the desktop. If disk space or host memory is
        # tight, WAIT preserves the ordinary serial checkpoint path.
        line=sys.stdin.buffer.readline(64)
        if not line:
            raise Cancelled()
        if line==b"WAIT\n" or (self.owner/"pause.request").exists():
            return
        if st.regional_precision(self.plan):
            # Only the desktop can grant a new credit after checking the
            # current segment. The worker must reject speculative histories.
            need(not st.regional_check(self.first_index+self.index+1,self.plan["packets"]//100),
                 "分区精度检查点应先完成联合判断，不能提前输运下一段。")
        request=self.request(line,self.index+1)
        path,cfg,ct,digest=request
        prepared=self.driver.prepare(cfg,ct,"gpu",path,checked=checked)
        if checked is not None:
            self.prepared_at[path/"gpu"]+=extra
        need(digest==st.sha(path/"request.json"),"预备计算请求已改变。")
        self.following=request,prepared

    def complete_write(self,folder,output):
        # The child is already computing the next field. The receipt is
        # renamed only after the writer validates and closes the grid.
        ready=folder/"score-summary.ready"
        start=time.monotonic()
        while not ready.exists():
            self.driver.check_cancel()
            need(self.child.poll() is None and time.monotonic()-start<180,
                 "后台计分文件未能按时写完，请检查磁盘和计算日志。")
            time.sleep(.025)
        ready=regular(ready,"缺少后台计分记录。")
        need(ready.stat().st_size<=1024,"后台计分记录过长。")
        data=ready.read_bytes()
        need(data.startswith(b"scored_cells=") and data.count(b"\n")==2,
             "后台计分记录不完整。")
        output.write(data)

    def submit(self,cmd,folder,env):
        d=self.driver
        # Include the realized grid, plan, runtime flags and material files.
        # Never let a new field silently use an incompatible shared context.
        identity=(tuple(sorted(env.items())),{p.name:st.sha(p) for p in folder.iterdir()
                   if p.name not in ("libraries.log","proof.txt","phantom.json","run.log")})
        if self.child is None:
            self.inputs=identity
            self.cache=tempfile.TemporaryDirectory(prefix=".ct-session-",dir=run_root(d.root))
            try:
                os.link(folder/"phantom.json",Path(self.cache.name)/"phantom.json")
            except OSError:
                self.cache.cleanup()
                self.cache=None  # non-NTFS volumes may not support hard links
            d.note("SESSION start "+json.dumps(list(map(str,cmd))))
            self.child=subprocess.Popen(cmd,cwd=folder,env=dict(env,LAB_CT_SESSION="1"),
                                        stdin=subprocess.PIPE,stdout=subprocess.PIPE,
                                        stderr=subprocess.STDOUT,start_new_session=True)
        else:
            need(identity==self.inputs,"输入与已加载的 GPU 数据不符。")
            for name,data in self.records.items():
                st.write(folder/name,data)
            msg=" ".join([folder.parent.name,*map(str,cmd[3:6])])
            d.note("SESSION field "+msg)
            self.child.stdin.write((msg+"\n").encode("ascii"))
            self.child.stdin.flush()

    def field(self,cmd,folder,env,output,started_early):
        d=self.driver
        if folder in self.prepared_at:
            output.write(f"ct_input_s={self.prepared_at.pop(folder):.9f}\n".encode("ascii"))
        if not started_early:
            self.submit(cmd,folder,env)
        if self.index:
            output.write(b"session_reused=1\n"+self.header)
            output.write(f"session_prequeued={int(started_early)}\n".encode("ascii"))
        proc=self.child
        high=0
        pending=bytearray()
        prefix=bytearray()
        started=False
        while True:
            d.check_cancel()
            try:
                for row in Path(f"/proc/{proc.pid}/status").read_text().splitlines():
                    if row.startswith("VmHWM:"):
                        high=max(high,int(row.split()[1])*1024)
            except (OSError,ValueError):
                pass
            if not select.select([proc.stdout],[],[],.3)[0]:
                continue
            buf=os.read(proc.stdout.fileno(),65536)
            if not buf:
                output.write(pending)
                raise Problem("常驻 GPU 进程意外退出，请检查 gpu/run.log。")
            pending.extend(buf)
            while b"\n" in pending:
                n=pending.index(10)+1
                line=bytes(pending[:n])
                del pending[:n]
                if line==b"LMC_FIELD_START\n":
                    need(not started,"重复启动 GPU 输运。")
                    started=True
                    # WSL cudaMemGetInfo can omit other Windows applications.
                    # Query physical headroom while the GPU runs this field.
                    free=d.free_vram()
                    self.prime()
                    proc.stdin.write(f"VRAM {free} {int(self.following is not None)}\n".encode("ascii"))
                    proc.stdin.flush()
                elif line==b"LMC_FIELD_DONE\n":
                    need(started and not pending,"常驻 GPU 返回了不完整的记录。")
                    if not self.index:
                        self.header=bytes(prefix)
                        self.records={name:regular(folder/name,"缺少初始化记录。").read_bytes()
                                      for name in ("gamma-nodes.csv","photon-sequence.csv")}
                    if self.following is not None:
                        (path,_,_,digest),prepared=self.following
                        need(digest==st.sha(path/"request.json"),"预备计算请求已改变。")
                        d.check_cancel()
                        self.submit(*prepared[:3])
                        self.complete_write(folder,output)
                    self.index+=1
                    d.note("SESSION completed "+str(self.index))
                    return high or None
                else:
                    if not started and not self.index:
                        prefix.extend(line)
                    output.write(line)

    def close(self):
        try:
            self._stop()
        finally:
            if self.cache:
                self.cache.cleanup()

    def _stop(self):
        if self.child is None:
            return
        failed=sys.exc_info()[0] is not None
        with self.child as proc:
            if failed and proc.poll() is None:
                proc.terminate()
            try:
                proc.communicate(timeout=8 if failed else 90)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.communicate()
            if not failed:
                need(proc.returncode==0,"常驻 GPU 进程关闭异常。")


def main(argv):
    try:
        root = None
        if len(argv) == 2 and argv[0] in ("--job","--rt-water","--influence","--session",*CACHE_TRIALS,*POOL_TRIALS):
            path = Path(argv[1])
            need(path.is_dir() and not path.is_symlink() and
                 re.fullmatch(st.RUN_ID, path.name), "请选择已创建的模拟任务目录。")
            owner = run_root(path)
            root = path.resolve(strict=True)
            need(root.name == path.name and run_root(root) == owner.resolve(strict=True),
                 "任务目录名称有误。")
            if cancellation_requested(root):
                raise Cancelled()
        else:
            need(argv in (["--doctor"], ["--build"], ["--build-media"], ["--rt-water-check"]), "请选择环境检查、编译或模拟任务。")
        backend = Backend(root)
        for sig in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP):
            signal.signal(sig, backend.interrupt)
        backend.execute(argv[0])
        return 0
    except (Cancelled, KeyboardInterrupt):
        print("PROGRESS 76 任务已取消，保留已生成的记录。", flush=True)
        return 130
    except (Problem, ValueError) as exc:
        message = str(exc)
    except FileExistsError:
        message = "该任务已经有输出文件，请创建新的任务。"
    except PermissionError:
        message = "WSL 无法读写所需目录，请检查任务目录和编译缓存权限。"
    except FileNotFoundError:
        message = "缺少运行所需的文件，请先运行环境检查。"
    except OSError as exc:
        message = ("磁盘空间不足，请为模拟结果和编译缓存预留空间。"
                   if exc.errno == errno.ENOSPC else "读取或写入计算文件失败，请检查磁盘和日志。")
    except Exception:
        message = "计算准备失败，请检查 WSL 环境和编译日志。"
    print("ERROR", " ".join(message.splitlines()), flush=True)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
