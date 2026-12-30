"""Local-only cases and simulation records for LatticeGPU Studio.

An interrupted run never becomes a completed entry. Each run has a new
directory. The original request, transport logs, tables, configuration and
array digests survive conversion to compact dose arrays.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
import hashlib
import os
from pathlib import Path
import re
import secrets
import shutil
import sys

import anatomy
import display
import geometry as geo
import measure
import settings as st
from settings import check, read, sha

HOME = Path(__file__).resolve().parent
HISTORY = "job.json"
RECEIPT = "checksums.json"
PHASES = {"complete": "模拟完成", "cancelled": "已取消", "error": "任务未完成",
          "running": "已创建任务", "paused": "已暂停"}


def private_dir():
    override = os.environ.get("LATTICE_DATA")
    if override:
        path = Path(override).expanduser()
        check(path.is_absolute(), "请把 LATTICE_DATA 设置为本机数据目录的完整路径。")
        return path.resolve()
    return HOME.parent.parent / "LatticeMCPrivate"


def initialize(root):
    root = root.resolve()
    check(root != Path(root.anchor) and HOME not in (root, *root.parents),
          "请选择与软件分开的本机数据目录。")
    if os.name == "nt":
        check(re.fullmatch(r"[A-Za-z]:", root.drive), "请选择本机盘符上的数据目录。")
    root.mkdir(exist_ok=True, parents=True)
    marker = root / ".gitignore"
    if not marker.exists():
        st.write(marker, b"# Local data only\n*\n")
    for key in ("cases", "results"):
        path = root / key
        path.mkdir(exist_ok=True)
        check(not path.is_symlink() and path.resolve().parent == root, "数据目录不应指向其他位置。")
    return root


def identifier():
    return datetime.now().strftime("%Y%m%d-%H%M%S-") + secrets.token_hex(4)


def folder(parent, key, pattern=st.RUN_ID):
    check(type(key) is str and re.fullmatch(pattern, key), "编号格式有误。")
    path = parent / key
    check(path.is_dir() and not path.is_symlink() and path.resolve().parent == parent.resolve(),
          "本机未找到该项目。")
    return path


def regular(path):
    check(not path.is_symlink() and path.is_file() and path.resolve().parent == path.parent.resolve(),
          "项目文件不完整或存在外部链接。")
    return path


def case_entry(cases, key):
    import rt_store
    path = folder(cases, key, st.CASE_ID)
    regular(path / "case.json")
    info = anatomy.verify(path)
    cfg = st.example(cases, key)
    if not info.get("layout_pending"):
        cfg = st.validated(cfg,cases)
    ref = read(path / "audit.json")
    mode = "虚拟平扫" if ref["virtual"] else "轴位 CT"
    note = mode + (" · 与原掩膜一致" if ref["reference_mask_checked"] else " · 已核对轮廓引用")
    if ref.get("calibration"):
        model=ref["calibration"]
        note += (f" · 密度标定 {model['curve']['width_g_cm3']:g} g/cm³ 分档"
                 f" · {sum(r['voxels']>0 for r in model['table'])} 种在用材料")
    title = "合成 CT 练习模型" if key in ("ctdemo","ctvncdemo") else "本机项目 " + key[2:].upper()
    digest = sha(path / "case.json")
    attached = rt_store.summary(path, digest)
    return dict(id=key, title=title + (f' · {len(cfg["points"])} 球' if cfg["points"] else " · 待布球"),
                points=cfg["points"], note=note, point_targets=cfg.get("point_targets"),
                structures=anatomy.structures.public(info.get("structures")),
                preview=info.get("preview"), preview_path="cases/" + key + "/preview.png",
                axial="cases/" + key + "/z/",
                geometry=info.get("geometry"), grid_mm=info.get("grid_mm"),
                ct=info.get("ct"), gtv_ml=info.get("gtv_ml"),
                z_mm=info.get("z_mm"), z_index=info.get("z_index"),
                digest=digest, **({"hospital": attached} if attached else {}))


def view_entry(cases, key):
    import geometry as geo
    path = folder(cases, key, st.CASE_ID)
    source = regular(path / "view.json")
    meta = read(source)
    g = geo.validate(meta["geometry"])
    image = regular(path / "scan.i16")
    st.check(meta["schema"] == 1 and g["kind"] == geo.KIND_NATIVE and not (path / "case.json").exists()
             and image.stat().st_size == 2*geo.count(g) and sha(image) == meta["hashes"]["scan.i16"],
             "只读 CT 校验失败，请重新导入。")
    return dict(id=key, title=f"本机项目 {key[2:].upper()} · CT 只读", read_only=True,
                points=[], structures=[], geometry=g, ct=g["shape"], digest=sha(source),
                note="未找到 RTSTRUCT，当前仅可浏览 CT")


def catalog(cases):
    entries = []
    images = {}
    invalid = 0
    for d in sorted(cases.iterdir(), key=lambda a: a.name):
        if re.fullmatch(st.CASE_ID, d.name):
            try:
                if (d / "view.json").exists():
                    entries.append(view_entry(cases, d.name))
                    continue
                item = case_entry(cases, d.name)
                hashes = read(d / "case.json")["hashes"]
                group = (hashes["scan.i16"], hashes["gtv.bits"])
                images.setdefault(group, []).append(item)
                entries.append(item)
            except (OSError, ValueError, TypeError, KeyError, IndexError, OverflowError):
                invalid += 1
    for group in images.values():
        if len(group) > 1:
            base = group[0]["id"][2:].upper()
            for index, item in enumerate(group, 1):
                item["title"] = f'影像 {base} · 布点 {index} · {len(item["points"])} 球'
                item["note"] += f" · 同一影像和靶区有 {len(group)} 套布点"
    entries.sort(key=lambda x: (-len(x["points"]), x["id"]))
    return entries, invalid


def provenance(*, compute_only=False):
    groups = ["src/*", "src/ct_input/*", "resources/*.csv", "*.py", "run.sh", "rect/rect_input.py",
              "rect/rect_input_native.py", "CMakeLists.txt",
              "ui/**/*.html", "ui/**/*.js", "ui/**/*.css", "ui/**/*.py",
              "physics/*.cc", "physics/*.hh", "rect/nav/*.hh", "rect/nav/*.py", "rect/nav/StudioCt.cmake", "rect/nav/v2-build.py.txt", "research/*.py", "research/*.html"]
    # Long-job checkpoints compare computation files only. Avoid opening
    # unrelated assets just to discard their hashes on every segment.
    files = {p.relative_to(HOME).as_posix(): sha(p)
             for pattern in groups
             if not compute_only or not pattern.startswith(("ui/", "research/"))
             for p in HOME.glob(pattern) if p.is_file()}
    return dict(version=st.VERSION, python=sys.version.split()[0],
                data_order="xyz-z-fastest-little-endian", components=files)


def request(results, cases, config):
    cfg = st.validated(config, cases)
    # Normalize only new submissions. Old, independently stopped runs must
    # still verify against the exact request recorded by their producer.
    if cfg["adaptive"] and cfg["engine"] == "pair":
        cfg["long_run"] = True
    if "plan" in cfg:
        import layout_design,layout_store
        layout_store.require_snapshot(layout_design.Context(cases/cfg["case_id"]),cfg)
    # Peak disk space includes the temporary energy arrays and the final
    # arrays, the embedded report, potential CT material grids and logs.
    if cfg["phantom"]=="case":
        g=geo.from_case(cases/cfg["case_id"])
    else:
        g=geo.make_legacy(1,[300,300,300])
    if st.is_long(cfg):
        import longjob
        longjob.space(results,cfg,cases)
    else:
        voxels=geo.count(g)
        per_arm=voxels*8 + voxels*4 + voxels*8 + 24_000_000
        free = shutil.disk_usage(results).free
        needed = per_arm * len(st.modes(cfg)) + 100_000_000
        if "dose_grid" in cfg:
            import dosegrid
            spec = dosegrid.describe(g, cfg["dose_grid"])
            cost = dosegrid.estimate(g, spec, len(st.modes(cfg)))
            dosegrid.verify_capacity(cost["host_peak_bytes"], dosegrid.available_memory(), "计分内存")
            dosegrid.verify_capacity(needed + cost["disk_bytes"], free, "任务磁盘空间")
        else:
            check(free >= needed, f"可用空间不足。每个计算引擎运行时需要约 {per_arm/1e6:.0f} MB，另需报告和日志空间。")
    import dosegrid
    receipt = provenance()
    receipt["volume_statistics"] = dosegrid.VOLUME_SCHEMA
    if "scoring" in cfg:
        import study_profiles, research_trace
        receipt["dose_profiles"]=study_profiles.SCHEMA
        receipt["source_ledger"]=research_trace.SCHEMA
    if cfg["phantom"] == "case":
        receipt["case_digest"] = sha(cases / cfg["case_id"] / "case.json")
        receipt["geometry_sha256"] = geo.sha256(g)
    if st.is_long(cfg):
        import hashlib
        receipt["input_digest"] = hashlib.sha256(st.canonical(cfg)).hexdigest()
    path = results / identifier()
    path.mkdir(exist_ok=False)
    st.write(path / "request.json", cfg)
    st.write(path / "version.json", receipt)
    return path


def time_from_id(key):
    return datetime.strptime(key[:15], "%Y%m%d-%H%M%S").strftime("%Y-%m-%d %H:%M:%S")


def initial(path):
    return dict(id=path.name, version=st.VERSION, config=read(regular(path / "request.json")),
                state="running", started=time_from_id(path.name), report="",
                phase=PHASES["running"], detail="正在核对本机输入。", progress=0)


def terminal(job, status, detail):
    check(status in ("complete", "error", "cancelled", "paused"), "任务状态错误。")
    job = dict(job, state=status, phase=PHASES[status], detail=detail)
    if st.is_long(job["config"]):
        job["resumable"] = status != "complete"
        if "live" in job:
            job["live"] = dict(job["live"], pausing=False, eta_s=None)
    if status == "complete":
        job.update(progress=100, report="results/" + job["id"] + "/report.html")
    return job


def persist(path, job):
    check(path.name == job["id"], "任务目录与编号不一致。")
    temp = path / ("status-" + secrets.token_hex(6) + ".tmp")
    st.write(temp, job)
    temp.replace(path / HISTORY)


def read_history(results, cases):
    entries = []
    current_engine = None
    for path in sorted(results.iterdir(), key=lambda p: p.name, reverse=True):
        if not re.fullmatch(st.RUN_ID, path.name) or not (path / HISTORY).is_file():
            continue
        try:
            path = folder(results, path.name)
            job = read(regular(path / HISTORY))
            check(job["id"] == path.name and job["state"] in PHASES, "记录不完整。")
            check(job["config"] == st.validated(read(regular(path / "request.json")), cases),
                  "记录和任务设置不符。")
            if job["state"] == "complete":
                stamp = read(regular(path / RECEIPT))
                check(stamp["id"] == job["id"] and regular(path / "report.html")
                      and stamp.get("files", {}).get("request.json") == sha(path / "request.json"),
                      "缺少已核对的报告。")
                job = terminal(job, "complete", job["detail"])
                # Very early 0.11 results predate version.json; their version
                # is recorded in measurement.json.  Keep them readable.
                if (path / "version.json").exists():
                    job["version"] = read(regular(path / "version.json"))["version"]
                else:
                    job["version"] = read(regular(path / "measurement.json"))["version"]
            elif st.is_long(job["config"]):
                import longjob
                job["live"]=longjob.restore_live(path,job["config"])
                job["report"]=""
                job["resumable"]=True
                if job["state"]=="running":
                    job=terminal(job,"paused","上次计算中断，可从已保存的完整计算段继续。")
                # Only annotate this view. Keep saved progress and original
                # parameters readable across releases, even with a different engine.
                import research_trace
                try:
                    if current_engine is None:
                        current_engine = research_trace.compute_version(provenance(compute_only=True))
                    saved = read(regular(path / "version.json"))
                    compatible = research_trace.compute_version(saved) == current_engine
                    reason = "计算版本不同，请用原版本续算，或载入参数新建任务。"
                except (OSError, ValueError, KeyError, TypeError, AttributeError, OverflowError):
                    compatible = False
                    reason = "无法核对原计算版本，已保留进度。请检查原始任务记录。"
                if not compatible:
                    job["resumable"] = False
                    previous = job.get("detail") if job["state"] == "error" else ""
                    job["detail"] = reason + (" " + previous if isinstance(previous,str) and previous else "")
            elif job["state"] == "running":
                job = terminal(job, "error", "上次工作台关闭时任务尚未登记完成，已保留已有文件。")
            else:
                job["report"] = ""
        except (OSError, ValueError, KeyError, TypeError, IndexError, OverflowError):
            job = dict(id=path.name, config=None, state="error", phase=PHASES["error"], detail="记录或原病例已变更，请检查任务目录。",
                       started=path.name[:15], progress=0, report="")
        entries.append(job)
    return entries


def recorded_paths(root, cfg):
    for key in ("measurement.json", "positions.csv", "request.json", "report.html"):
        yield regular(root / key)
    for key in ("version.json", "experiment.json", "build.log", "driver.log", "driver-errors.log"):
        if (root / key).exists():
            yield regular(root / key)
    if "dose_grid" in cfg or "scoring" in cfg:
        yield regular(root / "dose-grid-mass.f64")
    if "scoring" in cfg and (root / "profiles.csv").exists():
        yield regular(root / "profiles.csv")
    if cfg.get("scoring",{}).get("storage","standard")=="standard" and "scoring" in cfg:
        yield regular(root / "study-index.i32")
    for arm in st.modes(cfg):
        yield regular(root / (arm + ".f32"))
        parent = folder(root, arm, r"(cpu|gpu)")
        for file in sorted(parent.iterdir()):
            if file.name == "energy.f64" and not cfg["save_grid"]:
                continue
            if file.is_file():
                yield regular(file)


_RECEIPT_PARALLEL_BYTES = 32 << 20
_RECEIPT_BUFFER_BYTES = 1 << 20


def _receipt_resources():
    """Return a ready worker and two buffers, or stay on the serial path."""
    try:
        cpus = getattr(os, "process_cpu_count", os.cpu_count)
        if (cpus() or 1) <= 2:
            return None
        a, b = bytearray(_RECEIPT_BUFFER_BYTES), bytearray(_RECEIPT_BUFFER_BYTES)
        pool = ThreadPoolExecutor(max_workers=1, thread_name_prefix="receipt-sha")
    except (MemoryError, OSError, RuntimeError):
        return None
    # ThreadPoolExecutor starts its thread lazily. Fail over only before
    # reading data. Never discard a failed hash update or an input error.
    try:
        pool.submit(bool).result()
    except BaseException as error:
        pool.shutdown(wait=True)
        if isinstance(error, (MemoryError, OSError, RuntimeError)):
            return None
        raise
    return pool, a, b


def _receipt_blocks_sha(path):
    """Independently reread every byte in order, overlapping only I/O and SHA."""
    before = path.stat()
    if before.st_size < _RECEIPT_PARALLEL_BYTES:
        return sha(path)
    resources = _receipt_resources()
    if resources is None:
        return sha(path)
    pool, current, spare = resources
    with pool, path.open("rb", buffering=0) as stream:
        check(os.path.samestat(before, os.fstat(stream.fileno())), "逐批计分文件已被替换。")
        digest = hashlib.sha256()
        pending = None
        total = 0
        while True:
            n = stream.readinto(current)
            check(n is not None and 0 <= n <= len(current), "逐批计分文件读取失败。")
            if not n:
                break
            total += n
            check(total <= before.st_size, "逐批计分文件在读取时增大。")
            # The worker owns only the preceding buffer. Wait before using
            # the hash state again or giving the buffer back to readinto().
            if pending is not None:
                pending.result()
            pending = pool.submit(digest.update, memoryview(current)[:n].toreadonly())
            current, spare = spare, current
        if pending is not None:
            pending.result()
        after = regular(path).stat()
        check(total == before.st_size == after.st_size and os.path.samestat(before, after)
              and before.st_mtime_ns == after.st_mtime_ns, "逐批计分文件在读取时发生变化。")
        return digest.hexdigest()


def digest_record(root, verified):
    cfg = verified["config"]
    files = {}
    for file in recorded_paths(root, cfg):
        key = file.relative_to(root).as_posix()
        if key in ("gpu.f32", "cpu.f32"):
            value = verified["devices"][file.stem]["dose_sha256"]
        elif file.name == "energy.f64":
            value = verified["devices"][file.parent.name]["energy_sha256"]
        elif file.name == "blocks.f64" and "scoring" in cfg:
            value = _receipt_blocks_sha(file)
        else:
            value = sha(file)
        files[key] = value
    if cfg["save_grid"]:
        check(all(arm + "/energy.f64" in files for arm in st.modes(cfg)), "缺少请求保留的原始能量网格。")
    return dict(schema=1, id=root.name, files=files)


def finalize(path, cases, measurement, *, compact=False):
    """Make verified files discoverable only after the report is complete."""
    cfg = measurement["config"]
    check(st.validated(read(path / "request.json"), cases) == cfg, "模拟参数在输出前发生改变。")
    checked = measure.validate_result(path, cases)
    check(measurement == checked, "内存读数和保存的读数不一致。")
    if not (path / "report.html").exists():
        display.write_report(path, cases, checked)
    else:
        check(regular(path / "report.html").read_bytes() == display.make(path, cases, checked),
              "现有报告不能由当前数据复算，已保留原文件。")
    record = digest_record(path, checked)
    if (path / RECEIPT).exists():
        check(read(regular(path / RECEIPT)) == record, "与原有校验记录不符。")
    else:
        st.write(path / RECEIPT, record)
    # Only the new job owned by the worker may drop temporary energy files,
    # after full reconstruction checks, and only for the compact option.
    if compact and not cfg["save_grid"]:
        energy_arms = [a for a in st.modes(cfg) if checked["devices"][a]["energy_sha256"] is not None]
        for arm in energy_arms:
            temp = regular(path / arm / "energy.f64")
            check(temp.stat().st_nlink == 1 and sha(temp) == checked["devices"][arm]["energy_sha256"],
                  "临时能量网格变更，已保留。")
        for arm in energy_arms:
            (path / arm / "energy.f64").unlink()
    return detail(checked)


def detail(m):
    samples = m["locations"]
    count = len(m["config"]["points"])
    counts = [d["photons"] for d in m["devices"].values()]
    coverage = f"{count} 个球心，{len(samples)} 处读数。"
    if len(set(counts)) == 1:
        coverage += ("每端 " if len(counts) == 2 else "") + f"{counts[0]:,} 个入射光子。"
    if "scoring" in m["config"]:
        counts_by_state=[x["state"] for x in samples if x["role"] in ("GTV","OAR")]
        if "partial" in counts_by_state or "unscored" in counts_by_state:
            coverage+=f'部分覆盖 {counts_by_state.count("partial")} 项，未计分 {counts_by_state.count("unscored")} 项。'
    if m["change_pct"] is not None:
        coverage += f'肿瘤均值相对差 {m["change_pct"]:+.2f}%。'
    if any(u["met"] is False for u in m["devices"].values()):
        coverage += "已到包数上限，统计目标未全部达到。"
    if min(u["blocks"] for u in m["devices"].values()) < 6:
        coverage += "本次是小样本试跑。"
    return coverage


def verify(path, cases):
    cfg = st.validated(read(regular(path / "request.json")), cases)
    ref = read(regular(path / RECEIPT))
    actual = measure.validate_result(path, cases)
    check(actual["config"] == cfg and ref.get("id") == path.name
          and isinstance(ref.get("files"), dict), "任务文件与完成时的记录不同。")
    if actual["version"] == st.VERSION:
        check(digest_record(path, actual) == ref, "任务文件与完成时的记录不同。")
    else:
        # Historical producers wrote different sets of auxiliary files (for
        # example the g4-photon-source cache).  Trust the stored receipt's
        # own file list rather than requiring today's complete file set.
        for key, digest in ref["files"].items():
            check(sha(regular(path / key)) == digest, "任务文件与完成时的记录不同。")
    return actual
