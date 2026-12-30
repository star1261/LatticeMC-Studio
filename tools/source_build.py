"""Windows entry point for a clean source-only WSL installation."""
from __future__ import annotations

import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
import tempfile

from . import native
from .workspace import ROOT, child, read_json, record, require


def prefix_path(path):
    require(isinstance(path, str) and re.fullmatch(r"/(?:[a-zA-Z0-9_+.-]+/)+[a-zA-Z0-9_+.-]+", path)
            and all(item not in (".", "..") for item in path.split("/"))
            and PurePosixPath(path).parts[1] not in ("dev", "proc", "sys", "mnt", "run", "boot", "etc"),
            "请使用 WSL 内的专用 Linux 目录，例如 /opt/latticemc-source/0.15。")
    return path


def select(out):
    """Use a matched pair. Do not combine a stale distro and a new runtime."""
    selection = child(out, "verify/source-runtime.json")
    if not selection.exists():
        return
    profile = read_json(selection)
    require(isinstance(profile, dict) and set(profile) == {"prefix", "wsl"} and
            isinstance(profile["wsl"], str) and profile["wsl"], "本地计算环境记录不完整。")
    env = {"LATTICE_WSL": native.distribution(profile["wsl"]),
           "LATTICE_RUNTIME": prefix_path(profile["prefix"]) + "/runtime"}
    if any(os.getenv(key) and os.getenv(key) != value for key, value in env.items()):
        return
    os.environ.update(env)


def bootstrap(args, source, out):
    require(os.name == "nt", "请从 Windows PowerShell 调用此入口。")
    require(args.wsl and not (args.offline and args.install_deps),
            "请指定 WSL 发行版。离线模式不能安装系统依赖。")
    distro = native.distribution(args.wsl)
    prefix = prefix_path(args.prefix)
    wsl = Path(os.environ["SystemRoot"]) / "System32/wsl.exe"
    require(wsl.is_file(), "需要 WSL 2 和 Ubuntu 24.04。")
    launch = [str(wsl), "-d", distro, "-u", "root", "--cd", "/",
              "--exec", "/usr/bin/python3", "-I", "-B", "-u",
              native._linux_path(str(ROOT / "tools/native/bootstrap.py")),
              "--source", native._linux_path(str(source)), "--prefix", prefix]
    if args.jobs is not None:
        launch.extend(["--jobs", str(args.jobs)])
    if args.archives:
        archive = args.archives.resolve(strict=True)
        require(archive.is_dir(), "请指定公开依赖压缩包目录。")
        launch.extend(["--archives", native._linux_path(str(archive))])
    if args.install_deps:
        launch.append("--install-deps")
    if args.offline:
        launch.append("--offline")
    print(f"WSL 2 发行版 {distro}，独立目录 {prefix}", flush=True)
    subprocess.run(launch, env=dict(os.environ, WSL_UTF8="1"), check=True)
    os.environ.update(LATTICE_WSL=distro, LATTICE_RUNTIME=prefix + "/runtime")
    require(native.run(source, ["--doctor"]) == 0, "从 Windows 调用计算引擎检查失败。")
    record(child(out, "verify/source-runtime.json"), {"prefix": prefix, "wsl": distro})
    print("新环境已经通过编译和链接检查。请用 studio.py smoke 实测 CPU 与 GPU。", flush=True)


def smoke(source, out):
    """Never inspect the normal case library, including on failure."""
    env = dict(os.environ, PYTHONUTF8="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    root = Path(tempfile.mkdtemp(prefix="transport-", dir=out / "tmp"))
    env["LATTICE_DATA"] = str(root)
    print("隔离合成计算目录", root, flush=True)
    subprocess.run([sys.executable, "-B", "-s", "-X", "utf8", str(ROOT / "tools/native/smoke.py")],
                   env=env, cwd=source, check=True)
    summary = read_json(root / "smoke.json")
    record(child(out, "verify/transport-smoke.json"), summary)
    print("核验结果", out / "verify/transport-smoke.json", flush=True)
