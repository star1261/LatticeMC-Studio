#!/usr/bin/env python3
"""Build an isolated native installation inside the requested Ubuntu WSL 2 distro.

No host executables, existing Geant4 installation or old compiler outputs are used.
Only --install-deps is allowed to change distro packages. No distribution is created
or selected as the system default here.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes
from hashlib import file_digest
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile

CUDA = Path("/usr/local/cuda-12.9")
TOOLS = ("cmake", "ninja", "g++", "nm", "ldd", "readelf", "nvcc")
PACKAGES = ("build-essential", "cmake", "ninja-build", "libxerces-c-dev", "nlohmann-json3-dev",
            "zlib1g-dev", "libexpat1-dev", "ca-certificates", "curl", "git",
            "cuda-compiler-12-9", "cuda-cudart-dev-12-9", "libcurand-dev-12-9",
            "cuda-nvtx-12-9", "cuda-driver-dev-12-9", "cuda-cuobjdump-12-9")
MARKER = "LatticeMC source runtime 1\n"
HERE = Path(__file__).resolve().parent
KEYRING = "cuda-keyring_1.1-1_all.deb"


def need(condition, message):
    if not condition:
        raise ValueError(message)


def sha(file):
    with file.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def prefix_path(text):
    root = Path(text)
    need(re.fullmatch(r"/(?:[a-zA-Z0-9_+.-]+/)+[a-zA-Z0-9_+.-]+", text)
         and str(root) == text and root.resolve() == root and ".." not in root.parts
         and root.parts[1] not in {"dev", "proc", "sys", "mnt", "run", "boot", "etc"},
         "请选择独立的 WSL 本地路径，不能使用系统目录、挂载盘或链接。")
    return root


def prepare(root):
    marker = root / ".latticemc-source"
    root.mkdir(parents=True, exist_ok=True, mode=0o700)
    need(root.stat().st_uid == os.getuid() and not root.stat().st_mode & 0o022,
         "目标目录的所有者或权限异常。")
    if not any(root.iterdir()):
        with marker.open("x") as fd:
            fd.write(MARKER)
    need(marker.is_file() and not marker.is_symlink() and marker.read_text() == MARKER,
         "构建目录非空且不属于此工具，请用 --prefix 指定另一空目录。")
    for part in ("downloads", "source", "data", "logs", "tmp", "geant4", "build-geant4", "runtime"):
        dest = root / part
        need(dest.resolve() == dest and not dest.is_symlink(), "构建目录中存在重定向 " + str(dest))
        dest.mkdir(exist_ok=True)
    return marker


def run(cmd, log=None, *, cwd=None):
    if log is None:
        subprocess.run(cmd, cwd=cwd, check=True)
        return
    print("执行", log.stem, "日志", log)
    with log.open("ab") as output:
        rc = subprocess.run(cmd, cwd=cwd, stdout=output, stderr=subprocess.STDOUT).returncode
    if rc:
        with log.open("rb") as stream:
            stream.seek(max(0, log.stat().st_size - 3000))
            print(stream.read().decode(errors="replace"), file=sys.stderr)
        raise ValueError("编译或安装失败，请检查 " + str(log))


def download(root, name, spec, options):
    need(re.fullmatch(r"[A-Za-z0-9_+.-]+", name) and not name.startswith(".")
         and re.fullmatch(r"[a-f0-9]{64}", spec["sha256"]), "依赖清单格式错误。")
    dst = root / "downloads" / name
    if not dst.exists():
        with tempfile.TemporaryDirectory(prefix="fetch-", dir=root / "tmp") as work:
            tmp = Path(work) / name
            cache = options.archives / name if options.archives else None
            if cache and cache.is_file():
                need(not cache.is_symlink(), "不接受链接到其他文件的归档。")
                shutil.copyfile(cache, tmp)
            else:
                need(not options.offline, "离线模式缺少 " + name)
                print("下载并校验", name)
                run(["curl", "-q", "--fail", "--silent", "--show-error", "--location",
                     "--proto", "=https", "--proto-redir", "=https", "--retry", "4",
                     "--speed-limit", "4096", "--speed-time", "120", "--connect-timeout", "30",
                     "--output", tmp, spec["url"]])
            need(sha(tmp) == spec["sha256"], "公开归档校验失败，请核对来源和版本 " + name)
            tmp.rename(dst)
    need(not dst.is_symlink() and dst.is_file() and sha(dst) == spec["sha256"],
         "本机依赖缓存校验失败 " + str(dst))
    print("已核对", name)
    return dst


def unpack(root, file, spec):
    dest = root / spec["directory"]
    need(dest.resolve() == dest and dest.is_relative_to(root) and dest.parent in (root / "source", root / "data"),
         "归档解包位置无效。")
    receipt = root / "logs" / (file.name + ".sha256")
    if dest.exists():
        need(receipt.is_file() and receipt.read_text().strip() == spec["sha256"]
             and dest.is_dir() and any(dest.iterdir()), "目录不属于此归档 " + str(dest))
        return
    with tempfile.TemporaryDirectory(prefix="unpack-", dir=root / "tmp") as work:
        # Python 3.12's data filter rejects escapes, device files and unsafe links.
        with tarfile.open(file, "r:gz") as archive:
            archive.extractall(work, filter="data")
        entries = list(Path(work).iterdir())
        need(len(entries) == 1 and entries[0].is_dir() and not entries[0].is_symlink()
             and entries[0].name == dest.name, "归档内容与版本不一致 " + file.name)
        receipt.write_text(spec["sha256"] + "\n")
        entries[0].rename(dest)


def toolchain(root, lock, options):
    if options.install_deps:
        need(not options.offline, "安装系统依赖时无法使用离线模式。")
        os.environ["DEBIAN_FRONTEND"] = "noninteractive"
        logs = root / "logs"
        apt = ["apt-get", "-o", "Acquire::Retries=3"]
        if not shutil.which("curl") or not Path("/etc/ssl/certs/ca-certificates.crt").is_file():
            run([*apt, "update"], logs / "apt-initial.log")
            run([*apt, "install", "--no-install-recommends", "-y", "curl", "ca-certificates"],
                logs / "apt-certs.log")
        if not (CUDA / "bin/nvcc").is_file() and not Path("/usr/share/keyrings/cuda-archive-keyring.gpg").is_file():
            keyring = download(root, KEYRING, lock[KEYRING], options)
            run(["dpkg", "-i", keyring], logs / "cuda-keyring.log")
        run([*apt, "update"], logs / "apt-update.log")
        run([*apt, "install", "--no-install-recommends", "--no-remove", "-y", *PACKAGES],
            logs / "apt-tools.log")
    for cmd in TOOLS:
        need(shutil.which(cmd), "缺少工具 " + cmd + "，请检查 Ubuntu 软件源或使用 --install-deps。")
    need((CUDA / "lib64/libcudart.so.12").is_file(), "需要 CUDA 12.9 开发库。")


def architecture():
    # Query CUDA ordinal 0, the device used by the source worker. Driver order
    # and the display order of nvidia-smi can differ on a multi-GPU machine.
    lib = ctypes.CDLL(str(CUDA / "lib64/libcudart.so.12"))
    count = ctypes.c_int()
    need(lib.cudaGetDeviceCount(ctypes.byref(count)) == 0 and count.value > 0,
         "WSL 内无法使用 NVIDIA GPU，请检查 Windows 驱动和 WSL 2。")
    def get(attribute):
        result = ctypes.c_int()
        need(lib.cudaDeviceGetAttribute(ctypes.byref(result), attribute, 0) == 0, "读取显卡架构失败。")
        return result.value
    arch = str(get(75) * 10 + get(76))
    codes = subprocess.check_output(["nvcc", "--list-gpu-code"], text=True).split()
    need("sm_" + arch in codes, "CUDA 12.9 无法生成本机架构 sm_" + arch)
    print(f"找到 {count.value} 张 CUDA 显卡，将为设备 0 的 sm_{arch} 编译。")
    return arch


def build_jobs(cap=None):
    meminfo = Path("/proc/meminfo").read_text()
    gib = int(re.search(r"^MemAvailable:\s+(\d+)", meminfo, re.M)[1]) / 1024**2
    cpu = max(1, min(cap or 12, len(os.sched_getaffinity(0)), int(gib / 1.4)))
    # Parallel NVCC link and host phases have a higher peak memory requirement.
    return cpu, max(1, min(cpu, 8, int(gib / 2.8)))


def geant4(root, jobs, pending):
    prefix, logs = root / "geant4", root / "logs"
    build = root / "build-geant4"
    install = prefix / "bin/geant4-config"
    ready = logs / "geant4-complete.json"
    if not ready.exists():
        run(["cmake", "-S", root / "source/geant4-v11.4.3", "-B", build, "-G", "Ninja",
             "-DCMAKE_BUILD_TYPE=Release", "-DCMAKE_INSTALL_PREFIX=" + str(prefix),
             "-DCMAKE_INSTALL_LIBDIR=lib", "-DGEANT4_BUILD_MULTITHREADED=ON", "-DGEANT4_USE_GDML=ON",
             "-DGEANT4_INSTALL_DATA=OFF", "-DGEANT4_INSTALL_DATADIR=" + str(root / "data"),
             "-DGEANT4_USE_QT=OFF", "-DGEANT4_USE_OPENGL_X11=OFF"], logs / "geant4-configure.log")
        run(["cmake", "--build", build, "--parallel", str(jobs)], logs / "geant4-build.log")
        run(["cmake", "--install", build], logs / "geant4-install.log")
    libs = sorted((prefix / "lib").glob("libG4*.so*"))
    hashes = {str(f.relative_to(prefix)): sha(f) for f in [install, *libs]}
    need(libs and subprocess.check_output([install, "--version"], text=True).strip() == "11.4.3",
         "未成功安装 Geant4 11.4.3。")
    if ready.exists():
        need(json.loads(ready.read_text()) == hashes, "已安装的 Geant4 库发生了变化，请使用新的 --prefix。")
    else:
        ready.write_text(json.dumps(hashes, sort_keys=True))
    for task in pending:
        task.result()
    datasets = subprocess.check_output([install, "--datasets"], text=True).splitlines()
    need(len(datasets) == 12, "Geant4 默认物理数据清单数量不符。")
    for row in datasets:
        _, key, path = row.split(None, 2)
        folder = Path(path)
        need(re.fullmatch(r"G4[A-Z0-9_]+", key) and folder.parent == root / "data"
             and folder.resolve() == folder and folder.is_dir() and any(folder.iterdir()),
             "Geant4 物理数据集路径不符 " + path)
        os.environ[key] = path
    print("已核对 Geant4 11.4.3 和 12 个物理数据目录。")


def libraries(root, source, arch, jobs):
    runtime = root / "runtime"
    os.environ.update(LATTICE_ARCH=arch, LATTICE_JOBS=str(jobs), LATTICE_RUNTIME=str(runtime))
    builder = [sys.executable, "-B", "-S", "-X", "utf8", "-u", source / "support/portable.py"]
    if not (runtime / "fresh-v1/ready.json").exists():
        args = ["--source", root / "source/celeritas-0.7.1", "--arch", arch, "--jobs", str(jobs)]
        run([*builder, "preflight", *args], cwd=source)
        if (runtime / "work-fresh-v1/inputs.json").exists():
            args.append("--resume")
        run([*builder, "build", *args], cwd=source)
    else:
        run([*builder, "verify"], cwd=source)
    for mode in ("--build", "--build-media", "--doctor"):
        run(["bash", "run.sh", mode], cwd=source)


def configure_environment(root):
    system = "/usr/lib/wsl/lib:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin"
    g4 = root / "geant4"
    for key in list(os.environ):
        if key.startswith(("G4", "GEANT4_", "CELER", "LATTICE", "LD_", "CMAKE_", "CUDA_", "PYTHON")):
            del os.environ[key]
    os.environ.update(PATH=f"{g4}/bin:{CUDA}/bin:{system}", GEANT4_DATA_DIR=str(root / "data"),
                      CUDA_HOME=str(CUDA), Geant4_DIR=str(g4 / "lib/cmake/Geant4"), G4PREFIX=str(g4),
                      LD_LIBRARY_PATH=f"{g4}/lib:{CUDA}/lib64:/usr/lib/wsl/lib",
                      TMPDIR=str(root / "tmp"), TMP=str(root / "tmp"), TEMP=str(root / "tmp"),
                      PYTHONDONTWRITEBYTECODE="1", LC_ALL="C.UTF-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--jobs", type=int, choices=range(1, 17))
    parser.add_argument("--archives", type=Path)
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--install-deps", action="store_true")
    args = parser.parse_args()
    need(sys.platform == "linux" and sys.version_info >= (3, 12) and platform.machine() == "x86_64"
         and "wsl2" in platform.release().lower(), "需要 WSL 2 的 Ubuntu 24.04 x86_64 和 Python 3.12。")
    import fcntl
    release = platform.freedesktop_os_release()
    need(release["ID"] == "ubuntu" and release["VERSION_ID"] == "24.04", "当前支持 Ubuntu 24.04。")
    os.umask(0o077)
    source = args.source.resolve(strict=True)
    root = prefix_path(args.prefix)
    need((source / "support/portable.py").is_file() and (source / "run.sh").is_file()
         and not root.is_relative_to(source) and not source.is_relative_to(root),
         "源码和构建目录必须独立。")
    configure_environment(root)
    with prepare(root).open("rb") as marker:
        fcntl.flock(marker, fcntl.LOCK_EX | fcntl.LOCK_NB)
        lock = json.loads((HERE / "upstream.json").read_text(encoding="utf-8"))
        need(len(lock) == 15 and KEYRING in lock, "公开依赖清单不完整。")
        toolchain(root, lock, args)
        arch = architecture()
        cpu_jobs, cuda_jobs = build_jobs(args.jobs)
        print(f"并行编译上限 Geant4 {cpu_jobs}，CUDA {cuda_jobs}。")
        def fetch(name):
            spec = lock[name]
            file = download(root, name, spec, args)
            unpack(root, file, spec)
        # Fetch the largest data files in parallel while building Geant4.
        fetch("geant4-v11.4.3.tar.gz")
        with ThreadPoolExecutor(max_workers=4) as pool:
            pending = [pool.submit(fetch, name) for name in lock
                       if name not in (KEYRING, "geant4-v11.4.3.tar.gz")]
            geant4(root, cpu_jobs, pending)
        libraries(root, source, arch, cuda_jobs)
    print("源码构建通过", root)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, subprocess.CalledProcessError, tarfile.TarError) as exc:
        sys.exit("源码构建中止，" + str(exc))
