"""Private Celeritas build from verified release sources. Linux, no downloads."""
from __future__ import annotations

import ast
import fcntl
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from types import SimpleNamespace

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import prepare as old
from prepare import ROOT, p, tr, sha, need


FORMAT = "studio-fresh-1"
INPUT_HASH = "a3738c440bbf33da4fad02c74329557923886bf11c9fc579c624ce2c872957e9"
BASE_PINS = {
    "support/prepare.py": "b0c8982f7c27753432ef79a143d75911c11fbfbd31f6cbf8a1438f835bc23134",
    "support/patches.py": "a3f1071c96b6d1ee6add26320dc244f6a5a6e050eb9fba18b8287b67ef6cb230",
    "rect/build_isolated.py": "28b94fe47bd12110a9513363a607b33c83d0221d5c1cfb4256850d65ac5b0892",
    "rect/probe.cc": tr.ORANGE["probe"],
    "rect/rect_input.py": tr.ORANGE["writer"],
}


def digest(data):
    return sha256(data).hexdigest()


def save(path, data):
    body = json.dumps(data, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if os.path.lexists(path):
        need(path.resolve() == path and path.read_text() == body, "拒绝覆盖不同的记录 " + str(path))
        return
    with path.open("x", encoding="utf-8") as out:
        out.write(body)


def pins():
    for name, fingerprint in BASE_PINS.items():
        path = ROOT / name
        need(path.resolve() == path and sha(path) == fingerprint, "基础脚本已改变 " + name)
    # Read only the audited patch constants. The original builder resolves
    # an existing installation at import time, which is unnecessary here.
    source = (ROOT / "rect/build_isolated.py").read_text()
    data = {node.targets[0].id: ast.literal_eval(node.value)
            for node in ast.parse(source).body if isinstance(node, ast.Assign)
            and isinstance(node.targets[0], ast.Name) and node.targets[0].id in ("PATCH", "SHA_SRC")}
    return SimpleNamespace(HERE=ROOT / "rect", **data)


def run_read(*args):
    return subprocess.check_output(args, text=True, stderr=subprocess.STDOUT, timeout=30).strip()


def location():
    root = Path(os.environ.get("LATTICE_RUNTIME", ""))
    need(root.is_absolute() and len(root.parts) >= 3 and root.resolve() == root
         and not any(c.isspace() or c in ":,;\\" for c in str(root))
         and not root.is_relative_to(ROOT) and not ROOT.is_relative_to(root) and not any(os.path.lexists(root / name)
                                                      for name in ("ct-nav-v1", "ct-nav-v2", "ct-nav-v3")),
         "请用 LATTICE_RUNTIME 指定独立构建目录，避免链接、空格和已有安装。")
    return root


def checked_source(source):
    need(old.INPUT_HASH == INPUT_HASH, "源码输入规范已改变。")
    return old.check_sources(source, pins())


class Builder:
    def __init__(self, source, arch, jobs):
        self.source = source.resolve(strict=True)
        self.root = location()
        self.out = self.root / "fresh-v1"
        self.work = self.root / "work-fresh-v1"
        self.tree = self.work / "tree"
        self.build = self.work / "build"
        self.prefix = self.out / "prefix"
        self.arch = arch
        self.jobs = jobs
        need(re.fullmatch(r"[1-9]\d{1,2}", arch) and 1 <= jobs <= 12,
             "请显式指定 CUDA 架构号以及 1 至 12 个并行编译任务。")
        for cmd in ("cmake", "ninja", "nvcc", "g++", "ldd", "nm", "readelf", "geant4-config"):
            need(shutil.which(cmd), "缺少工具 " + cmd)
        self.g4 = Path(run_read("geant4-config", "--prefix")).resolve(strict=True)
        self.g4dir = Path(os.environ.get("Geant4_DIR") or self.g4 / "lib/cmake/Geant4").resolve(strict=True)
        self.nvcc = Path(shutil.which("nvcc")).resolve(strict=True)
        self.cuda = self.nvcc.parent.parent
        self.cxx = Path(shutil.which("g++")).resolve(strict=True)
        self.nlohmann = Path(os.environ.get("nlohmann_json_DIR") or
                              "/usr/share/cmake/nlohmann_json").resolve(strict=True)
        for folder in (self.source, self.g4, self.cuda, self.nlohmann):
            need(not self.root.is_relative_to(folder), "请将工作目录设在已有安装和源码之外。")
        need(run_read("geant4-config", "--version") == "11.4.3" and self.g4 in self.g4dir.parents
             and (self.g4dir / "Geant4Config.cmake").is_file()
             and all(run_read("geant4-config", "--has-feature", key).lower() == "yes"
                     for key in ("gdml", "multithreading")), "需要 Geant4 11.4.3 多线程、GDML 版。")
        need((self.nlohmann / "nlohmann_jsonConfig.cmake").is_file(), "需要本机 nlohmann_json。")
        need("sm_" + arch in run_read(self.nvcc, "--list-gpu-code").split(),
             "当前 CUDA 编译器不支持所选架构。")
        self.files, self.changes = checked_source(self.source)
        self.stamp = dict(format=FORMAT, arch=arch, source_hash=INPUT_HASH, root=str(self.root),
                          geant4=str(self.g4dir), cxx=str(self.cxx), nvcc=str(self.nvcc),
                          cmake=run_read("cmake", "--version").splitlines()[0],
                          gcc=run_read(self.cxx, "-dumpfullversion"), ninja=run_read("ninja", "--version"),
                          cuda=run_read(self.nvcc, "--version").splitlines()[-1],
                          json_dir=str(self.nlohmann))

    def start(self, resume=False):
        os.umask(0o077)
        need(not os.path.lexists(self.out / "ready.json"), "此安装已经完成，拒绝覆盖。")
        marker = self.work / "inputs.json"
        if resume:
            need(marker.resolve() == marker and marker.is_file() and self.out.is_dir()
                 and self.out.resolve() == self.out, "未找到可续编的私有目录。")
            need(tr.checked_json(marker, "构建输入") == self.stamp, "续编参数或工具版本已经改变。")
        else:
            need(not os.path.lexists(self.root) or (self.root.is_dir() and not any(self.root.iterdir())),
                 "首次构建必须使用空目录。已有工作目录可用 --resume 续编。")
            self.work.mkdir(parents=True)
            self.out.mkdir()
            save(marker, self.stamp)
        self.lock = marker.open("rb")
        fcntl.flock(self.lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        for folder in (self.work, self.out):
            need(not any(item.is_symlink() for item in folder.rglob("*")), "私有目录中存在链接。")
        temp = self.work / "tmp"
        temp.mkdir(exist_ok=True)
        self.env = dict(PATH=os.pathsep.join(map(str, (self.g4 / "bin", self.cuda / "bin",
                            self.cxx.parent, "/usr/bin", "/bin", "/usr/local/bin"))),
                        HOME=str(temp), TMPDIR=str(temp), TMP=str(temp), TEMP=str(temp),
                        XDG_CACHE_HOME=str(temp), PYTHONDONTWRITEBYTECODE="1",
                        CUDA_VISIBLE_DEVICES="-1", CUDA_CACHE_DISABLE="1", LC_ALL="C.UTF-8",
                        OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                        LD_LIBRARY_PATH=f"{self.g4}/lib:{self.cuda}/lib64")
        for key, value in self.env.items():
            if key not in ("PATH", "LD_LIBRARY_PATH"):
                os.environ[key] = value

    def run(self, name, *cmd, env=None):
        log = self.work / (name + ".log")
        print("执行", name, "日志", log, flush=True)
        with log.open("a", encoding="utf-8") as output:
            print("COMMAND", json.dumps(list(map(str, cmd)), ensure_ascii=False),
                  file=output, flush=True)
            status = subprocess.run(cmd, env=env or self.env, cwd=self.work,
                                    stdout=output, stderr=subprocess.STDOUT)
        if status.returncode:
            raise tr.Problem(f"{name} 失败，日志末尾\n" + log.read_text(errors="replace")[-2000:])

    def configure(self):
        flags = [
            "CMAKE_BUILD_TYPE=Release", "CMAKE_INSTALL_LIBDIR=lib",
            "CMAKE_INSTALL_PREFIX=" + str(self.prefix), "CMAKE_INSTALL_RPATH=$ORIGIN",
            "CMAKE_BUILD_WITH_INSTALL_RPATH=ON", "CMAKE_INSTALL_RPATH_USE_LINK_PATH=ON",
            "CMAKE_CXX_COMPILER:FILEPATH=" + str(self.cxx),
            "CMAKE_CUDA_COMPILER:FILEPATH=" + str(self.nvcc),
            "CMAKE_CUDA_ARCHITECTURES=" + self.arch, "Geant4_DIR=" + str(self.g4dir),
            "CMAKE_EXPORT_COMPILE_COMMANDS=ON", "nlohmann_json_DIR=" + str(self.nlohmann),
            "CELERITAS_BUILTIN_nlohmann_json=OFF", "FETCHCONTENT_FULLY_DISCONNECTED=ON",
            "BUILD_SHARED_LIBS=ON", "BUILD_TESTING=OFF", "CELERITAS_ENABLE_TESTING=OFF",
            "CELERITAS_BUILD_TESTS=OFF", "CELERITAS_BUILD_APPS=OFF", "CELERITAS_BUILD_DOCS=OFF",
            "CELERITAS_USE_Geant4=ON", "CELERITAS_USE_CUDA=ON", "CELERITAS_USE_OpenMP=ON",
            "CELERITAS_CORE_GEO=ORANGE", "CELERITAS_CORE_RNG=xorwow", "CELERITAS_RESEED=trackslot",
            "CELERITAS_OPENMP=event", "CELERITAS_UNITS=CGS", "CELERITAS_CODATA=2018",
            "CELERITAS_REAL_TYPE=double",
        ]
        for key in ("VecGeom", "ROOT", "MPI", "DD4hep", "HepMC3", "LArSoft", "PNG",
                    "Perfetto", "covfie"):
            flags.append("CELERITAS_USE_" + key + "=OFF")
        self.run("configure", "cmake", "-S", self.tree, "-B", self.build, "-G", "Ninja",
                 *("-D" + value for value in flags))
        cache = (self.build / "CMakeCache.txt").read_text()
        for field, expected in {"CMAKE_PROJECT_VERSION": "0.7.1", "CMAKE_BUILD_TYPE": "Release",
                                "CMAKE_HOME_DIRECTORY": self.tree, "CMAKE_INSTALL_PREFIX": self.prefix,
                                "CMAKE_CUDA_ARCHITECTURES": self.arch, "Geant4_DIR": self.g4dir}.items():
            need(re.findall(r"^" + field + r":[^=\n]+=(.*)$", cache, re.M) == [str(expected)],
                 "CMake 配置不同 " + field)

    def compile(self, name, target="accel"):
        self.run(name, "cmake", "--build", self.build, "--target", target,
                 "--parallel", str(self.jobs))

    def base(self):
        print("复制已核验的 0.7.1 编译输入并应用材料与元素顺序补丁。", flush=True)
        for rel, expected in self.files.items():
            src = self.source / rel
            dest = self.tree / rel
            data = src.read_bytes()
            need(digest(data) == expected, "复制过程中原版输入发生变化。")
            if rel in (p.MAT, p.MICRO):
                data = self.changes[rel]
            if dest.exists():
                need(dest.read_bytes() == data, "编译副本已经改变 " + str(rel))
            else:
                dest.parent.mkdir(exist_ok=True, parents=True)
                with dest.open("xb") as f:
                    f.write(data)
        expected = dict(self.files)
        expected.update({r: digest(self.changes[r]) for r in (p.MAT, p.MICRO)})
        need(old.source_files(self.tree) == expected, "私有编译源码与审核内容不一致。")
        self.configure()
        self.compile("combined")
        self.run("prefix", "cmake", "--install", self.build, "--prefix", self.prefix)
        for name in ("Config.hh", "Version.hh"):
            key = Path("include/corecel") / name
            need(sha(self.build / key) == sha(self.prefix / key), "安装头文件不同。")
        for name in tr.LIBS:
            need(sha(self.build / "lib" / name) == sha(self.prefix / "lib" / name),
                 "安装过程中共享库改变 " + name)
        print("私有基础库和 CMake 导出已生成。", flush=True)
