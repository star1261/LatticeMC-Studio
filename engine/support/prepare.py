#!/usr/bin/env python3
"""在 Linux 上核验、重建 Studio 修正库。预检和复核只读，不探测显卡。"""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

if not sys.platform.startswith("linux"):
    sys.exit("请在 G4-Ubuntu 的 Bash 中运行，参见 support/README.md。")

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(HERE), str(ROOT), str(ROOT / "rect")]
import patches as p
import transport as tr
from settings import sha
from transport import need


# Celeritas release archive v0.7.1, 4800ad152a. Include the build inputs for
# target accel, without the applications, documentation, tests or .git.
INPUTS = ("CMakeLists.txt", "COPYRIGHT", "src", "cmake", "external")
INPUT_HASH = "a3738c440bbf33da4fad02c74329557923886bf11c9fc579c624ce2c872957e9"
G4_LIBS = ("libG4geometry.so", "libG4graphics_reps.so", "libG4intercoms.so",
           "libG4global.so", "libG4clhep.so", "libG4ptl.so.3.0.0")


def source_files(root):
    files = {}
    for name in INPUTS:
        part = root / name
        need(not part.is_symlink() and part.exists(), "源码不完整或存在链接 " + name)
        for q in part.rglob("*") if part.is_dir() else [part]:
            need(not q.is_symlink(), "不接受源码树中的链接 " + str(q))
            if not q.is_dir():
                need(q.is_file(), "源码树中含特殊文件 " + str(q))
                files[q.relative_to(root)] = sha(q)
    return files


def fingerprint(files):
    checksum = sha256()
    for path in sorted(files):
        checksum.update(path.as_posix().encode() + b"\0" + bytes.fromhex(files[path]))
    return checksum.hexdigest()


def check_sources(source, ct):
    files = source_files(source)
    need(fingerprint(files) == INPUT_HASH,
         "Celeritas 编译输入不同。请使用带 v0.7.1 归档标记的原版源码并保留 LF 换行。")
    need(files[Path("COPYRIGHT")] == sha(ROOT / "licenses/Celeritas.txt"),
         "Celeritas 版权声明与源码不同。")
    changes = p.generate(source, tr, ct)
    for name, key in (("probe.cc", "probe"), ("rect_input.py", "writer")):
        need(sha(ct.HERE / name) == tr.ORANGE[key], "CT 几何文件不匹配 " + name)
    print(f"已核对 {len(files)} 份编译输入、导入器、三项物理补丁及独立几何补丁。")
    return files, changes


def require_files(parent, names):
    for name in names:
        need((parent / name).is_file(), "缺少 " + str(parent / name))


def dependencies(be, ct):
    be.check_tools(require_gpu=False)
    be.check_physics()
    need(os.uname().machine == "x86_64", "CT 几何重链步骤适用于 x86-64。")
    need(ct.BASE == be.libs["cpu"].parent and ct.OUT == be.orange,
         "几何脚本和 Studio 所用的目录不同。")
    g4 = be.lab / "install/geant4/lib"
    need(be.g4 == g4 / "cmake/Geant4" and g4.resolve() == g4,
         "CT 几何重链需要 Geant4 直接安装在 $G4LAB/install/geant4。")
    require_files(g4, G4_LIBS)
    cel_config = be.cel / "lib/cmake/Celeritas"
    require_files(cel_config, ("CeleritasConfig.cmake", "CeleritasConfigVersion.cmake"))
    need(Path(ct.CXX).samefile(shutil.which("g++")), "请让 g++ 与 /usr/bin/c++ 指向同一编译器。")
    nvcc = Path(shutil.which("nvcc")).resolve(strict=True)
    cuda = nvcc.parent.parent / "targets/x86_64-linux/lib"
    require_files(cuda, ("libcudadevrt.a", "libcudart_static.a"))
    need((cuda / "stubs").is_dir(), "缺少 CUDA 的 lib/stubs 目录。")
    cached = re.search(r'_celer_set_cache_default\(nlohmann_json_DIR "([^"]+)"',
                       (cel_config / "CeleritasConfig.cmake").read_text())
    nlohmann = Path(be.env.get("nlohmann_json_DIR") or
                    (cached[1] if cached else "/usr/share/cmake/nlohmann_json"))
    require_files(nlohmann, ("nlohmann_jsonConfig.cmake",))
    print(f"CT 重链依赖已检查。CUDA 架构设置为 {be.arch}，并行编译任务数为 {be.jobs}。")
    return nvcc, nlohmann.resolve()


def require_new(path):
    need(path.resolve() == path and not os.path.lexists(path),
         f"目标目录已存在或经过链接，未覆盖 {path}")


def tree_matches(ct, files, changes):
    expected = dict(files)
    for key in (p.MICRO, p.MAT):
        expected[key] = sha256(changes[key]).hexdigest()
    need(source_files(ct.BASE / "tree") == expected,
         "combined 编译副本与原版源码加两项修正不一致。")


def check_config(be, ct, nvcc):
    cache = (ct.ORIG / "CMakeCache.txt").read_text()
    for key, expected in {
        "CMAKE_PROJECT_VERSION": "0.7.1", "CMAKE_BUILD_TYPE": "Release",
        "CMAKE_GENERATOR": "Ninja", "CMAKE_HOME_DIRECTORY": ct.BASE / "tree",
        "CMAKE_CXX_COMPILER": ct.CXX, "CMAKE_CUDA_COMPILER": nvcc,
        "Geant4_DIR": be.g4, "BUILD_SHARED_LIBS": "ON",
    }.items():
        actual = re.findall(r"^" + key + r":[^=\n]*=(.*)$", cache, re.M)
        need(actual == [str(expected)], "旧构建配置与当前环境不同 " + key)
    for name in ("corecel/Config.hh", "corecel/Version.hh"):
        need(sha(ct.ORIG / "include" / name) == sha(be.cel / "include" / name),
             "Celeritas 配置头与原安装不一致 " + name)


def logged(be, ct, label, cmd):
    log = ct.BASE / (label + ".log")
    print(f"开始 {label}，日志写入 {log}", flush=True)
    with log.open("x") as stream:
        subprocess.run(cmd, check=True, cwd=ct.BASE, env=be.env,
                       stdout=stream, stderr=subprocess.STDOUT)


def configure(be, ct, nvcc, nlohmann):
    # Original tools/build_variants.py, with settings inferred in its build
    # log made explicit. Require local JSON headers and disable FetchContent.
    options = [
        "CMAKE_BUILD_TYPE=Release", "CMAKE_INSTALL_PREFIX=" + str(ct.BASE / "unused"),
        "CMAKE_CXX_COMPILER:FILEPATH=" + ct.CXX, "CMAKE_CUDA_COMPILER:FILEPATH=" + str(nvcc),
        "CMAKE_CUDA_ARCHITECTURES=" + be.arch, "Geant4_DIR=" + str(be.g4),
        "nlohmann_json_DIR=" + str(nlohmann), "CELERITAS_BUILTIN_nlohmann_json=OFF",
        "FETCHCONTENT_FULLY_DISCONNECTED=ON", "BUILD_SHARED_LIBS=ON", "BUILD_TESTING=OFF",
        "CELERITAS_BUILD_TESTS=OFF", "CELERITAS_BUILD_APPS=OFF", "CELERITAS_BUILD_DOCS=OFF",
        "CELERITAS_USE_Geant4=ON", "CELERITAS_USE_CUDA=ON", "CELERITAS_USE_OpenMP=ON",
        "CELERITAS_CORE_GEO=ORANGE", "CELERITAS_CORE_RNG=xorwow", "CELERITAS_RESEED=trackslot",
        "CELERITAS_OPENMP=event", "CELERITAS_UNITS=CGS", "CELERITAS_CODATA=2018",
        "CELERITAS_REAL_TYPE=double",
    ]
    for optional in ("VecGeom", "ROOT", "MPI", "DD4hep", "HepMC3", "LArSoft",
                     "PNG", "Perfetto", "covfie"):
        options.append("CELERITAS_USE_" + optional + "=OFF")
    logged(be, ct, "configure", ["cmake", "-S", ct.BASE / "tree", "-B", ct.ORIG,
                                  "-G", "Ninja", *("-D" + arg for arg in options)])
    check_config(be, ct, nvcc)


def write_json(path, data):
    with path.open("x", encoding="utf-8") as f:
        f.write(json.dumps(data, indent=2) + "\n")


def save(be, ct, arm):
    dest = be.libs[arm]
    logged(be, ct, dest.name + "-build",
           ["cmake", "--build", ct.ORIG, "--target", "accel", "--parallel", be.jobs])
    libdir = ct.ORIG / "lib"
    need({q.name for q in libdir.glob("*.so")} == set(tr.LIBS), "生成的共享库集合有误。")
    sources = {q.name: sha(ct.BASE / "tree" / q) for q in (p.IMPORTER, p.MICRO, p.MAT)}
    need(sources == tr.IMPORTS, "编译期间源码摘要有变动。")
    dest.mkdir()
    for name in tr.LIBS:
        shutil.copy2(libdir / name, dest / name)
    record = dict(label=dest.name, source=sources,
                  libraries={name: sha(dest / name) for name in sorted(tr.LIBS)})
    write_json(dest / "fingerprint.json", record)


def physics(be, ct, source, files, changes, nvcc, nlohmann):
    for path in (ct.BASE, ct.OUT):
        require_new(path)
        need(source != path and source not in path.parents, "请选择独立于源码的安装目录。")
    ct.BASE.mkdir(parents=True)
    tree = ct.BASE / "tree"
    for q in files:
        dest = tree / q
        dest.parent.mkdir(parents=True, exist_ok=True)
        if q in (p.MICRO, p.MAT):
            dest.write_bytes(changes[q])
        else:
            shutil.copyfile(source / q, dest)
    tree_matches(ct, files, changes)
    configure(be, ct, nvcc, nlohmann)
    save(be, ct, "cpu")
    target = tree / p.LOSS
    original = target.read_bytes()
    try:
        target.write_bytes(changes[p.LOSS])
        save(be, ct, "gpu")
        write_json(be.libs["gpu"] / "changes.json", {p.LOSS.as_posix(): sha(target)})
    finally:
        need(target.read_bytes() == changes[p.LOSS], "编译期间阻止本领源码有变动。")
        target.write_bytes(original)
    check_physics_build(be, ct, files, changes, nvcc)


def check_physics_build(be, ct, files, changes, nvcc):
    """Also usable before the CT library exists, unlike Backend.doctor()."""
    tree_matches(ct, files, changes)
    check_config(be, ct, nvcc)
    baseline = ct.old_libraries()
    for folder in be.libs.values():
        record = tr.checked_json(folder / "fingerprint.json", folder.name)
        hashes = {name: sha(folder / name) for name in tr.LIBS}
        need(record.get("label") == folder.name and record.get("source") == tr.IMPORTS
             and record.get("libraries") == hashes, folder.name + " 摘要不匹配。")
    changed = {k for k in tr.LIBS if sha(be.libs["gpu"] / k) != baseline[k]}
    need(changed == {"libceleritas.so"} and
         tr.checked_json(be.libs["gpu"] / "changes.json", "能损样条") == tr.LOSS,
         "两组库差异或能损样条摘要不匹配。")
    need(sha(ct.ORIG / "lib" / ct.NAME) == baseline[ct.NAME],
         "现有构建产物与原始 ORANGE 不同。")
    lines = (ct.ORIG / "build.ninja").read_text().splitlines()
    recipe = [line for line in lines if line.startswith("build lib/liborange.so: ")]
    need(len(recipe) == 1, "未找到唯一的 ORANGE 链接规则。")
    objects = recipe[0].split(" || ", 1)[0].split()[3:]
    need(objects.count(ct.TARGET) == 1 and len(objects) > 60, "不支持当前 ORANGE 链接规则。")
    for name in objects:
        q = ct.ORIG / name
        need(re.fullmatch(r"src/orange/CMakeFiles/[A-Za-z0-9_./]+\.(cc|cu)\.o", name)
             and ".." not in name and q.resolve() == q and q.is_file() and q.stat().st_size,
             "缺少或无法识别目标文件 " + name)
    print(f"两组各 5 个共享库已核对。找到 {len(objects)} 个 ORANGE 目标文件。")
    return len(objects)


def create_orange(be, ct, tag):
    require_new(ct.OUT)
    require_new(ct.build_root(tag))
    for step in ("build", "install"):
        subprocess.run([sys.executable, "-B", "-S", "-X", "utf8",
                        ct.HERE / "build_isolated.py", step, "--tag", tag],
                       check=True, cwd=ROOT, env=be.env)


def audit_orange(ct, changes, count, tag):
    work = ct.build_root(tag)
    record = tr.checked_json(ct.OUT / "rect.json", "CT 安装记录")
    need(record["objects"] == count and
         (work / "UniverseInserter.cc").read_bytes() == changes[p.UNIVERSE] and
         sha(work / "baseline.so") == record["base"][ct.NAME] and
         sha(work / ct.NAME) == record["library"], "独立几何构建目录与安装记录不符。")
    print("已核对几何源码副本、重链接基线、独立构建产物及安装记录。")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="step", required=True)
    for name, help_text in (
        ("preflight", "只读核对基础依赖与补丁输入"),
        ("verify", "只读核对基础库、动态链接和能谱。0.12 导航请用 navigation.py verify"),
        ("audit", "只读复核安装、源码、目标文件和独立几何构建记录"),
        ("physics", "新建 combined 与 loss-spline，调用 CMake 编译"),
        ("orange", "独立重链、测试并安装 CT 几何库"),
    ):
        command = sub.add_parser(name, help=help_text)
        if name != "verify":
            command.add_argument("--source", type=Path, help="Celeritas v0.7.1 原版源码目录")
        if name in ("orange", "audit"):
            command.add_argument("--tag", default="v1", help="CT 构建目录名，默认 v1")
    args = ap.parse_args()
    be = tr.Backend()
    if args.step == "verify":
        be.doctor(require_gpu=False, include_nav=False)
        return
    # The legacy script resolves G4LAB when imported. Only load after Backend
    # has required an explicit, absolute root from the environment.
    from rect import build_isolated as ct
    nvcc, nlohmann = dependencies(be, ct)
    source = (args.source or be.lab / "src/celeritas-0.7.1").resolve(strict=True)
    files, changes = check_sources(source, ct)
    if args.step == "preflight":
        for path in (ct.BASE, ct.OUT):
            print("目录已存在，首次安装不会覆盖" if os.path.lexists(path) else "尚未创建", path)
        return
    if args.step == "audit":
        count = check_physics_build(be, ct, files, changes, nvcc)
        be.doctor(require_gpu=False, include_nav=False)
        audit_orange(ct, changes, count, args.tag)
        return
    os.umask(0o077)
    with be.lock():
        if args.step == "physics":
            physics(be, ct, source, files, changes, nvcc, nlohmann)
        else:
            count = check_physics_build(be, ct, files, changes, nvcc)
            create_orange(be, ct, args.tag)
            be.doctor(require_gpu=False, include_nav=False)
            audit_orange(ct, changes, count, args.tag)


if __name__ == "__main__":
    try:
        main()
        print("检查通过。")
    except (tr.Problem, OSError, ValueError, subprocess.CalledProcessError) as exc:
        sys.exit("未完成，" + str(exc))
