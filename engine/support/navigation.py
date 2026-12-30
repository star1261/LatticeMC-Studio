#!/usr/bin/env python3
"""Studio 0.15 的 CT 导航库。仅 build 编译，仅 install 写入新的运行库目录。"""
from __future__ import annotations

import argparse
from contextlib import contextmanager
from hashlib import sha256
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys


def windows_entry():
    # Match workbench.runtime_dir without importing the desktop dependencies.
    def mounted(path):
        if not path.is_absolute() or not re.fullmatch("[a-zA-Z]:", path.drive):
            raise ValueError("请使用本机盘符的绝对路径。")
        return "/mnt/" + path.drive[0].lower() + "/" + path.relative_to(path.anchor).as_posix()

    src = Path(__file__).resolve().parents[1]
    default = src.parent.parent / "LatticeGPURuntime"
    runtime = Path(os.environ.get("LATTICE_RUNTIME") or default)
    options = []
    if any(action in sys.argv[1:] for action in ("preflight", "build", "install")):
        # The pinned source builder needs scratch storage on C:, independently of installation.
        temp = os.environ.get("STUDIO_CT_TMP") or os.environ.get("TEMP")
        if temp:
            options.append("STUDIO_CT_TMP=" + mounted(Path(temp)))
    wsl = Path(os.environ["SystemRoot"]) / "System32" / "wsl.exe"
    return subprocess.run([wsl, "-d", "G4-Ubuntu", "-u", "root", "--cd", mounted(src),
                           "--exec", "env", *options, "LATTICE_RUNTIME=" + mounted(runtime),
                           "bash", "support/navigation.sh", *sys.argv[1:]],
                          env=dict(os.environ, WSL_UTF8="1")).returncode


if os.name == "nt" and __name__ == "__main__":
    try:
        sys.exit(windows_entry())
    except (OSError, ValueError) as exc:
        sys.exit("无法启动 G4-Ubuntu，请检查 WSL 和运行目录。" + str(exc))

if not sys.platform.startswith("linux"):
    sys.exit("请在 G4-Ubuntu 的 Bash 中运行，参见 support/导航库.md。")

import fcntl

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from prepare import ROOT, need, require_new, sha, tr
from rect.nav import build as nav, check, overlay


NAME = "ct-nav-v2"
HEADERS = tuple("include/" + name for name in tr.CT_HEADERS)
LIBRARIES = tuple("lib/" + name for name in nav.ORDER)
FILES = ("plan.json", *HEADERS, *LIBRARIES, "lib/fingerprint.json", "verified.json")
# These are inputs of the original, reviewed build. Do not rebase its pins on
# whichever Ninja graph happens to be installed on the current machine.
SOURCE_PINS = {
    "rect_input_native.py": overlay.NATIVE_WRITER_SHA,
    "nav/build.py": "9e02a8aee78e8d365ef1109b71791c706e686f7f5a74a9e543c6dc892f9aa5ed",
    "nav/check.py": "8fa3f8210dfea36e0b392eae5395c27d65a07b1b38464ba28bc2f5ac2f0903de",
    "nav/overlay.py": "702b30872f5715e6b5fbf6af21c072bced87cdfd79647105d497aa36f05cdf91",
    "nav/StudioCtNav.i.hh": tr.CT_HEADERS["orange/StudioCtNav.i.hh"],
    "nav/host_test.cc": "4e1c8b2a8ae04c461f3cb1b083d6b9e97c1ad61d7d9c210cb5b41c95e0a541b5",
    "lab/compare.cc": "b35db2a7bf3db349401fb02600d39e81e2b37856462f396e57a77a7ea16ce13f",
    "lab/box_safety.hh": "75b95b66d85d2ed8306940f0ba50a89f35bf1a7c08a5a208eae8ff23c9c0c36f",
    "installation-v1.sha256": "7fca1b9d439efafe82987ead2865cb977845684b4a7d7bbb83dfbc8f1390e34b",
    "sources-v1.sha256": "e6d9537cc0da090c6b17a2be7c088dc756bff7f492bd46456eeb93b1648df051",
}
OBJECT_LIST = "e1dfdcba2fcff752d7daeb0cb36c09f9d5db7ca4f0088fded501f1e9722362b7"
FIXTURES = {
    50: "1b57d46a26532cdb74d5476f9a53a7f967239237eb3f48a0a8b761a892c76909",
    100: "9e9a42462b62fc82dde213676efca224fbca5f0bbfbc4efeb2cab445824c35bc",
}


def paths(be, tag):
    value = os.environ.get("LATTICE_RUNTIME", "")
    runtime = Path(value)
    need(runtime.is_absolute() and re.match(r"^/mnt/[cd]/", value) and
         runtime.resolve() == runtime and runtime / NAME == be.nav and
         not any(c.isspace() or c in ":,;\\" for c in value),
         "请把 LATTICE_RUNTIME 设为 /mnt/c/ 或 /mnt/d/ 下独立的绝对路径，避免空格和链接。")
    need(NAME not in (part.casefold() for part in runtime.parts) and
         not any(runtime.is_relative_to(base) for base in (ROOT, be.lab, be.g4, be.cel)),
         "请将运行目录放在软件、原安装和已有导航库之外。")
    need(not os.path.lexists(runtime) or runtime.is_dir(), "运行目录被其他文件占用。")
    need(re.fullmatch("[a-z0-9_-]{1,32}", tag), "构建名限 1 至 32 个小写字母、数字、横线或下划线。")
    base = Path(os.environ.get("STUDIO_CT_TMP") or runtime)
    need(base.is_absolute() and base.resolve() == base and
         not any(c.isspace() or c in ":,;\\" for c in str(base)) and
         not any(base.is_relative_to(parent) for parent in (ROOT, be.lab, be.g4, be.cel, be.nav)),
         "请使用独立的导航构建目录，避免链接、空格和现有安装。")
    work = base / "ct-nav-build" / tag
    need(be.nav.resolve() == be.nav, "安装目录经过了链接。")
    return work, be.nav


@contextmanager
def scratch_at(folder):
    # Each original module imports its own reference to TMP. Adjust only the
    # C: scratch root in this process, preserving every original validator.
    modules = (overlay, check, nav)
    saved = [module.TMP for module in modules]
    try:
        need(folder.is_dir() and folder.resolve() == folder and folder.is_relative_to("/mnt/c"),
             "请将 STUDIO_CT_TMP 指向现有 C 盘临时目录，安装目录可以在 D 盘。")
        for module in modules:
            module.TMP = folder
        yield
    finally:
        for module, old in zip(modules, saved):
            module.TMP = old


def source_checks():
    for name, expected in SOURCE_PINS.items():
        path = ROOT / "rect" / name
        need(path.resolve() == path and path.is_file() and sha(path) == expected,
             "缺少或改动了导航构建输入 " + name)
    for tool in ("readelf", "nm", "sha256sum"):
        need(shutil.which(tool), "缺少 " + tool)


def preflight(be, work):
    need(work.resolve() == work, "构建目录经过了链接。")
    be.doctor(require_gpu=False, include_nav=False)
    need(be.lab == nav.LAB and be.g4 == check.G4 / "lib/cmake/Geant4",
         "导航脚本使用的 Geant4 安装与当前配置不同。")
    need(check.CUDA.samefile(shutil.which("nvcc")) and nav.CXX.samefile(shutil.which("g++")),
         "请使用原构建对应的 CUDA 12.9 和系统 C++ 编译器。")
    need(be.arch in ("120", "native"), "现有导航编译记录适用于架构 120。")
    # The original checker requires an existing C: directory even in its
    # read-only branch. Do not create any folders until build is explicit.
    parent = next(q for q in work.parents if q.is_dir())
    try:
        with scratch_at(parent):
            release, links, units = nav.recipes()
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        raise tr.Problem("原编译记录、目标文件或 v1 几何夹具不满足固定摘要，请保留旧环境。"
                         f"详细信息为 {exc}") from exc
    print("已核对原始 Ninja 依赖和 557 个目标文件。需要重编 140 个单元，其中 64 个使用 CUDA。")
    return release, links, units


def regular(path):
    need(path.resolve() == path and path.is_file() and path.stat().st_size > 0,
         "缺失、空白或重定向的导航文件 " + str(path))
    return path


def inventory(directory, *, compact):
    need(directory.resolve() == directory and directory.is_dir(), "缺少导航目录 " + str(directory))
    if compact:
        need({q.name for q in directory.iterdir()} == {"plan.json", "include", "lib", "verified.json"},
             "安装目录内有遗漏或额外文件。")
    for sub, names in (("include", {"orange"}),
                       ("include/orange", {Path(name).name for name in HEADERS}),
                       ("lib", {"fingerprint.json", *nav.ORDER})):
        folder = directory / sub
        need(folder.resolve() == folder and folder.is_dir() and
             {q.name for q in folder.iterdir()} == names, "导航库目录内容异常 " + sub)
    return {name: sha(regular(directory / name)) for name in FILES}


def verify(directory, *, compact):
    snapshot = inventory(directory, compact=compact)
    be = tr.Backend()
    be.nav = directory
    be.doctor(require_gpu=False, include_nav=True)
    plan = tr.checked_json(directory / "plan.json", "导航编译计划")
    receipt = tr.checked_json(directory / "verified.json", "导航几何验证记录")
    need(plan.get("sources") == nav.SOURCE_DIGEST and
         plan.get("marker_object") == nav.PINNED[nav.OLD / nav.PROCESS] and
         plan.get("v1_object") == nav.PINNED[nav.V1 / "UniverseInserter.cc.o"] and
         plan.get("compilers") == [str(nav.CXX), str(check.CUDA)] and
         sha256("\n".join(plan["objects"]).encode()).hexdigest() == OBJECT_LIST,
         "编译计划与参考输入或目标清单不符。")
    for row in receipt["geometry"]:
        need(row.get("tagged_sha256") == FIXTURES[row["n"]], "验证用合成材料网格不同。")
    nav.check_links(directory / "lib", nav.environment(directory))
    print("导航头文件、五个动态库、加载路径、接口标记和两组历史和两组原生网格的几何记录均已核对。")
    return snapshot


def evidence(work, units):
    plan = tr.checked_json(work / "plan.json", "本机构建计划")
    fp = tr.checked_json(work / "lib/fingerprint.json", "导航库构建记录")
    need(plan["workspace"] == str(work) and plan["objects"] == sorted(units),
         "构建记录与当前工作目录或依赖图不符。")
    for node, (source, _) in units.items():
        obj = work / "objects" / (str(source.relative_to(nav.SRC)) + ".o")
        record = tr.checked_json(regular(obj.with_suffix(".json")), "目标文件记录")
        dep = regular(obj.with_suffix(".d"))
        need(record.get("node") == node and record.get("dependency") == sha(dep)
             and record.get("object") == fp["substitutions"][node] == sha(regular(obj)),
             "单元编译记录与导航库不对应 " + node)
        text = dep.read_text()
        need(all(str(work / name) in text for name in HEADERS) and
             str(nav.SRC / "orange/OrangeTrackView.hh") not in text, "导航头文件选择错误 " + node)
    print("已核对全部替换目标、编译依赖与头文件选择。")


@contextmanager
def locked(work):
    marker = work / ".studio-nav"
    need(marker.resolve() == marker and marker.is_file(), "没有找到本工具创建的导航构建目录。")
    with marker.open("rb") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise tr.Problem("该导航目录正在编译或安装中。") from exc
        yield


def build_fresh(work, release, links, units, jobs):
    require_new(work)
    need(Path("/mnt/c") in work.parents, "请将 STUDIO_CT_TMP 指向 C 盘临时目录。")
    work.mkdir(parents=True, exist_ok=False)
    with scratch_at(work.parent):
        nav.output_path(work)
        env = nav.workspace(work, release, units)
        with locked(work):
            nav.reproduce(work, release, links, env)
            changed = nav.compile_units(work, env, units, jobs)
            nav.recipes()
            nav.publish(work, env, links, changed)
            # Runs the original host geometry tests, writing only in work.
            nav.verify(work, env)
            verify(work, compact=False)
            evidence(work, units)


def publish(work, dest, snapshot):
    # DrvFS can reject renameat2(RENAME_NOREPLACE). Reserve the directory
    # exclusively, never overwrite a file, and expose the receipt last.
    require_new(dest)
    dest.mkdir(exist_ok=False)
    for name in FILES:
        if name == "verified.json":
            nav.check_links(dest / "lib", nav.environment(dest))
        data = regular(work / name).read_bytes()
        need(sha256(data).hexdigest() == snapshot[name], "核验后构建文件发生变动 " + name)
        out = dest / name
        out.parent.mkdir(parents=True, exist_ok=True)
        need(out.resolve() == out, "安装目录经过了链接。")
        with out.open("xb") as stream:
            stream.write(data)
        need(sha(out) == snapshot[name], "写入的文件与构建结果不同 " + name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    for name, description in (
        ("verify", "只读核对已安装的 0.15 导航库"),
        ("preflight", "只读核对重建所需的固定编译输入"),
        ("build", "在 C 盘新目录中编译并验证，不安装"),
        ("install", "从本次合格构建安装，拒绝覆盖已有目录"),
    ):
        cmd = actions.add_parser(name, help=description)
        if name != "verify":
            cmd.add_argument("--tag", default="v2", help="独立构建目录名，默认 v2")
        if name == "build":
            cmd.add_argument("--jobs", type=int, choices=(1, 2, 3), default=2, help="并行编译数")
    opts = parser.parse_args()
    be = tr.Backend()
    work, target = paths(be, getattr(opts, "tag", "v2"))
    if opts.action in ("build", "install"):
        require_new(target)
        os.umask(0o077)
    source_checks()
    if opts.action == "verify":
        verify(target, compact=True)
        return
    release, links, units = preflight(be, work)
    if opts.action == "preflight":
        print("构建目录", work, "已存在" if os.path.lexists(work) else "尚未创建")
        print("安装目录", target, "已存在，只能复核，禁止覆盖。" if os.path.lexists(target) else "尚未创建")
    elif opts.action == "build":
        build_fresh(work, release, links, units, opts.jobs)
        print("编译及合成几何验证通过。可用 install 加相同的 --tag 安装。")
    else:
        with locked(work):
            snapshot = verify(work, compact=False)
            evidence(work, units)
            publish(work, target, snapshot)
            need(verify(target, compact=True) == snapshot, "安装结果与构建记录不符。")
            print("已安装并复核", target)


if __name__ == "__main__":
    try:
        main()
        print("检查通过。")
    except (tr.Problem, OSError, ValueError, RuntimeError, KeyError, TypeError,
            subprocess.CalledProcessError) as exc:
        sys.exit("导航库准备未完成，" + str(exc))
