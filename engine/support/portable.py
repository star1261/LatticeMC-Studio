#!/usr/bin/env python3
"""从 Celeritas 官方 0.7.1 源码建立独立环境，不复用历史目标文件。"""
from __future__ import annotations

import argparse
from contextlib import contextmanager
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

if not sys.platform.startswith("linux"):
    sys.exit("请在 WSL 的 Bash 终端内运行。")
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from portable_base import (BASE_PINS, FORMAT, INPUT_HASH, ROOT, Builder, digest, location,
                           need, old, p, save, sha, tr)
from rect import rect_input
from rect.nav import check, density_geometry, density_header
import source_overlay
from navigation import SOURCE_PINS


NAV_FORMAT = "studio-ct-source-1"
ABI_UNITS = {
    "src/orange/OrangeParams.cc": ("orange",
        "ce721bb98c75ea5a91aa171ad94b14a7d15dc073c058a68028e3068eedd51aad"),
    "src/celeritas/geo/detail/BoundaryAction.cc": ("celeritas",
        "e7fb480f691bcaa8e0d11e33bb48eface8f9a496d11f32a621879e293ab4762b"),
}
NAV_PINS = {"rect/" + name: SOURCE_PINS[name] for name in
            ("rect_input_native.py", "nav/overlay.py", "nav/StudioCtNav.i.hh", "nav/check.py",
             "nav/host_test.cc", "lab/compare.cc", "lab/box_safety.hh")}
NAV_PINS.update({
    "support/source_overlay.py": "90639247c216be00c06792345334e295958f53725b78f56a28a652a9e5c8fb4b",
    "rect/nav/density_header.py": "e30bd910380fc3ea7f0498a9590869f7987a022e47b9c584653a35dffe423076",
    "rect/nav/density_geometry.py": "8b531d828a823776f81cf530c2f6c9e521bd15a7ba7be96ef5068ca96423b6c8",
})


def scripts():
    names = ["support/portable_base.py", "support/portable.py",
             "rect/nav/Guard.hh", "rect/nav/StudioCt.cmake"]
    mapping = {**BASE_PINS, **NAV_PINS, **{name: sha(ROOT / name) for name in names}}
    for name, expected in mapping.items():
        need((ROOT / name).resolve() == ROOT / name and sha(ROOT / name) == expected,
             "审核脚本或主机探针不同 " + name)
    return mapping


def write_once(dest, data):
    """Permit resuming the same validated build, never replace a published file."""
    need(dest.resolve() == dest, "文件路径经过链接 " + str(dest))
    if dest.exists():
        need(dest.is_file() and sha(dest) == digest(data), "已有产物与构建不一致 " + str(dest))
    else:
        dest.parent.mkdir(exist_ok=True, parents=True)
        with dest.open("xb") as f:
            f.write(data)


def copy_libraries(src, dest):
    need({q.name for q in src.glob("*.so")} == set(tr.LIBS), "必须恰好生成五个共享库。")
    result = {}
    for name in tr.LIBS:
        write_once(dest / name, (src / name).read_bytes())
        result[name] = sha(dest / name)
        need(result[name] == sha(src / name), "库复制失败 " + name)
    return result


def abi_bytes(source, name):
    stem, expected = ABI_UNITS[name]
    code = (source / name).read_bytes() + f'''
#include "orange/OrangeTrackView.hh"
extern "C" unsigned studio_ct_nav_{stem}_abi()
{{
    static_assert(celeritas::detail::StudioCtNav::marker==0x5a10);
    return {tr.CT_ABI}u;
}}
'''.encode()
    need(digest(code) == expected, "导航接口源码摘要不匹配 " + name)
    return code


@contextmanager
def temporary_settings(**updates):
    """Keep adjusted paths private to this process and restore on failure."""
    saved = []
    try:
        for _, (module, names) in updates.items():
            for name, value in names.items():
                saved.append((module, name, getattr(module, name)))
                setattr(module, name, value)
        yield
    finally:
        for module, name, old_value in reversed(saved):
            setattr(module, name, old_value)


def compile_units(builder):
    entries = json.loads((builder.build / "compile_commands.json").read_bytes())
    units = {}
    for row in entries:
        need(Path(row["directory"]) == builder.build and
             Path(row["file"]).resolve() == Path(row["file"]), "异常的编译工作目录或源文件。")
        source = Path(row["file"])
        need(source.is_relative_to(builder.tree / "src") or
             source in [builder.build / "src/corecel" / name for name in ("Version.cc", "Config.cc")],
             "存在外部 Celeritas 编译输入 " + str(source))
        output = Path(row["output"])
        need(not output.is_absolute() and ".." not in output.parts and output.suffix == ".o"
             and str(output) not in units, "目标文件名异常。")
        units[str(output)] = source
    need(units and len(units) == len(entries), "编译单元记录不完整。")
    return units


def inspect_dependencies(builder, units):
    """Check the local Ninja graph. Never consume a historical .ninja_deps."""
    seen, readers, adapters = set(), set(), set()
    result = subprocess.run(["ninja", "-t", "deps"], env=builder.env,
                            cwd=builder.build, text=True, stdout=subprocess.PIPE, check=True)
    node = None
    for line in result.stdout.splitlines():
        if not line:
            continue
        if not line.startswith(" "):
            node, sep, _ = line.partition(": #deps ")
            need(sep and node in units and node not in seen and line.endswith("(VALID)"),
                 "无法核对本次 Ninja 依赖 " + line[:150])
            seen.add(node)
            continue
        filename = line.strip()
        if filename.endswith(("/OrangeTrackView.hh", "/StudioCtNav.i.hh")):
            name = Path(filename).name
            need(node and (builder.build / filename).resolve() == builder.tree / "src/orange" / name,
                 "错误的导航头路径 " + filename)
            (readers if name == "OrangeTrackView.hh" else adapters).add(node)
    need(seen == set(units) and readers == adapters and readers, "编译依赖不完整或导航头混用。")
    cuda = {k for k, v in units.items() if v.suffix == ".cu"}
    need(readers & cuda and readers - cuda, "导航头没有同时覆盖 CUDA 和 C++。")
    print(f"本机编译单元 {len(units)}，CUDA {len(cuda)}。导航头覆盖 {len(readers)}，"
          f"其中 CUDA {len(readers & cuda)}。", flush=True)
    return dict(objects=len(units), cuda_objects=len(cuda), header_users=len(readers),
                header_cuda_users=len(readers & cuda))


def library_hashes(folder):
    need({q.name for q in folder.glob("*.so")} == set(tr.LIBS), "安装的五库集合不同。")
    return {name: sha(folder / name) for name in tr.LIBS}


def headers(folder):
    return {name: sha(folder / name) for name in tr.CT_HEADERS}


class Install(Builder):
    def __init__(self, source, arch, jobs):
        super().__init__(source, arch, jobs)
        self.scripts = scripts()
        self.stamp["scripts"] = self.scripts
        self.cpu, self.gpu = self.out / "combined", self.out / "loss-spline"
        self.orange = self.out / "orange"
        self.nav = self.out / "ct-nav-v2"
        self.fixtures = self.work / "fixtures"
        self.current = {key: self.changes[key] for key in (p.MICRO, p.MAT)}
        need(self.cxx.samefile("/usr/bin/c++"), "主机几何检查需要同一套系统 C++ 编译器。")

    def tree_check(self):
        expected = dict(self.files)
        expected.update({key: digest(data) for key, data in self.current.items()})
        need(old.source_files(self.tree) == expected, "本地源码与本阶段规定的补丁组合不同。")
        return old.fingerprint(expected)

    def patch(self, key, data):
        target = self.tree / key
        need(target.resolve() == target and target.is_relative_to(self.tree), "不能改变链接。")
        if target.exists():
            if sha(target) == digest(data):
                return
            prior = self.current.get(key)
            expected = digest(prior) if prior is not None else self.files.get(key)
            need(target.is_file() and sha(target) == expected
                 and (key not in self.files or not target.samefile(self.source / key)),
                 "不替换来源不明的文件 " + str(key))
        else:
            need(key not in self.files, "缺少原版源码 " + str(key))
        with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as out:
            out.write(data)
        Path(out.name).replace(target)

    def link_env(self, *folders):
        search = (*folders, self.g4 / "lib", self.cuda / "lib64")
        return dict(self.env, LD_LIBRARY_PATH=os.pathsep.join(map(str, search)))

    def check_links(self, folder, mapped=False):
        env = self.link_env(*((self.orange, folder) if mapped else (folder,)))
        lines = subprocess.check_output(["ldd", folder / "libaccel.so"], env=env,
                                        cwd=self.work, text=True)
        need("not found" not in lines, "运行库不完整。")
        resolved = {}
        for name, actual in re.findall(r"^\s*(\S+)\s+=>\s+(/.+?)\s+\(0x[\da-fA-F]+\)", lines, re.M):
            if name in tr.LIBS:
                desired = self.orange if mapped and name == "liborange.so" else folder
                need(Path(actual).resolve() == desired / name, "解析到了非本次构建的库 " + name)
                resolved[name] = actual
        need(set(resolved) == set(tr.LIBS) - {"libaccel.so"}, "共享库拓扑不完整。")
        for name in tr.LIBS:
            dynamic = subprocess.check_output(["readelf", "-d", folder / name], env=env, text=True)
            need("$ORIGIN" in dynamic and str(self.work) not in dynamic,
                 "共享库的搜索路径未隔离 " + name)

    def physical(self):
        cpu_mark = self.cpu / "fingerprint.json"
        if not cpu_mark.exists():
            # A successful private install can already exist when resuming
            # between CMake installation and the first snapshot.
            complete = (self.prefix / "lib/cmake/Celeritas/CeleritasTargets-release.cmake").is_file()
            if not complete:
                self.base()
            self.tree_check()
            need(library_hashes(self.build / "lib") == library_hashes(self.prefix / "lib"),
                 "私有前缀与编译输出不同。")
        for key in ("Config.hh", "Version.hh"):
            rel = Path("include/corecel") / key
            need(sha(self.build / rel) == sha(self.prefix / rel), "配置头不同 " + key)
        self.base_libs = copy_libraries(self.prefix / "lib", self.cpu)
        save(cpu_mark, dict(label=self.cpu.name, source=tr.IMPORTS, libraries=self.base_libs))
        self.check_links(self.cpu)
        gpu_mark = self.gpu / "fingerprint.json"
        if not gpu_mark.exists():
            self.patch(p.LOSS, self.changes[p.LOSS])
            self.current[p.LOSS] = self.changes[p.LOSS]
            self.tree_check()
            self.compile("loss-spline")
            copy_libraries(self.build / "lib", self.gpu)
        self.current[p.LOSS] = self.changes[p.LOSS]
        self.loss_libs = library_hashes(self.gpu)
        need({k for k in tr.LIBS if self.loss_libs[k] != self.base_libs[k]} == {"libceleritas.so"},
             "能损样条应仅改变 libceleritas.so。")
        save(self.gpu / "changes.json", {str(p.LOSS): sha(self.tree / p.LOSS)})
        save(gpu_mark, dict(label=self.gpu.name, source=tr.IMPORTS, libraries=self.loss_libs))
        self.check_links(self.gpu)
        self.units = compile_units(self)

    def synthetic(self):
        self.fixtures.mkdir(exist_ok=True)
        for n in (50, 100):
            labels = bytes((2*x + 3*y + z + x//4 + y*z//13) % 5
                           for x in range(n) for y in range(n) for z in range(n))
            rect_input.write_geometry(self.fixtures / f"synthetic-{n}.json", labels, n)

    def probe_settings(self):
        return temporary_settings(check=(check, dict(
            G4=self.g4, BASE=self.out, LIB=self.orange, FIX=self.fixtures)))

    def mapping(self):
        self.synthetic()
        mark = self.orange / "rect.json"
        if not mark.exists():
            self.patch(p.UNIVERSE, self.changes[p.UNIVERSE])
            self.current[p.UNIVERSE] = self.changes[p.UNIVERSE]
            self.tree_check()
            self.compile("orange", target="orange")
            write_once(self.orange / "liborange.so", (self.build / "lib/liborange.so").read_bytes())
            env = self.link_env(self.orange, self.cpu)
            with self.probe_settings():
                dest = self.work / "orange-test"
                dest.mkdir(exist_ok=True)
                inc = ["-I" + str(q) for q in (self.tree / "src", self.build / "include")]
                probe = check.build_host(dest, env, inc, ROOT / "rect/probe.cc", self.orange)
                for n in (50, 100):
                    result = subprocess.check_output(
                        [probe, self.fixtures / f"synthetic-{n}.json", str(n), self.orange / "liborange.so"],
                        cwd=dest, env=env, text=True)
                    need(f"Verified {n**3} centers," in result, "映射几何检查失效。")
                    print(result.strip(), flush=True)
        self.current[p.UNIVERSE] = self.changes[p.UNIVERSE]
        count = sum(name.startswith("src/orange/") for name in self.units)
        library = sha(self.orange / "liborange.so")
        need(count > 60 and library != self.base_libs["liborange.so"], "材料映射未生效。")
        save(mark, dict(**tr.ORANGE, base=self.base_libs, library=library, objects=count))
        self.check_links(self.cpu, mapped=True)
        self.check_links(self.gpu, mapped=True)

    def generate_headers(self, dest, workspace, indexed):
        """Regenerate both variants using the *pristine* upstream ORANGE header."""
        def generate(path):
            return source_overlay.generate(path, source=self.source / "src", workspace=workspace)

        if indexed:
            need(density_header.ABI == tr.DENSITY_ABI, "CT-v3 ABI 不符。")
            with temporary_settings(variant=(density_header, dict(stage=generate))):
                return density_header.generate(dest)
        return generate(dest)

    def preflight(self):
        for name in ABI_UNITS:
            abi_bytes(self.source, name)
        with tempfile.TemporaryDirectory(prefix="studio-nav-") as tmp:
            work = Path(tmp).resolve()
            for i, expected in enumerate((tr.CT_HEADERS, tr.DENSITY_HEADERS)):
                out = self.generate_headers(work / str(i), work, bool(i))
                need(headers(out) == expected, "从原版源码生成的导航头与校验值不同。")

    def navigation_sources(self, nav, indexed):
        inc = nav / "include"
        expected = tr.DENSITY_HEADERS if indexed else tr.CT_HEADERS
        abi = tr.DENSITY_ABI if indexed else tr.CT_ABI
        with tempfile.TemporaryDirectory(dir=self.work, prefix="nav-headers-") as tmp:
            staged = self.generate_headers(Path(tmp) / "include", self.work, indexed)
            need(headers(staged) == expected, "生成的导航头与校验值不同。")
            for name in expected:
                write_once(inc / name, (staged / name).read_bytes())
        need(headers(inc) == expected, "导航头与预期不同。")
        # ORANGE has quoted sibling includes. Install the headers in the private
        # tree so those translation units see the same variant as CUDA.
        changes = {Path("src") / name: (inc / name).read_bytes() for name in expected}
        for name in ABI_UNITS:
            data = abi_bytes(self.source, name)
            marker = f"return {tr.CT_ABI}u;".encode()
            need(data.count(marker) == 1, "导航接口标记不唯一。")
            changes[Path(name)] = data.replace(marker, f"return {abi}u;".encode())
        # After a restart the private tree may already contain a partial v3
        # build. Never revert it to v2 or relink a validated snapshot.
        finished = (nav / "verified.json").is_file()
        for key, data in changes.items():
            if not finished:
                self.patch(key, data)
            self.current[key] = data
        expected_changes = tr.source_receipt.DENSITY_PATCHED if indexed else tr.source_receipt.PATCHED
        need({str(k): digest(v) for k, v in self.current.items()} == expected_changes,
             "导航与物理源文件未匹配指定的修正版本。")
        if finished:
            plan = tr.checked_json(nav / "plan.json", "导航库构建记录")
            need(plan.get("scripts") == self.scripts and plan.get("arch") == self.arch
                 and plan.get("source_changes") == expected_changes, "不能复用不同的导航库构建。")
            if indexed:
                self.tree_check()
            return None
        return self.tree_check()

    def nav_checks(self, nav, indexed):
        folder = nav / "lib"
        self.check_links(folder)
        env = self.link_env(folder)
        for stem in ("orange", "celeritas"):
            symbols = subprocess.check_output(["nm", "-D", "--defined-only", folder / f"lib{stem}.so"],
                                              env=env, cwd=self.work, text=True)
            need(f" studio_ct_nav_{stem}_abi\n" in symbols, "缺少导航接口 " + stem)
        # These two executables perform only synthetic host geometry checks.
        tests = []
        with self.probe_settings():
            dest = Path(tempfile.mkdtemp(prefix="nav-tests-", dir=self.work))
            inc = ["-I" + str(q) for q in
                   (nav / "include", self.tree / "src", self.build / "include")]
            test = check.build_host(dest, env, inc, ROOT / "rect/nav/host_test.cc", folder)
            probe = check.build_host(dest, env, inc, ROOT / "rect/probe.cc", folder)
            for n in (50, 100):
                tests.append(check.check_size(dest, env, test, probe, n, folder))
            native = [check.check_native(dest, env, test, folder, shape, spacing)
                      for shape, spacing in check.NATIVE_FIXTURES]
            density = []
            if indexed:
                for count, shape, spacing in density_geometry.FIXTURES:
                    fixture = dest / f"density-{count}.json"
                    fixture.write_bytes(density_geometry.fixture(count, shape, spacing))
                    cmd = [test, "native", *map(str, shape), *map(str, spacing), fixture,
                           folder / "liborange.so", str(count)]
                    text = subprocess.check_output(cmd, cwd=dest, env=env, text=True, timeout=900,
                                                   stderr=subprocess.STDOUT)
                    row, = [json.loads(s.split(" ", 1)[1]) for s in text.splitlines()
                            if s.startswith("NATIVE_RESULT ")]
                    density.append(dict(count=count, tagged_sha256=sha(fixture), result=row))
                density_geometry.verify_receipt(density, need)
        return dict(geometry=tests, native=native, **({"density": density} if indexed else {}))

    def navigation(self, indexed=False):
        nav = self.nav.with_name("ct-nav-v3") if indexed else self.nav
        abi = tr.DENSITY_ABI if indexed else tr.CT_ABI
        source_hash = self.navigation_sources(nav, indexed)
        if source_hash is None:
            return
        self.compile(nav.name)
        need(compile_units(self) == self.units and self.tree_check() == source_hash,
             "编译时源码或编译单元发生改变。")
        counts = inspect_dependencies(self, self.units)
        object_hashes = {key: sha(self.build / key) for key in self.units}

        def compiled(key):
            obj, = (name for name, source in self.units.items() if source == self.tree / key)
            return object_hashes[obj]

        lib = nav / "lib"
        libraries = copy_libraries(self.build / "lib", lib)
        results = self.nav_checks(nav, indexed)
        plan = dict(format=NAV_FORMAT, abi=abi, arch=self.arch, source_hash=INPUT_HASH,
                    patched_hash=source_hash, source_changes={str(k): digest(v) for k, v in self.current.items()},
                    release=self.loss_libs, overlay=headers(nav / "include"), scripts=self.scripts,
                    marker_object=compiled(p.LOSS), v1_object=compiled(p.UNIVERSE), **counts)
        need(self.scripts == scripts(), "本次编译过程中工具脚本已改变。")
        save(nav / "plan.json", plan)
        manifest = dict(label="studio-ct-source", abi=abi, plan=sha(nav / "plan.json"),
                        headers=tr.CT_HEADERS["orange/OrangeTrackView.hh"],
                        loss_spline_process=plan["marker_object"], v1_mapping=plan["v1_object"],
                        libraries=libraries, object_hashes=object_hashes)
        save(lib / "fingerprint.json", manifest)
        save(nav / "verified.json", dict(manifest=sha(lib / "fingerprint.json"), **results))

    def publish(self):
        required = [
            "prefix/include/corecel/Config.hh", "prefix/include/corecel/Version.hh",
            "combined/fingerprint.json", "loss-spline/fingerprint.json", "loss-spline/changes.json",
            "orange/rect.json", "ct-nav-v2/plan.json", "ct-nav-v2/lib/fingerprint.json",
            "ct-nav-v2/verified.json",
        ]
        required.extend(sorted(tr.source_receipt.DENSITY_REQUIRED))
        config = self.prefix / "lib/cmake/Celeritas"
        for name in ("CeleritasConfig.cmake", "CeleritasConfigVersion.cmake",
                     "CeleritasTargets.cmake", "CeleritasTargets-release.cmake"):
            need((config / name).is_file(), "私有 CMake 导出不完整 " + name)
        required.extend(q.relative_to(self.out).as_posix() for q in config.glob("*.cmake"))
        required.extend("prefix/lib/" + name for name in tr.LIBS)
        need(library_hashes(self.prefix / "lib") == self.base_libs, "私有前缀与基础库不一致。")
        prefix_files = {q.relative_to(self.prefix): sha(q) for q in self.prefix.rglob("*") if q.is_file()}
        ready = dict(format=FORMAT, source_hash=INPUT_HASH, scripts=self.scripts,
                     prefix_hash=old.fingerprint(prefix_files), prefix_files=len(prefix_files),
                     files={key: sha(self.out / key) for key in required},
                     arch=self.arch, compiler=self.stamp["gcc"], toolkit=self.stamp["cuda"],
                     geant4="11.4.3", celeritas="0.7.1")
        # Exercise exactly the Studio validator before making the installation
        # visible. Explicit roots here prevent any fallback to legacy libraries.
        os.environ.update(G4LAB=str(self.root), CELERPREFIX=str(self.prefix),
                          Geant4_DIR=str(self.g4dir), LATTICE_ARCH=self.arch,
                          LATTICE_JOBS=str(self.jobs), LD_LIBRARY_PATH=self.env["LD_LIBRARY_PATH"])
        be = tr.Backend()
        be.fresh, be.ready = self.out, ready
        be.libs, be.orange, be.nav = {"cpu": self.cpu, "gpu": self.gpu}, self.orange, self.nav
        be.doctor(require_gpu=False, include_nav=True)
        be.use_density_nav()
        be.doctor(require_gpu=False, include_nav=True)
        need(scripts() == self.scripts, "构建中脚本发生了变化。")
        save(self.out / "ready.json", ready)
        print("已完成独立源码安装", self.out)


def verify():
    root = location() / "fresh-v1"
    need((root / "ready.json").is_file(), "此运行目录尚未完成独立源码安装。")
    be = tr.Backend()
    need(be.fresh == root, "工作台没有选择该独立环境。")
    be.doctor(require_gpu=False, include_nav=True)
    if tr.source_receipt.DENSITY_REQUIRED <= be.ready["files"].keys():
        be.use_density_nav()
        be.doctor(require_gpu=False, include_nav=True)
    prefix = root / "prefix"
    files = {q.relative_to(prefix): sha(q) for q in prefix.rglob("*") if q.is_file()}
    need(len(files) == be.ready["prefix_files"] and old.fingerprint(files) == be.ready["prefix_hash"],
         "私有前缀文件与初次安装不一致。")
    print("独立安装复核通过。")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    actions.add_parser("verify", help="完整复核新安装，不编译")
    for action, text in (("preflight", "只读检查编译依赖和源文件"), ("build", "创建新的私有安装")):
        cmd = actions.add_parser(action, help=text)
        cmd.add_argument("--source", required=True, type=Path, help="已解包的 Celeritas 0.7.1 目录")
        cmd.add_argument("--arch", required=True, help="明确的 CUDA 架构号，如 120")
        cmd.add_argument("--jobs", type=int, default=2, choices=range(1, 13))
        if action == "build":
            cmd.add_argument("--resume", action="store_true", help="从本机同一未完成的受信任目录续编")
    args = parser.parse_args()
    if args.action == "verify":
        verify()
        return
    install = Install(args.source, args.arch, args.jobs)
    if args.action == "preflight":
        install.preflight()
        print("源码与工具检查通过。目标目录", install.root)
        return
    install.start(args.resume)
    install.physical()
    install.mapping()
    install.navigation()
    install.navigation(indexed=True)
    install.publish()
    verify()


if __name__ == "__main__":
    try:
        main()
    except (tr.Problem, OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
        sys.exit("独立环境准备未完成，" + str(exc))
