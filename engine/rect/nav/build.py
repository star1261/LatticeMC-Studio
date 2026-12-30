"""Build a separate Studio CT library set from the frozen 0.7.1 release.

The original Ninja graph and all inputs are opened read-only. All writes,
including compiler scratch, go beneath the selected C: workspace tmp path.
This script never invokes the original build system or runs particle transport.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import struct
import subprocess
import tempfile

from . import check
from .overlay import BASE, HERE, LAB, SRC, TMP, require, sha, stage


OLD = BASE / "build"
RELEASE = BASE / "loss-spline"
V1 = LAB / "build/ct-orange/v1"
CUDA = check.CUDA.parent.parent
CXX = Path("/usr/bin/c++")
ORDER = ("libcorecel.so", "libgeocel.so", "liborange.so", "libceleritas.so", "libaccel.so")
MAPPING = "src/orange/CMakeFiles/orange.dir/detail/UniverseInserter.cc.o"
PROCESS = "src/celeritas/CMakeFiles/celeritas_geant4.dir/ext/detail/GeantProcessImporter.cc.o"
ABI = 0x5A100002

# A changed graph requires re-auditing which source objects see the inline
# header. No shell strings from the project or the Ninja file are executed.
PINNED = {
    OLD / "build.ninja": "c19c903484ecd7c5f189486f12891a14fff70952d63700df55fb7a4f64766f8c",
    OLD / ".ninja_deps": "d96fb5722e682017f58861f6e09681bc49724d1d90d482021795862edbf46a69",
    OLD / "CMakeFiles/rules.ninja": "69b8a5a59143c1cd2d58bec5b08c4b60d38019d49adda68f849f6a500b51081a",
    RELEASE / "fingerprint.json": "b6ada4eefd73c9c04dcae335789190ff27160e80e4e07409bc9bda8c523fabe0",
    RELEASE / "changes.json": "2bc15f7f93eed60360a54f47011a4804404b3f10cc1a3f0bb2ec8fdbc4a2712d",
    OLD / PROCESS: "5bf596732d0240de415954c0a449d83921c96ad340c6cec9e15ab8e437adf0c6",
    V1 / "UniverseInserter.cc.o": "525759eb89221f6815897d82e18047e667fdca316042862b8f248441763cb2cd",
}
OBJECTS = {
    "libcorecel.so": "46308a0b36ae7e06acd4aa19f8a4c02ea1bbc406e9968b0a96dcf1a3790aa2c6",
    "libgeocel.so": "bd6d15953bc220ad3e96c6e09b52561ee0de760259c63ee26e2879f598d89536",
    "liborange.so": "7c35e9b88cfab22a87fab98628c2c41d350ba90b41f2af0273b136516089bb0d",
    "libceleritas.so": "241cdfd3b5cacb3b9b8f3d7ebaeffbfd58d150ca1af21c07c6350eeeb4daaa6b",
    "libaccel.so": "8b06ed8e092d6bccba965ce5adb407f10735a9a6cf6fb071c3553fa8fc31b9d7",
}
SOURCE_DIGEST = "961a4d5311e7de0d3f529ac652022709f4ec16062b9be4ed7aba1995ef765fd4"


def digest(paths):
    return hashlib.sha256(b"".join(bytes.fromhex(sha(Path(p))) for p in paths)).hexdigest()


def save(path, data):
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as f:
        json.dump(data, f, sort_keys=True, indent=2)
        f.write("\n")
    Path(f.name).replace(path)


def closure():
    """Read Ninja deps v4 node names and latest dependency lists, in memory."""
    blob = (OLD / ".ninja_deps").read_bytes()
    require(blob[:16] == b"# ninjadeps\n\x04\x00\x00\x00", "not a Ninja v4 dependency log")
    paths, deps = [], {}
    cursor = 16
    while cursor < len(blob):
        raw, = struct.unpack_from("<I", blob, cursor)
        size = raw & 0x7fffffff
        cursor += 4
        if raw >> 31:
            data = struct.unpack_from("<" + "I" * (size // 4), blob, cursor)
            deps[paths[data[0]]] = [paths[x] for x in data[3:]]
        else:
            checksum, = struct.unpack_from("<I", blob, cursor+size-4)
            require((checksum ^ 0xffffffff) == len(paths), "invalid dependency index")
            paths.append(blob[cursor:cursor+size-4].rstrip(b"\0").decode())
        cursor += size
    require(cursor == len(blob), "malformed dependency log")
    hits = sorted(o for o, files in deps.items()
                  if any(p.endswith("/orange/OrangeTrackView.hh") for p in files))
    require(len(hits) == 140 and sum(o.endswith(".cu.o") for o in hits) == 64
            and PROCESS not in hits and MAPPING not in hits, "unexpected dependency closure")
    local = sorted({p for o in hits for p in deps[o] if p.startswith(
        (str(SRC)+"/", str(OLD / "include")+"/"))})
    require(len(local) == 922 and digest(local) == SOURCE_DIGEST,
            "a source or configuration dependency changed")
    return hits, deps


def recipes():
    check.validate()
    for path, expected in PINNED.items():
        require(sha(path) == expected, "unexpected release input " + str(path))
    baseline = json.loads((RELEASE / "fingerprint.json").read_text())["libraries"]
    require(set(baseline) == set(ORDER), "invalid loss-spline release")
    for name in ORDER:
        require(sha(RELEASE / name) == sha(OLD / "lib" / name) == baseline[name],
                "loss-spline library mismatch " + name)
    hits, deps = closure()
    lines = (OLD / "build.ninja").read_text().splitlines()
    links, units = {}, {}
    for i, line in enumerate(lines):
        if not line.startswith("build "):
            continue
        key = line.split()[1][:-1]
        if key not in hits and key not in {"lib/" + name for name in ORDER}:
            continue
        params = {}
        j = i+1
        while lines[j].startswith("  "):
            k, _, value = lines[j].strip().partition(" = ")
            params[k] = shlex.split(value)
            j += 1
        inputs = line.split(" |", 1)[0].split()[3:]
        if key in hits:
            source, = map(Path, inputs)
            require(source.is_relative_to(SRC) and source.suffix in (".cu", ".cc"),
                    "unexpected compile recipe")
            units[key] = (source, params)
        else:
            name = key.split("/")[-1]
            require(all(o in deps and (OLD / o).resolve(strict=True) == OLD / o for o in inputs),
                    "object missing from dependency graph")
            require(digest(OLD / o for o in inputs) == OBJECTS[name], "object drift " + name)
            links[name] = (inputs, params)
    all_objects = [o for objs, _ in links.values() for o in objs]
    require(len(all_objects) == len(set(all_objects)) == len(deps) == 557
            and set(all_objects) == set(deps) and set(units) == set(hits)
            and MAPPING in links["liborange.so"][0] and PROCESS in links["libceleritas.so"][0],
            "incomplete library graph")
    return baseline, links, units


def link(dest, link_data, env, *, mode, replacements=None):
    name = dest.name
    nodes, params = link_data
    libraries = []
    for arg in params["LINK_LIBRARIES"]:
        if arg.startswith("lib/"):
            require(Path(arg).name in ORDER, "unknown dependency")
            arg = (dest.parent if mode == "ct" else OLD / "lib") / Path(arg).name
        elif arg.startswith("-Wl,-rpath,"):
            if mode == "ct":
                arg = f"-Wl,-rpath,$ORIGIN:{check.G4}/lib:{CUDA}/lib64"
            elif mode == "v1":
                arg = f"-Wl,-rpath,$ORIGIN:{BASE}/combined:{check.G4}/lib"
        libraries.append(arg)
    replacements = dict(replacements or {})
    if mode in ("v1", "ct") and name == "liborange.so":
        replacements[MAPPING] = V1 / "UniverseInserter.cc.o"
    objects = [replacements.get(node, OLD / node) for node in nodes]
    require(len(set(objects)) == len(nodes), "duplicate linked object")
    cmd = [CXX, "-fPIC", *params["LANGUAGE_COMPILE_FLAGS"], "-shared", "-Wl,-soname,"+name,
           "-o", dest, *objects, *params.get("LINK_PATH", []), *libraries]
    subprocess.run(cmd, cwd=dest.parent, env=env, check=True)


def reproduce(work, baseline, links, env):
    """Prove that old target objects really include the loss-spline and v1 fixes."""
    with tempfile.TemporaryDirectory(dir=work / "tmp", prefix="relink-") as scratch:
        for name in ORDER:
            file = Path(scratch) / name
            link(file, links[name], env, mode="original")
            require(sha(file) == baseline[name], "cannot reproduce " + name)
            file.unlink()
        file = Path(scratch) / "liborange.so"
        link(file, links[file.name], env, mode="v1")
        require(sha(file) == sha(check.LIB / file.name), "failed to reproduce CT v1 mapping")
    print("Reproduced five loss-spline libraries and CT v1 ORANGE byte for byte.", flush=True)


def output_path(value):
    root = Path(value)
    if not root.is_absolute():
        root = TMP / root
    require(TMP.resolve(strict=True) == TMP and TMP.is_relative_to("/mnt/c")
            and TMP in root.parents and root.resolve() == root and not root.is_symlink()
            and not any(c.isspace() or c in ":,;" for c in str(root)),
            "use a new directory under workspace tmp, without spaces or linker delimiters")
    return root


def environment(work):
    temp = str(work / "tmp")
    env = dict(os.environ, TMPDIR=temp, TMP=temp, TEMP=temp, XDG_CACHE_HOME=temp,
               CUDA_VISIBLE_DEVICES="-1", CUDA_CACHE_DISABLE="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    for name in ("CPATH", "CPLUS_INCLUDE_PATH", "C_INCLUDE_PATH", "LIBRARY_PATH",
                 "LD_PRELOAD", "LD_LIBRARY_PATH", "NVCC_PREPEND_FLAGS", "NVCC_APPEND_FLAGS"):
        env.pop(name, None)
    return env


def workspace(work, baseline, units, *, density=False):
    require(not work.exists() or (work.is_dir() and ((work / ".studio-nav").is_file()
            or not any(work.iterdir()))), "output directory is in use for another purpose")
    work.mkdir(parents=True, exist_ok=True)
    require(not any(p.is_symlink() for p in work.rglob("*")), "redirected output path")
    (work / ".studio-nav").touch(exist_ok=True)
    (work / "tmp").mkdir(exist_ok=True)
    env = environment(work)
    stamp = {
        "abi": ABI, "workspace": str(work), "release": baseline, "marker_object": sha(OLD / PROCESS),
        "v1_object": sha(V1 / "UniverseInserter.cc.o"), "sources": SOURCE_DIGEST,
        "compilers": [str(CXX), str(check.CUDA)],
        "scripts": {name: sha(HERE / name) for name in
                    ("build.py", "overlay.py", "StudioCtNav.i.hh")},
        "objects": sorted(units),
    }
    generator = stage
    if density:
        from . import density_header
        generator = density_header.generate
        stamp["abi"] = density_header.ABI
        stamp["scripts"]["density_header.py"] = sha(HERE / "density_header.py")
    env["STUDIO_BUILD_ABI"] = str(stamp["abi"])
    with tempfile.TemporaryDirectory(dir=work / "tmp", prefix="headers-") as tmp:
        headers = generator(Path(tmp) / "include")
        stamp["overlay"] = {str(p.relative_to(headers)): sha(p)
                            for p in headers.rglob("*") if p.is_file()}
        plan = work / "plan.json"
        if plan.exists():
            require(json.loads(plan.read_text()) == stamp, "inputs changed, choose a new --out")
        else:
            save(plan, stamp)
        if not (work / "include").exists():
            shutil.copytree(headers, work / "include")
        for name, fingerprint in stamp["overlay"].items():
            require(sha(work / "include" / name) == fingerprint, "staged header changed")
    return env


ABI_UNITS = {"orange/OrangeParams.cc": "orange",
             "celeritas/geo/detail/BoundaryAction.cc": "celeritas"}


def compile_one(work, env, unit, *, reuse=True):
    node, (src, params) = unit
    rel = str(src.relative_to(SRC))
    out = work / "objects" / (rel + ".o")
    record = out.with_suffix(".json")
    if reuse and record.is_file() and out.is_file():
        saved = json.loads(record.read_text())
        if saved["node"] == node and saved["object"] == sha(out):
            return out, "reused"
    out.parent.mkdir(parents=True, exist_ok=True)
    cu = src.suffix == ".cu"
    flags = params["FLAGS"]
    includes = ["-I" + str(work / "include")]
    if rel.startswith("orange/") or rel in ABI_UNITS:
        # The six ORANGE units use a quoted sibling include, which would
        # otherwise take priority over every -I overlay. Copy only these
        # source files and adjust the include in the private copy.
        code = src.read_text()
        if rel.startswith("orange/"):
            require(code.count('#include "OrangeTrackView.hh"') == 1, "unexpected quoted include")
            code = code.replace('#include "OrangeTrackView.hh"', '#include "orange/OrangeTrackView.hh"')
        if rel in ABI_UNITS:
            code += f'''
#include "orange/OrangeTrackView.hh"
extern "C" unsigned studio_ct_nav_{ABI_UNITS[rel]}_abi()
{{
    static_assert(celeritas::detail::StudioCtNav::marker==0x5a10);
    return {int(env.get("STUDIO_BUILD_ABI", ABI))}u;
}}
'''
        includes.append("-I" + str(src.parent))
        src = work / "private-src" / rel
        src.parent.mkdir(parents=True, exist_ok=True)
        src.write_text(code)
    depfile = out.with_suffix(".d")
    log = out.with_suffix(".log")
    command = ([check.CUDA, "-forward-unknown-to-host-compiler"] if cu else [CXX])
    command += [*params["DEFINES"], *includes, *params["INCLUDES"], *flags,
                "-MD", "-MT", out, "-MF", depfile]
    if cu:
        command += ["-x", "cu"]
    command += ["-c", src, "-o", out]
    with log.open("w") as stream:
        result = subprocess.run(command, cwd=work, env=env, stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"compile failed: {rel}, see {log}\n{log.read_text()[-2500:]}")
    dependencies = depfile.read_text()
    require(str(work / "include/orange/OrangeTrackView.hh") in dependencies
            and str(work / "include/orange/StudioCtNav.i.hh") in dependencies
            and str(SRC / "orange/OrangeTrackView.hh") not in dependencies,
            "incorrect include resolution for " + rel)
    save(record, {"node": node, "object": sha(out), "dependency": sha(depfile),
                  "argv": [str(x) for x in command]})
    return out, "compiled"


def compile_units(work, env, units, jobs):
    def execute(item):
        return compile_one(work, env, item)

    # Schedule expensive kernels first. Limit parallel work to the requested
    # number of independent compilers, with no nvcc --threads expansion.
    items = sorted(units.items(), key=lambda kv: (not kv[0].endswith(".cu.o"), kv[0]))
    changed = {}
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        pending = {}
        next_item = 0
        while next_item < len(items) or pending:
            while next_item < len(items) and len(pending) < jobs:
                item = items[next_item]
                pending[pool.submit(execute, item)] = item[0]
                next_item += 1
            from concurrent.futures import FIRST_COMPLETED, wait
            for done in wait(pending, return_when=FIRST_COMPLETED).done:
                node = pending.pop(done)
                obj, status = done.result()
                changed[node] = obj
                print(f"[{len(changed)}/{len(items)}] {status} {node.split('.dir/')[-1]}", flush=True)
    require(set(changed) == set(units), "incomplete object substitution")
    return changed


def load_env(env, folder):
    return dict(env, LD_LIBRARY_PATH=os.pathsep.join(
        map(str, (folder, check.G4 / "lib", CUDA / "lib64"))))


def verify_paths(target, folder, env, *, need_all):
    lines = subprocess.check_output(["ldd", target], cwd=folder, env=load_env(env, folder),
                                    text=True).splitlines()
    resolved = set()
    for line in lines:
        require("not found" not in line, "unresolved library: " + line)
        fields = line.split()
        if fields and fields[0] in ORDER:
            require(len(fields) >= 3 and Path(fields[2]) == folder / fields[0],
                    "unexpected CT library path: " + line)
            resolved.add(fields[0])
    expected = set(ORDER) if need_all else set(ORDER) - {"libaccel.so"}
    if target.name in ORDER:
        expected.discard(target.name)
    require(expected <= resolved, "missing CT libraries " + str(expected - resolved))


def check_links(folder, env):
    verify_paths(folder / "libaccel.so", folder, env, need_all=True)
    for name in ORDER:
        dynamic = subprocess.check_output(["readelf", "-d", folder / name], env=env, text=True)
        require("$ORIGIN" in dynamic and str(OLD) not in dynamic, "old RPATH in " + name)
    for stem in ("orange", "celeritas"):
        symbols = subprocess.check_output(["nm", "-D", "--defined-only", folder / f"lib{stem}.so"],
                                          text=True, env=env)
        require(" studio_ct_nav_" + stem + "_abi\n" in symbols, "missing CT ABI in " + stem)


def publish(work, env, links, changed):
    ready = work / "lib"
    require(not ready.exists(), "already built, use verify")
    with tempfile.TemporaryDirectory(dir=work / "tmp", prefix="release-") as tmp:
        folder = Path(tmp) / "lib"
        folder.mkdir()
        for name in ORDER:
            link(folder / name, links[name], env, mode="ct", replacements=changed)
        check_links(folder, env)
        save(folder / "fingerprint.json", {
            "label": "studio-ct-exact", "abi": int(env.get("STUDIO_BUILD_ABI", ABI)), "plan": sha(work / "plan.json"),
            "headers": sha(work / "include/orange/OrangeTrackView.hh"),
            "loss_spline_process": sha(OLD / PROCESS), "v1_mapping": sha(V1 / "UniverseInserter.cc.o"),
            "libraries": {name: sha(folder / name) for name in ORDER},
            "substitutions": {node: sha(obj) for node, obj in changed.items()},
        })
        folder.rename(ready)
    print("Built private CT-only libraries in", ready, flush=True)


def verify(work, env, exe=None):
    folder = work / "lib"
    data = json.loads((folder / "fingerprint.json").read_text())
    require(data["abi"] == int(env.get("STUDIO_BUILD_ABI", ABI)) and data["plan"] == sha(work / "plan.json")
            and data["libraries"] == {name: sha(folder / name) for name in ORDER},
            "private library set changed")
    check_links(folder, env)
    if exe:
        verify_paths(Path(exe).resolve(strict=True), folder, env, need_all=True)
        print("All five libraries resolved to the new CT directory for", exe)
    run_env = load_env(env, folder)
    with tempfile.TemporaryDirectory(dir=work / "tmp", prefix="verify-") as tmp:
        scratch = Path(tmp)
        inc = ["-I" + str(d) for d in (work / "include", SRC, OLD / "include")]
        host = check.build_host(scratch, run_env, inc, HERE / "host_test.cc", folder)
        regression = check.build_host(scratch, run_env, inc, HERE.parent / "probe.cc", folder)
        checks = [check.check_size(scratch, run_env, host, regression, n, folder) for n in (50, 100)]
        native = [check.check_native(scratch, run_env, host, folder, shape, spacing)
                  for shape, spacing in check.NATIVE_FIXTURES]
    save(work / "verified.json", {"manifest": sha(folder / "fingerprint.json"),
                                  "geometry": checks, "native": native})
    print("Verified complete CT library set. Host geometry only.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "build", "verify"))
    parser.add_argument("--density", action="store_true", help="separate CT-v3 density-bin layout")
    parser.add_argument("--out", default="ct-nav-v1", help="directory below the C: workspace tmp")
    parser.add_argument("--jobs", type=int, choices=(1, 2, 3), default=1)
    parser.add_argument("--exe", type=Path, help="also check all five dependencies of this Studio binary")
    args = parser.parse_args()
    work = output_path(args.out)
    baseline, links, units = recipes()
    env = workspace(work, baseline, units, density=args.density)
    with (work / ".studio-nav").open("r+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if args.action == "verify" or (work / "lib").is_dir():
            verify(work, env, args.exe)
            return
        reproduce(work, baseline, links, env)
        if args.action == "prepare":
            for node, (src, params) in units.items():
                if str(src.relative_to(SRC)) in ABI_UNITS:
                    path, status = compile_one(work, env, (node, (src, params)))
                    print(status, path, flush=True)
            print("Ready for 140 replacements, including 64 CUDA units. No GPU execution.")
            return
        changed = compile_units(work, env, units, args.jobs)
        # Check that no upstream input changed while nvcc was working.
        recipes()
        publish(work, env, links, changed)
        verify(work, env, args.exe)


if __name__ == "__main__":
    main()
