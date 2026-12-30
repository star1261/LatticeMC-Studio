#!/usr/bin/env python3
"""Build and inspect multi-architecture release candidates entirely offline in WSL."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from tools.workspace import PACK, BuildError, canonical, child, read_json, record, require, sha, tree

LOCK = read_json(PACK / "engine.lock.json")
TARGETS = LOCK["targets"]
ARCH = LOCK["arch"]


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="staged source/Studio tree")
    sub = parser.add_subparsers(dest="action", required=True)
    for action in ["preflight", "libraries", "configure", "programs", "seal", "audit"]:
        cmd = sub.add_parser(action)
        if action == "audit":
            cmd.add_argument("--engine", type=Path, required=True, help="unpacked approved engine directory")
        else:
            cmd.add_argument("--out", type=Path, required=True, help="new private directory")
        if action in ("preflight", "libraries"):
            cmd.add_argument("--celeritas", type=Path, required=True, help="pristine 0.7.1 release tree")
            cmd.add_argument("--headers", type=Path, help="optional comparison to reviewed ct-nav-v2 headers")
        if action in ("configure", "programs", "seal"):
            cmd.add_argument("--libraries", type=Path, required=True, help="completed fresh-v1 directory")
        if action in ("libraries", "programs"):
            cmd.add_argument("--jobs", type=int, default=3, choices=range(1, 4))
        if action == "seal":
            cmd.add_argument("--programs", type=Path, required=True)
        if action in ("seal", "audit"):
            cmd.add_argument("--cuobjdump", default="cuobjdump", help="CUDA 12.9 cuobjdump path")
    return parser.parse_args()


def inputs(source):
    # A candidate must describe the actual native input files, even when its
    # source differs from the desktop lock. The lock itself is never updated.
    names = read_json(PACK / "compiled.lock.json")
    result = {name: sha(child(source, name)) for name in names if not name.startswith("src/")}
    # Match the desktop inventory rule, including added and removed source files.
    staged = tree(child(source, "src"))
    require(staged, "The staged src directory is empty")
    result.update({"src/" + name: digest for name, digest in staged.items()})
    return result


def check_commands(commands, media, influence):
    cuda = [row for row in commands if row["file"].endswith(".cu")]
    require(len(cuda) == 17, "Unexpected CUDA translation unit count")
    for row in cuda:
        cmd = row["command"]
        name = Path(row["file"]).name
        require(all("sm_" + code in cmd for code in TARGETS) and "compute_120" in cmd
                and "--use_fast_math" not in cmd and "-ffast-math" not in cmd
                and ("STUDIO_CT_EXTENDED_MEDIA=1" in cmd) == media
                and ("STUDIO_INFLUENCE=1" in cmd) == (influence and name == "score.cu"),
                f"Unexpected release compilation flags for {name}")


def programs(args, support):
    source, fresh, out = args.source, args.libraries, args.out
    prefix = fresh / "prefix"
    build = args.action == "programs"
    before = inputs(source)
    libraries = tree(fresh) if build else None
    probe = sha(HERE / "probe.cu")
    nvcc = Path(shutil.which("nvcc") or "").resolve()
    require(nvcc.is_file(), "Missing nvcc")
    g4 = Path(subprocess.check_output(["geant4-config", "--prefix"], text=True).strip())
    env = dict(os.environ, HOME=str(out), CUDA_VISIBLE_DEVICES="-1", CUDA_CACHE_DISABLE="1",
               LD_LIBRARY_PATH=f"{prefix}/lib:{g4}/lib:{nvcc.parent.parent}/lib64")
    for var in ("CXXFLAGS", "CUDAFLAGS", "CFLAGS", "LDFLAGS", "LD_PRELOAD", "LD_AUDIT",
                "NVCC_PREPEND_FLAGS", "NVCC_APPEND_FLAGS"):
        env.pop(var, None)
    for media in (False, True):
        nav = fresh / ("ct-nav-v3" if media else "ct-nav-v2")
        plan = read_json(nav / "plan.json")
        expected = support.tr.DENSITY_HEADERS if media else support.tr.CT_HEADERS
        require(plan["overlay"] == expected == support.headers(nav / "include")
                and plan["abi"] == (support.tr.DENSITY_ABI if media else support.tr.CT_ABI)
                and plan["arch"] == ARCH and plan["scripts"] == support.scripts(),
                f"Unexpected navigation ABI or pinned inputs in {nav}")
        name = "regular-media" if media else "regular"
        cache = out / "obj" / name
        for influence in (False, True):
            variant = name + ("-influence" if influence else "")
            print("Configuring", variant, flush=True)
            command = [
                "cmake", "-S", source, "-B", cache, "-G", "Ninja",
                "-DCMAKE_BUILD_TYPE=Release", f"-DCMAKE_PREFIX_PATH={prefix}",
                f"-DGeant4_DIR={g4}/lib/cmake/Geant4", f"-DCMAKE_CUDA_ARCHITECTURES={ARCH}",
                f"-DCeleritas_DIR={prefix}/lib/cmake/Celeritas",
                f"-DCMAKE_PROJECT_INCLUDE={source}/rect/nav/StudioCt.cmake",
                f"-DSTUDIO_CT_ROOT={nav}", "-DSTUDIO_INFLUENCE=" + ("ON" if influence else "OFF"),
                "-DCMAKE_SKIP_RPATH=ON", "-DCMAKE_EXPORT_COMPILE_COMMANDS=ON",
            ]
            subprocess.run(command, cwd=out, env=env, check=True)
            commands = read_json(cache / "compile_commands.json")
            check_commands(commands, media, influence)
            record(out / "commands" / (variant + ".json"), commands)
            if build:
                subprocess.run(["cmake", "--build", cache, "--target", "lattice_gpu",
                                "--parallel", str(args.jobs)], cwd=out, env=env, check=True)
                dest = out / "bin" / variant / "lattice_gpu"
                dest.parent.mkdir(parents=True)
                shutil.copyfile(cache / "lattice_gpu", dest)
                dest.chmod(0o500)

    if build:
        flags = [f"-gencode=arch=compute_{sm},code=sm_{sm}" for sm in TARGETS]
        flags.append(f"-gencode=arch=compute_{TARGETS[-1]},code=compute_{TARGETS[-1]}")
        # The repository may live under a user-specific mount. Pass NVCC
        # only a staged file below the same neutral root as the native build.
        local_probe = out / "probe.cu"
        shutil.copyfile(HERE / "probe.cu", local_probe)
        require(sha(local_probe) == probe, "Device probe changed during staging")
        subprocess.run([nvcc, "-O3", "--cudart=shared", "--fmad=false", *flags, local_probe,
                        "-o", out / "bin/device_check"], cwd=out, env=env, check=True)
        require(inputs(source) == before and sha(HERE / "probe.cu") == sha(local_probe) == probe
                and tree(fresh) == libraries,
                "Source, probe or dependencies changed while building")
        record(out / "programs.json", dict(inputs=before, binaries=tree(out / "bin"),
                                           probe=probe, libraries=libraries, arch=ARCH))
    print("Checked all four program configurations", flush=True)


def main():
    args = arguments()
    require(sys.platform.startswith("linux") and sys.version_info >= (3, 11),
            "Use Python 3.11+ inside WSL")
    require(TARGETS == ["75", "86", "89", "120"] and ARCH == "75-real;86-real;89-real;120",
            "Review architecture targets and device probe together")
    os.umask(0o077)
    for field, value in vars(args).items():
        if isinstance(value, Path):
            setattr(args, field, canonical(value))
    src = args.source
    require((src / "support/portable.py").is_file() and (src / "transport.py").is_file(),
            "Run the source staging step first")
    if args.action != "audit":
        root = args.out
        require(not os.path.lexists(root) and not any(
            root.is_relative_to(v) for k, v in vars(args).items() if k != "out" and isinstance(v, Path))
            and not any(c.isspace() or c in ":,;\\" for c in str(root)),
            "Choose a new local build directory outside input trees, without spaces or links")
        if args.action != "preflight":
            root.mkdir(parents=True)
            if args.action != "libraries":
                (root / "tmp").mkdir()
                os.environ.update({k: str(root / "tmp") for k in ("TEMP", "TMP", "TMPDIR")})

    sys.path[:0] = [str(src / "support"), str(src)]
    import portable as support
    require(support.ROOT == src, "Wrong staged source tree")
    try:
        support.scripts()
        if args.action in ("preflight", "libraries"):
            from libraries import build_libraries
            build_libraries(args, support, ARCH, TARGETS)
        elif args.action in ("configure", "programs"):
            programs(args, support)
        else:
            from seal import check_or_seal
            check_or_seal(args, support, LOCK, inputs(src), sha(HERE / "probe.cu"))
    except support.tr.Problem as exc:
        raise BuildError(str(exc)) from exc


if __name__ == "__main__":
    try:
        main()
    except (BuildError, OSError, KeyError, ValueError, subprocess.SubprocessError) as error:
        sys.exit(f"Release build stopped: {error}")
