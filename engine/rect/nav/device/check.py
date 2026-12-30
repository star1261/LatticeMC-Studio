"""Isolated CUDA navigation test, independent of Studio's build and launchers.

Build never initializes CUDA, run is explicit. Only synthetic local fixtures.
"""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

from .. import check as host
from ..overlay import BASE, HERE, SRC, TMP, geometry_bytes, require, sha

HERE_DEVICE = Path(__file__).resolve().parent
STUDIO = HERE.parents[1]
RUNTIME = TMP.parent / "LatticeGPURuntime/ct-nav-v1"
LIB = RUNTIME / "lib"
CUDA = host.CUDA.parent.parent
G4 = host.G4
LIBS = ("accel", "celeritas", "orange", "geocel", "corecel")
REFERENCE = HERE / "reference.cc"
SOURCES = ("probe.cu", "probe.hh", "main.cc", "check.py")
EXPECTED = {
    50: ((136, 10294, 10046), (32, 1664, 1600), (26, 676, 650)),
    100: ((136, 20420, 20172), (32, 3264, 3200), (26, 1326, 1300)),
}


def audit():
    require(TMP.is_relative_to("/mnt/c") and TMP.resolve(strict=True) == TMP, "expected C: tmp")
    require(sha(REFERENCE) == "3d30b62210421f9bcd4654e0cfdeb6560d85281d4eb1cf6872dd5e9f0ebde175",
            "changed G4 ray corpus")
    require(sha(host.ORACLE) == "b35db2a7bf3db349401fb02600d39e81e2b37856462f396e57a77a7ea16ce13f",
            "changed G4 oracle")
    fp = LIB / "fingerprint.json"
    require(sha(fp) == "0e7bdb0cecb56d18aa3d475a3cddebeb4e6dd1cffe1b135a57ec8cd484786ce6"
            == json.loads((RUNTIME / "verified.json").read_text())["manifest"],
            "expected verified CT runtime")
    manifest = json.loads(fp.read_text())
    require(manifest["abi"] == 0x5A100001 and manifest["plan"] == sha(RUNTIME / "plan.json"),
            "wrong build plan")
    libs = {"lib" + s + ".so": sha(LIB / ("lib" + s + ".so")) for s in LIBS}
    require(manifest["libraries"] == libs, "library hash mismatch")
    plan = json.loads((RUNTIME / "plan.json").read_text())
    for name, digest in plan["overlay"].items():
        require(sha(RUNTIME / "include" / name) == digest, "changed CT navigation header")
    paths = [REFERENCE, host.ORACLE, host.ORACLE.parent / "box_safety.hh",
             HERE / "Guard.hh", HERE / "overlay.py", HERE / "check.py",
             STUDIO / "rect/rect_input.py",
             *(STUDIO / "src" / s for s in ("CtReference.hh", "StudioMedia.hh", "WaterPhantom.hh")),
             *(HERE_DEVICE / s for s in SOURCES)]
    return {"runtime": str(RUNTIME), "manifest": sha(fp), "libraries": libs,
            "overlay": plan["overlay"], "sources": {str(p.relative_to(STUDIO)): sha(p) for p in paths}}


def environment(work):
    env = dict(os.environ, TMPDIR=str(work), TMP=str(work), TEMP=str(work), XDG_CACHE_HOME=str(work),
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", CUDA_CACHE_DISABLE="1", LAB_PHANTOM="ct")
    for key in ("LD_PRELOAD", "CPATH", "CPLUS_INCLUDE_PATH", "LIBRARY_PATH"):
        env.pop(key, None)
    env["LD_LIBRARY_PATH"] = os.pathsep.join(map(str, (LIB, G4 / "lib", CUDA / "lib64")))
    return env


def linkage(work, env):
    text = subprocess.check_output(["ldd", "./ct-device"], cwd=work, env=env, text=True)
    require("not found" not in text, "missing shared library")
    for s in LIBS:
        name = "lib" + s + ".so"
        lines = [line.strip().split() for line in text.splitlines() if line.strip().startswith(name + " ")]
        require(len(lines) == 1 and lines[0][1] == "=>" and lines[0][2] == str(LIB / name),
                "unexpected loader resolution for " + name)
    return text


def build(work, env, stamp):
    env["CUDA_VISIBLE_DEVICES"] = "-1"
    work.mkdir()
    host.write_oracle(work)
    body = REFERENCE.read_text()
    begin = body.index("    for (int i=0;i<24;++i)")
    end = body.index("    manager->OpenGeometry();", begin)
    (work / "rays.inc").write_text(body[begin:end])
    inc = ["-I" + str(path) for path in (RUNTIME / "include", SRC, BASE / "build/include", HERE,
                                          work, host.ORACLE.parent, STUDIO / "src")]
    commands = [
        [host.CUDA, "-std=c++17", "-O3", "-DNDEBUG", "-Xcompiler=-fPIC",
         "--generate-code=arch=compute_120,code=[compute_120,sm_120]", *inc, "-c",
         HERE_DEVICE / "probe.cu", "-o", "probe.o"],
        ["/usr/bin/c++", "-std=c++17", "-O1", "-DNDEBUG", "-pipe", *inc,
         "-I" + str(G4 / "include/Geant4"), "-I" + str(CUDA / "include"),
         "-c", HERE_DEVICE / "main.cc", "-o", "main.o"],
        ["/usr/bin/c++", "main.o", "probe.o", "-o", "ct-device",
         "-L" + str(LIB), "-L" + str(G4 / "lib"), "-L" + str(CUDA / "lib64"),
         "-Wl,-rpath-link," + str(G4 / "lib"), "-Wl,--no-as-needed",
         *["-l" + s for s in LIBS], "-Wl,--as-needed", "-lG4run", "-lG4geometry", "-lG4materials",
         "-lG4intercoms", "-lG4global", "-lG4clhep", "-lcudart", "-ldl", "-pthread"],
    ]
    for cmd in commands:
        print("Building", cmd[-1] if cmd[1] != "main.o" else "ct-device", flush=True)
        subprocess.run(cmd, cwd=work, env=env, check=True)
    (work / "ldd.txt").write_text(linkage(work, env))
    require(stamp == audit(), "changed inputs during build")
    save(work / "build.json", {"inputs": stamp, "exe": sha(work / "ct-device"),
                               "commands": [list(map(str, cmd)) for cmd in commands]})
    print("Built and verified linkage, no device launch", work, flush=True)


def save(path, data):
    with path.open("x", encoding="utf-8") as f:
        json.dump(data, f, allow_nan=False, indent=2, sort_keys=True)
        f.write("\n")


def run(work, env, stamp):
    build_record = json.loads((work / "build.json").read_text())
    require(stamp == build_record["inputs"] and sha(work / "ct-device") == build_record["exe"],
            "rebuild after any source, executable or library change")
    linkage(work, env)
    results = {}
    for n, expected in EXPECTED.items():
        with tempfile.TemporaryDirectory(dir=work, prefix="synthetic-") as scratch:
            folder = Path(scratch)
            labels = bytes((2*x + 3*y + z + x//4 + y*z//13) % 5
                           for x in range(n) for y in range(n) for z in range(n))
            (folder / "ct-material.u8").write_bytes(labels)
            (folder / "tagged.json").write_bytes(geometry_bytes(labels, n))
            print("Checking synthetic grid", n, flush=True)
            output = subprocess.check_output([work / "ct-device", str(n)], cwd=folder,
                                              env=env, text=True, timeout=150)
            row, = [json.loads(s.split(" ", 1)[1]) for s in output.splitlines()
                    if s.startswith("DEVICE_NAV ")]
            require(row["n"] == n and row["device"], "missing CUDA identity")
            for group, counts in zip(("ordinary", "simultaneous", "center"), expected):
                got = row[group]
                require((got["passed"], got["segments"], got["cells"]) == counts,
                        "incorrect step or cell count for " + group)
                require(got["initial_safety_checks"] == (0 if group == "center" else counts[0])
                        and got["midpoint_safety_checks"] == got["capped_midpoint_checks"] == counts[1],
                        "incomplete safety checks")
                print(n, group, counts, got["max_error_mm"], flush=True)
            require(row["turns"]["passed"] == 208 and row["turns"]["secondary_initializations"] == 416
                    and len(row["external_air"]) == 7, "incomplete additional checks")
            row["synthetic_u8_sha256"] = sha(folder / "ct-material.u8")
            row["tagged_sha256"] = sha(folder / "tagged.json")
            results[n] = row
    require(stamp == audit(), "changed inputs during checks")
    with tempfile.NamedTemporaryFile(dir=work, suffix=".json", prefix="result-", mode="w",
                                     encoding="utf-8", delete=False) as f:
        json.dump({"build": build_record, "grids": results}, f, allow_nan=False, sort_keys=True, indent=2)
        f.write("\n")
        print("Passed on", results[100]["device"], "report", f.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("build", "run"))
    parser.add_argument("--name", default="ct-device-v1", help="fresh folder under workspace tmp")
    args = parser.parse_args()
    require(re.fullmatch(r"ct-device-[A-Za-z0-9_-]+", args.name), "invalid work folder")
    stamp = audit()
    work = TMP / args.name
    require(work.resolve() == work, "invalid temporary path")
    (build if args.action == "build" else run)(work, environment(work), stamp)


if __name__ == "__main__":
    main()
