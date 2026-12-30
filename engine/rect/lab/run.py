"""Replay the host-only air-shell experiment from the Studio root."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

from .candidate import implicit_air


HERE = Path(__file__).resolve().parent
TMP = HERE.parents[2] / "tmp"
LAB = Path(os.environ.get("G4LAB", "/opt/g4lab")).resolve(strict=True)
BASE = LAB / "install/lattice-03"
LIB = LAB / "install/lattice-ct-orange"
G4 = LAB / "install/geant4"
FIX = LAB / "build/ct-orange/v1"


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def compile_comparison(folder, env):
    exe = folder / "compare"
    subprocess.run(["/usr/bin/c++", "-std=c++17", "-O1", "-DNDEBUG", "-pipe",
                    "-I" + str(BASE / "tree/src"), "-I" + str(BASE / "build/include"),
                    "-I" + str(G4 / "include/Geant4"), HERE / "compare.cc", "-o", exe,
                    "-L" + str(LIB), "-L" + str(BASE / "combined"), "-L" + str(G4 / "lib"),
                    "-Wl,-rpath-link," + str(G4 / "lib"),
                    "-lorange", "-lgeocel", "-lcorecel", "-lG4geometry",
                    "-lG4global", "-lG4clhep", "-ldl"], cwd=folder, env=env, check=True)
    return exe


def compare(exe, folder, env, n):
    source = FIX / f"synthetic-{n}.json"
    candidate = folder / "implicit.json"
    with candidate.open("xb") as f:
        f.write(implicit_air(source.read_bytes()))
    out = subprocess.check_output([exe, str(n), source, candidate, LIB / "liborange.so"],
                                  text=True, cwd=folder, env=env)
    rows, = [json.loads(row.split(" ", 1)[1]) for row in out.splitlines()
             if row.startswith("COMPARED ")]
    for entry in rows:
        s = entry["shell"]["original_points"]
        print(n, "implicit" if entry["implicit"] else "v1",
              "shortfall_mm", s["max_shortfall_mm"], "max_above_G4_mm", s["max_above_g4_mm"],
              "extension_zero", entry["shell"]["plane_extensions"]["zero"],
              "voxel_error_mm", entry["inside"]["max_vs_g4_mm"])
        print("  Ordinary rays passed", entry["navigation"]["ordinary_and_near_edges"]["passed"])
        print("  Edge and corner ties", entry["navigation"]["exact_edge_corner_ties"], flush=True)
    a, b = rows
    require(a["inside"] == b["inside"], "internal safety changed")
    old = a["shell"]["original_points"]
    require(old["zero"] == 1 and old["below_truth"] == 11794
            and old["max_shortfall_mm"] == 75., "failed to reproduce v1")
    require(b["shell"]["original_points"]["zero"] == 0 and
            all(v["max_shortfall_mm"] < 1.e-5 for v in b["shell"].values()),
            "insufficient shell correction")
    require(not a["root_simple_safety"] and b["root_simple_safety"], "wrong root flags")
    for entry in rows:
        normal = entry["navigation"]["ordinary_and_near_edges"]
        require(normal["passed"] == normal["tested"] == 136, "ordinary ray mismatch")
        require(all(v["max_adapter_error_mm"] < 1.e-8 for v in entry["shell"].values()),
                "adapter changed the G4 scalar bound")
    key = "exact_edge_corner_ties"
    require(a["navigation"][key]["sequence"] == b["navigation"][key]["sequence"],
            "edge and corner behavior changed")
    if b["navigation"][key]["tested"] != b["navigation"][key]["passed"]:
        print("LIMITATION: both geometries have unresolved simultaneous surface crossings.")
    out = subprocess.check_output([FIX / "probe", candidate, str(n), LIB / "liborange.so"],
                                  text=True, cwd=folder, env=env)
    summary, = [row for row in out.splitlines() if row.startswith("Verified ")]
    print(summary, flush=True)
    result = {"n": n, "candidate_sha256": hashlib.sha256(candidate.read_bytes()).hexdigest(),
              "candidate_regression": summary, "comparison": rows}
    candidate.unlink()  # Only the file created by this function in its own temporary directory
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="50 cubed only")
    parser.add_argument("--record", action="store_true", help="save to workspace tmp")
    args = parser.parse_args()
    require(TMP.is_relative_to("/mnt/c") and TMP.resolve(strict=True) == TMP,
            "expected the existing C: workspace tmp directory")
    for base, name in ((LAB, "installation"), (HERE.parents[1], "sources")):
        subprocess.run(["sha256sum", "--quiet", "-c", HERE.parent / f"{name}-v1.sha256"],
                       cwd=base, check=True)
    with tempfile.TemporaryDirectory(dir=TMP, prefix="ct-air-") as tmp:
        folder = Path(tmp)
        env = dict(os.environ, CUDA_VISIBLE_DEVICES="-1", CUDA_CACHE_DISABLE="1",
                   OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                   TMPDIR=tmp, TMP=tmp, TEMP=tmp, XDG_CACHE_HOME=tmp)
        exe = compile_comparison(folder, env)
        env["LD_LIBRARY_PATH"] = os.pathsep.join(map(str, (LIB, BASE / "combined", G4 / "lib")))
        results = [compare(exe, folder, env, n) for n in ((50,) if args.quick else (50, 100))]
    if args.record:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=TMP, prefix="ct-air-",
                                         suffix=".json", delete=False) as f:
            json.dump(results, f, indent=2, allow_nan=False)
            f.write("\n")
            print("Recorded", f.name)


if __name__ == "__main__":
    main()
