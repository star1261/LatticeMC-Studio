"""Only synthetic host geometry tests. Optionally compile, never launch, CUDA probes."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile

from rect import rect_input, rect_input_native
from .overlay import (BASE, HERE, LAB, SRC, TMP, geometry_bytes,
                      geometry_bytes_native, require, sha, stage)

G4 = LAB / "install/geant4"
LIB = LAB / "install/lattice-ct-orange"
FIX = LAB / "build/ct-orange/v1"
CUDA = Path("/usr/local/cuda-12.9/bin/nvcc")
ORACLE = HERE.parent / "lab/compare.cc"


def validate():
    require(TMP.is_relative_to("/mnt/c") and TMP.resolve(strict=True) == TMP,
            "requires workspace tmp on C:")
    for base, name in ((LAB, "installation"), (HERE.parents[1], "sources")):
        subprocess.run(["sha256sum", "--quiet", "-c", HERE.parent / f"{name}-v1.sha256"],
                       cwd=base, check=True)
    require(sha(ORACLE) == "b35db2a7bf3db349401fb02600d39e81e2b37856462f396e57a77a7ea16ce13f",
            "the comparison oracle changed")


def write_oracle(work):
    # Reuse the precise reference tests from the earlier shell experiment.
    # Omit its main and the old A/B dispatch assumption. No sources are edited.
    helpers, _ = ORACLE.read_text().split("Json compare(char const* file,int n,")
    (work / "lab_oracle.hh").write_text(helpers + "} // namespace\n")


def prepare(work):
    headers = stage(work / "include")
    write_oracle(work)
    env = dict(os.environ, TMPDIR=str(work), TMP=str(work), TEMP=str(work),
               XDG_CACHE_HOME=str(work), CUDA_VISIBLE_DEVICES="-1", CUDA_CACHE_DISABLE="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    env["LD_LIBRARY_PATH"] = os.pathsep.join(map(str, (LIB, BASE / "combined", G4 / "lib")))
    inc = ["-I" + str(h) for h in (headers, SRC, BASE / "build/include")]
    return env, inc


def build_host(work, env, inc, src, libroot=LIB):
    exe = work / src.stem
    # Verification of published libraries reuses the already generated
    # overlay, but starts from an empty per-check scratch directory.
    if src.name == "host_test.cc" and not (work / "lab_oracle.hh").is_file():
        write_oracle(work)
    subprocess.run(["/usr/bin/c++", "-std=c++17", "-O1", "-DNDEBUG", "-pipe",
                    *inc, "-I" + str(work), "-I" + str(ORACLE.parent),
                    "-I" + str(G4 / "include/Geant4"), src, "-o", exe, "-L" + str(libroot),
                    *(["-L" + str(BASE / "combined")] if libroot == LIB else []),
                    "-L" + str(G4 / "lib"),
                    "-Wl,-rpath-link," + str(G4 / "lib"), "-lorange", "-lgeocel", "-lcorecel",
                    "-lG4geometry", "-lG4global", "-lG4clhep", "-ldl"],
                   cwd=work, env=env, check=True)
    return exe


def compile_device(work, env, inc):
    obj = work / "compile_probe.o"
    subprocess.run([CUDA, "-std=c++17", "-O3", "-DNDEBUG", "-Xcompiler=-fPIC",
                    "--generate-code=arch=compute_120,code=[compute_120,sm_120]",
                    *inc, "-c", HERE / "compile_probe.cu", "-o", obj],
                   cwd=work, env=env, check=True)
    names = subprocess.check_output(["nm", "-C", obj], text=True, cwd=work, env=env)
    for fn in ("initialize", "propagate", "boundary", "limit_msc", "apply_msc"):
        require("ct_compile_only::" + fn + "(" in names, "missing compile probe " + fn)
    print("Five CUDA interface probes compiled, never launched.", flush=True)


def check_size(work, env, exe, regression, n, libroot=LIB):
    original = FIX / f"synthetic-{n}.json"
    labels = bytes((2*x + 3*y + z + x//4 + y*z//13) % 5
                   for x in range(n) for y in range(n) for z in range(n))
    require(original.read_bytes() == rect_input.geometry_bytes(labels, n), "different fixture")
    test = work / "tagged.json"
    with test.open("xb") as stream:
        stream.write(geometry_bytes(labels, n))
    result = subprocess.check_output([exe, str(n), original, test, libroot / "liborange.so"],
                                     text=True, cwd=work, env=env)
    pair, = [json.loads(line.split(" ", 1)[1]) for line in result.splitlines()
             if line.startswith("NAV_RESULT ")]
    old, trial = pair
    key = "exact_edge_corner_ties"
    require(old["navigation"][key]["passed"] == 0 and not old["enabled"],
            "original v1 no longer reproduces the defect")
    require(old["shell"]["original_points"]["max_shortfall_mm"] == 75.,
            "original v1 shell changed")
    require(old["inside"]["points_by_medium"] == trial["inside"]["points_by_medium"],
            "new navigator changed a material")
    for row in pair:
        ordinary = row["navigation"]["ordinary_and_near_edges"]
        require(ordinary["passed"] == ordinary["tested"] == 136, "ordinary rays")
    ties = trial["navigation"][key]
    require(ties["passed"] == ties["tested"] == 32, "simultaneous crossings")
    worst = max(max(row["max_below_g4_mm"], row["max_above_g4_mm"])
                for row in trial["shell"].values())
    require(worst < 1.e-9 and all(row["zero"] == 0 for row in trial["shell"].values()),
            "shell differs from G4Box")
    print(n, "grid, 136 ordinary and 32 simultaneous rays passed, max shell error mm", worst)
    print("State checks", trial["state_checks"], flush=True)
    lines = subprocess.check_output([regression, test, str(n), libroot / "liborange.so"],
                                    text=True, cwd=work, env=env)
    full, = [line for line in lines.splitlines() if line.startswith("Verified ")]
    print(full, flush=True)
    record = {"n": n, "original": old, "trial": trial,
              "tagged_sha256": sha(test), "full_probe": full}
    test.unlink()  # Only our newly written temporary tagged copy
    return record


NATIVE_FIXTURES = (
    ((7, 5, 4), (2.0, 3.0, 4.0)),
    ((61, 45, 39), (6.0, 8.0, 10.0)),
)


def native_labels(shape):
    nx, ny, nz = shape
    return bytes((2 * x + 3 * y + z + x // 4 + y * z // 13) % 5
                 for x in range(nx) for y in range(ny) for z in range(nz))


def check_native(work, env, exe, libroot=LIB, shape=(7, 5, 4), spacing=(2.0, 3.0, 4.0)):
    """Host navigation check of the generic branch on one non-cubic fixture."""
    nx, ny, nz = shape
    labels = native_labels(shape)
    with tempfile.TemporaryDirectory(dir=work, prefix="native-") as folder:
        scratch = Path(folder)
        tagged = scratch / "tagged.json"
        tagged.write_bytes(geometry_bytes_native(labels, shape, spacing))
        output = subprocess.check_output(
            [str(exe), "native", str(nx), str(ny), str(nz),
             str(spacing[0]), str(spacing[1]), str(spacing[2]),
             str(tagged), str(libroot / "liborange.so")],
            text=True, cwd=scratch, env=env, timeout=900)
        row, = [json.loads(line.split(" ", 1)[1]) for line in output.splitlines()
                if line.startswith("NATIVE_RESULT ")]
        require(row["shape"] == list(shape) and row["spacing_mm"] == list(spacing),
                "native fixture identity")
        require(row["centres"] == nx * ny * nz and row["columns"] == 3
                and row["face_ties"] == 6 and row["oblique"] == 8,
                "incomplete native cover")
        require(row["max_edge_error_cm"] < 1.e-13
                and row["max_safety_error_cm"] < 1.e-9
                and row["max_step_error_cm"] < 1.e-9,
                "native geometry error")
        record = {"shape": list(shape), "spacing_mm": list(spacing),
                  "tagged_sha256": sha(tagged), "result": row}
        tagged.unlink()
        return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="50 cubed only")
    parser.add_argument("--cuda-compile", action="store_true")
    parser.add_argument("--record", action="store_true", help="save JSON under workspace tmp")
    args = parser.parse_args()
    validate()
    with tempfile.TemporaryDirectory(dir=TMP, prefix="ct-nav-") as tmp:
        work = Path(tmp)
        env, inc = prepare(work)
        exe = build_host(work, env, inc, HERE / "host_test.cc")
        regression = build_host(work, env, inc, HERE.parent / "probe.cc")
        results = [check_size(work, env, exe, regression, n)
                   for n in ((50,) if args.quick else (50, 100))]
        native = [check_native(work, env, exe, LIB, shape, spacing)
                  for shape, spacing in NATIVE_FIXTURES]
        if args.cuda_compile:
            compile_device(work, env, inc)
        record = {
            "scope": "host geometry only, no transport, no GPU execution",
            "cuda_compile_only": args.cuda_compile,
            "hashes": {p.name: sha(p) for p in (
                HERE / "StudioCtNav.i.hh", HERE / "overlay.py", HERE / "check.py",
                HERE / "host_test.cc", HERE / "compile_probe.cu", ORACLE,
                work / "include/orange/OrangeTrackView.hh", LIB / "liborange.so")},
            "results": results,
            "native": native,
        }
    if args.record:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=TMP, prefix="ct-nav-",
                                         suffix=".json", delete=False) as output:
            json.dump(record, output, allow_nan=False, indent=2, sort_keys=True)
            output.write("\n")
            print("Recorded", output.name)


if __name__ == "__main__":
    main()
