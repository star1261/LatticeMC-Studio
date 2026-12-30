"""Check the installed v1 ORANGE library against the two synthetic fixtures."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="save or verify safety-v1.json")
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    lab = Path(os.environ.get("G4LAB", "/opt/g4lab")).resolve(strict=True)
    base = lab / "install/lattice-03"
    geom = lab / "install/lattice-ct-orange"
    g4 = lab / "install/geant4/lib"
    temporary = lab / "build/ct-orange"
    if temporary.resolve(strict=True) != temporary:
        raise RuntimeError("unexpected build directory")
    library = geom / "liborange.so"
    fixtures = [temporary / "v1" / f"synthetic-{n}.json" for n in (50, 100)]
    for folder, key in ((lab, "installation-v1"), (here.parent, "sources-v1")):
        subprocess.run(["sha256sum", "--quiet", "-c", here / (key + ".sha256")],
                       cwd=folder, check=True)
    source = here / "safety_probe.cc"
    with tempfile.TemporaryDirectory(dir=temporary, prefix="safety-") as work:
        env = dict(os.environ, TMPDIR=work, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                   CUDA_VISIBLE_DEVICES="-1")
        exe = Path(work) / "safety_probe"
        subprocess.run(["/usr/bin/c++", "-std=c++17", "-O1", "-DNDEBUG",
                        "-I" + str(base / "tree/src"), "-I" + str(base / "build/include"),
                        source, "-o", exe, "-L" + str(geom), "-L" + str(base / "combined"),
                        "-Wl,-rpath-link," + str(g4), "-lorange", "-lgeocel", "-lcorecel", "-ldl"],
                       cwd=work, check=True, env=env)
        env["LD_LIBRARY_PATH"] = os.pathsep.join(map(str, (geom, base / "combined", g4)))
        output = subprocess.check_output([exe, *fixtures, library], cwd=work, text=True, env=env)
    rows, = [json.loads(line.split(" ", 1)[1]) for line in output.splitlines()
             if line.startswith("SAFETY_RESULT ")]
    if [s["n"] for s in rows] != [50, 100]:
        raise RuntimeError("expected both synthetic fixtures")
    for s in rows:
        n = s["n"]
        faces = 3 * n * (n - 1)
        points = 2 * n**2 + 6 * faces + 18 + s["angle_midpoints"]
        if (s["same_medium_faces"] + s["different_medium_faces"] != faces or
                sum(s["interior_points_per_material"]) != points or
                s["shell_points"] != 32**3 - 16**3 + 36 + 2):
            raise RuntimeError("missing safety samples")
        s["interior_points"] = points
        s["interior_safety_queries"] = 3 * points
    record = {
        "scope": "Celeritas 0.7.1 host ORANGE geometry only, synthetic labels",
        "material_order": ["AirInsert", "Water", "LungInsert", "SoftInsert", "BoneInsert"],
        "sha256": {p.name: sha(p) for p in [library, *fixtures, source, Path(__file__)]},
        "tolerance_mm": 1e-9,
        "samples": rows,
    }
    body = json.dumps(record, indent=2, allow_nan=False, sort_keys=True) + "\n"
    if args.record:
        path = here / "safety-v1.json"
        try:
            with path.open("x", encoding="utf-8") as f:
                f.write(body)
        except FileExistsError:
            if path.read_text(encoding="utf-8") != body:
                raise RuntimeError("different safety report, preserving existing file")
    print(body, end="")


if __name__ == "__main__":
    main()
