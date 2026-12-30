"""Compare actual Geant4 CPU navigation to the tagged Celeritas view, geometry only."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

from . import check
from .overlay import BASE, HERE, TMP, geometry_bytes, require


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="save the comparison in workspace tmp")
    options = parser.parse_args()
    check.validate()
    report = {}
    success = True
    with tempfile.TemporaryDirectory(dir=TMP, prefix="ct-reference-") as temp:
        work = Path(temp)
        env, inc = check.prepare(work)
        env["LAB_PHANTOM"] = "ct"
        g4 = check.G4
        exe = work / "reference"
        subprocess.run(["/usr/bin/c++", "-std=c++17", "-O1", "-DNDEBUG", "-pipe", *inc,
                        "-I" + temp, "-I" + str(check.ORACLE.parent),
                        "-I" + str(HERE.parents[1] / "src"), "-I" + str(g4 / "include/Geant4"),
                        HERE / "reference.cc", "-o", exe, "-L" + str(check.LIB),
                        "-L" + str(BASE / "combined"), "-L" + str(g4 / "lib"),
                        "-Wl,-rpath-link," + str(g4 / "lib"), "-lorange", "-lgeocel", "-lcorecel",
                        "-lG4run", "-lG4geometry", "-lG4materials", "-lG4intercoms", "-lG4global",
                        "-lG4clhep", "-ldl"], check=True, cwd=work, env=env)
        for n in (50, 100):
            folder = work / str(n)
            folder.mkdir()
            labels = bytes((2*x + 3*y + z + x//4 + y*z//13) % 5
                           for x in range(n) for y in range(n) for z in range(n))
            (folder / "ct-material.u8").write_bytes(labels)
            (folder / "tagged.json").write_bytes(geometry_bytes(labels, n))
            result = subprocess.check_output([exe, str(n), "tagged.json"],
                                             text=True, cwd=folder, env=env)
            data, = [json.loads(row.split(" ", 1)[1]) for row in result.splitlines()
                     if row.startswith("REFERENCE ")]
            report[n] = data
            for key, expected in (("ordinary", 136), ("simultaneous", 32), ("center", 26)):
                row = data[key]
                print(n, key, {k: v for k, v in row.items() if k != "failures"})
                if row["rays"] != expected or row["passed"] != expected or row["g4_zero_steps"]:
                    success = False
                if row["failures"]:
                    success = False
                    print("First mismatch", row["failures"][0])
    if options.record:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=TMP,
                                         prefix="ct-g4-", suffix=".json", delete=False) as f:
            json.dump(report, f, indent=2, allow_nan=False, sort_keys=True)
            f.write("\n")
            print("Recorded", f.name)
    require(success, "G4Navigator and ORANGE disagree")


if __name__ == "__main__":
    main()
