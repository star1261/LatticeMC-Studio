"""Re-link an isolated Celeritas 0.7.1 ORANGE library from existing release objects.

Do not run the old build system or write into any of its directories. First
reproduce the original ELF byte for byte. One object is then rebuilt from
the original upstream source with a small mapping fix. The test uses only
synthetic materials, Celeritas host geometry and no particle physics.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

from rect_input import write_geometry


HERE = Path(__file__).resolve().parent
LAB = Path(os.environ.get("G4LAB", "/opt/g4lab")).resolve(strict=True)
BASE = LAB / "install" / "lattice-03"
LIB = BASE / "combined"
SRC = BASE / "tree" / "src"
ORIG = BASE / "build"
OUT = LAB / "install" / "lattice-ct-orange"
CXX = "/usr/bin/c++"
NAME = "liborange.so"
TARGET = "src/orange/CMakeFiles/orange.dir/detail/UniverseInserter.cc.o"
SHA_SRC = "f56dd04b5c34e18ba15e0e3a23bdbc93326f1772e6ec3934807140aa9b9b37c1"
PATCH = """
    // Local adaptation for a rect array inside a canonical Geant4 model.
    // Each cell is a placement of a daughter universe. Its *leaf* owns the
    // physical material. The structural cell still occupies an ImplVolumeId.
    if (volume_params_)
    {
        CELER_VALIDATE(type == UnivType::rect_array,
                       << "unexpected untyped implementation volume");
        volume_ids_.reserve(volume_ids_.size() + volume_labels.size());
        volume_instance_ids_.reserve(volume_instance_ids_.size() + volume_labels.size());
        for (std::size_t i = 0; i < volume_labels.size(); ++i)
        {
            volume_ids_.push_back(VolumeId{});
            volume_instance_ids_.push_back(VolumeInstanceId{});
        }
    }
"""


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_root(tag):
    require(re.fullmatch(r"[a-z0-9_-]{1,28}", tag), "invalid build name")
    build = LAB / "build" / "ct-orange" / tag
    for path in (build, OUT):
        require(path.resolve() == path and not path.is_symlink(), "unexpected redirected build path")
    return build


def run(build, argv, paths=()):
    env = dict(os.environ, TMPDIR=str(build), OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    if paths:
        env["LD_LIBRARY_PATH"] = os.pathsep.join(map(str, paths))
    subprocess.run([str(x) for x in argv], check=True, cwd=build, env=env)


def old_libraries():
    expected = json.loads((LIB / "fingerprint.json").read_text())["libraries"]
    require(set(expected) == {"libaccel.so", "libceleritas.so", "libgeocel.so",
                              "libcorecel.so", NAME}, "unrecognized baseline library set")
    for name, fingerprint in expected.items():
        require(sha(LIB / name) == fingerprint, "baseline file changed: " + name)
    return expected


def build_library(build):
    original = old_libraries()
    source = SRC / "orange/detail/UniverseInserter.cc"
    require(sha(source) == SHA_SRC, "unsupported Celeritas source")
    require(sha(ORIG / "lib" / NAME) == original[NAME], "different ORANGE release")
    recipe = (ORIG / "build.ninja").read_text().splitlines()
    line, = [x for x in recipe if x.startswith("build lib/liborange.so: ")]
    names = line.split(" || ", 1)[0].split()[3:]
    require(names.count(TARGET) == 1 and len(names) > 60, "unsupported ORANGE link recipe")
    for name in names:
        require(re.fullmatch(r"src/orange/CMakeFiles/[A-Za-z0-9_./]+\.(cc|cu)\.o", name)
                and ".." not in name and (ORIG / name).resolve(strict=True) == ORIG / name,
                "invalid object in release build")
    build.mkdir(parents=True, exist_ok=False)
    g4 = LAB / "install" / "geant4" / "lib"
    cuda_path, = [line.split("=", 1)[1] for line in (ORIG / "CMakeCache.txt").read_text().splitlines()
                  if line.startswith("CMAKE_CUDA_COMPILER:FILEPATH=")]
    cuda = Path(cuda_path).parent.parent / "targets" / "x86_64-linux" / "lib"
    deps = ["libG4geometry.so", "libG4graphics_reps.so", "libG4intercoms.so",
            "libG4global.so", "libG4clhep.so", "libG4ptl.so.3.0.0"]

    def link(dest, changed):
        # Do not consume shell commands from the existing build description.
        objects = [(build / "UniverseInserter.cc.o" if changed and x == TARGET else ORIG / x)
                   for x in names]
        rpath = (f"$ORIGIN:{LIB}:{g4}" if changed else f"{ORIG / 'lib'}:{g4}:")
        run(build, [CXX, "-fPIC", "-O3", "-DNDEBUG", "-shared", "-Wl,-soname," + NAME,
                    "-o", dest, *objects, "-L" + str(cuda / "stubs"), "-L" + str(cuda),
                    "-Wl,-rpath," + rpath, LIB / "libgeocel.so", LIB / "libcorecel.so",
                    *(g4 / dep for dep in deps), "-lcudadevrt", "-lcudart_static",
                    "-lrt", "-lpthread", "-ldl", "-Wl,-rpath-link," + str(g4)])

    baseline = build / "baseline.so"
    link(baseline, False)
    require(sha(baseline) == original[NAME], "release relink does not reproduce original")
    print("Original ORANGE reproduced from", len(names), "objects", flush=True)
    code = source.read_text()
    mark = "    VecLabel volume_labels)\n{"
    require(code.count(mark) == 1, "failed to find the untyped volume overload")
    patched = build / source.name
    patched.write_text(code.replace(mark, mark + PATCH))
    run(build, [CXX, "-Dorange_EXPORTS", "-I" + str(SRC), "-I" + str(ORIG / "include"),
                "-I" + str(source.parent), "-O3", "-DNDEBUG", "-std=c++17", "-fPIC",
                "-o", "UniverseInserter.cc.o", "-c", patched])
    link(build / NAME, True)
    require(sha(build / NAME) != original[NAME] and old_libraries() == original, "invalid isolated build")
    record = {"format": "studio-orange-1", "base": original, "upstream": SHA_SRC,
              "patched": sha(patched), "library": sha(build / NAME), "objects": len(names)}
    (build / "build.json").write_text(json.dumps(record, sort_keys=True, indent=2) + "\n")
    print("Isolated library", record["library"], flush=True)


def build_probe(build):
    g4 = LAB / "install" / "geant4" / "lib"
    run(build, [CXX, "-std=c++17", "-O2", "-DNDEBUG", "-I" + str(SRC),
                "-I" + str(ORIG / "include"), HERE / "probe.cc", "-o", "probe",
                "-L" + str(build), "-L" + str(LIB), "-Wl,-rpath-link," + str(g4),
                "-lorange", "-lgeocel", "-lcorecel", "-ldl"])


def probe(build, n, lib):
    labels = bytes((2*x + 3*y + z + x//4 + (y*z)//13) % 5
                   for x in range(n) for y in range(n) for z in range(n))
    path = write_geometry(build / ("synthetic-" + str(n) + ".json"), labels, n)
    run(build, [build / "probe", path, str(n), lib / NAME],
        paths=(lib, LIB, LAB / "install" / "geant4" / "lib"))


def verify(build, lib):
    record = json.loads((build / "build.json").read_text())
    require(sha(lib / NAME) == record["library"] and record["base"] == old_libraries(),
            "library mismatch")
    for n in (50, 100):
        probe(build, n, lib)
    return record


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("step", choices=("build", "test", "install", "check"))
    ap.add_argument("--tag", default="v1")
    args = ap.parse_args()
    build = build_root(args.tag)
    if args.step == "build":
        build_library(build)
        return
    if args.step == "check":
        record = json.loads((OUT / "rect.json").read_text())
        require(record["probe"] == sha(HERE / "probe.cc") and
                record["writer"] == sha(HERE / "rect_input.py"), "different test or geometry writer")
        verify(build, OUT)
        return
    build_probe(build)
    record = verify(build, build)
    if args.step == "install":
        record.update(probe=sha(HERE / "probe.cc"), writer=sha(HERE / "rect_input.py"))
        OUT.mkdir(exist_ok=False)
        shutil.copyfile(build / NAME, OUT / NAME)
        (OUT / "rect.json").write_text(json.dumps(record, sort_keys=True, indent=2) + "\n")
        verify(build, OUT)
        print("Installed geometry library", OUT)


if __name__ == "__main__":
    main()
