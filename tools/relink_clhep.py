"""Offline CLHEP rebuild and private engine copy.

Copyright (c) 2026 LatticeMC Studio contributors.
See LICENSE (Studio/LICENSE when installed), section 4. Use, copying and
modification of this tool to exercise LGPL rights are expressly permitted.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import tarfile
import tempfile

LIB = "libG4clhep.so"
FLAGS = ("-W -Wall -pedantic -Wno-non-virtual-dtor -Wno-long-long -Wwrite-strings "
         "-Wpointer-arith -Woverloaded-virtual -Wno-variadic-macros -Wshadow -pipe "
         "-pthread -ftls-model=initial-exec -O3 -DNDEBUG -fno-trapping-math "
         "-ftree-vectorize -fno-math-errno").split()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(file):
    with file.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def build(source, out, jobs):
    """Use the upstream list, including its link order and intentional omissions."""
    source = source.resolve(strict=True)
    text = (source / "CMakeLists.txt").read_text("utf-8")
    block = re.search(r"set\(G4clhep_SOURCES\s+([^)]+)\)", text)
    check(block and 1 <= jobs <= 32, "Invalid source list or job count")
    units = block[1].split()
    check(len(set(units)) == len(units) and
          all(re.fullmatch(r"src/[A-Za-z0-9_]+\.cc", x) for x in units), "Bad compilation unit")
    cxx = os.environ.get("CXX", "c++")
    out.mkdir(mode=0o700)
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        def compile_unit(name):
            obj = Path(tmp) / (Path(name).name + ".o")
            subprocess.run([cxx, "-DCLHEP_EXPORT", "-DG4LIB_BUILD_DLL", "-DG4clhep_EXPORTS",
                            "-I" + str(source / "include"), *FLAGS, "-std=c++17", "-fPIC",
                            "-o", obj, "-c", source / name], check=True)
            return obj

        with ThreadPoolExecutor(max_workers=jobs) as pool:
            objects = list(pool.map(compile_unit, units))
        subprocess.run([cxx, "-fPIC", *FLAGS, "-shared", "-Wl,-soname," + LIB, "-o",
                        out / LIB, *objects], check=True)
    print(len(objects), "objects linked;", digest(out / LIB), out / LIB)


def private_copy(app, library, out):
    """Only original engine members and the explicitly chosen compatible ELF."""
    library = library.resolve(strict=True)
    catalog = json.loads((app / "Studio/engine_manifest.json").read_bytes())
    info = catalog["engine"]
    files = catalog["files"]
    archive = app / "Engine/engine.tar.gz"
    key = "lib/" + LIB
    check(info["root"] == "engine" and key in files and
          digest(archive) == info["sha256"], "Original engine or catalog mismatch")
    check(library.is_file() and library.name == LIB, "Expected a compatible " + LIB)
    with library.open("rb") as src:
        check(src.read(6) == b"\x7fELF\x02\x01", "Expected a Linux x86-64 shared object")
    out.mkdir(mode=0o700)
    seen = set()
    with tarfile.open(archive, mode="r|gz") as bundle:
        for item in bundle:
            name = item.name.removeprefix("engine/")
            parts = PurePosixPath(name)
            check(item.isfile() and item.name == "engine/" + name and
                  not parts.is_absolute() and parts.as_posix() == name and ".." not in parts.parts
                  and name in files and name not in seen, "Unexpected engine entry")
            seen.add(name)
            dest = out / name
            dest.parent.mkdir(exist_ok=True, parents=True)
            with bundle.extractfile(item) as src:
                if name == key:
                    check(hashlib.file_digest(src, "sha256").hexdigest() == files[key],
                          "Original CLHEP digest mismatch")
                    with library.open("rb") as lib, dest.open("xb") as dst:
                        shutil.copyfileobj(lib, dst)
                else:
                    with dest.open("xb") as dst:
                        shutil.copyfileobj(src, dst)
                    check(digest(dest) == files[name], "Engine member mismatch: " + name)
            dest.chmod(0o700 if name.startswith("bin/") else 0o600)
    check(seen == files.keys() and digest(out / key) == digest(library), "Incomplete copy")
    print("Private engine:", out, "\nCLHEP:", digest(out / key))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    cmds = parser.add_subparsers(dest="command", required=True)
    build_cmd = cmds.add_parser("build", help="Rebuild a CLHEP shared object")
    build_cmd.add_argument("source", type=Path)
    build_cmd.add_argument("out", type=Path)
    build_cmd.add_argument("-j", "--jobs", type=int, default=2)
    link_cmd = cmds.add_parser("stage", help="Combine existing engine objects with your CLHEP")
    link_cmd.add_argument("library", type=Path)
    link_cmd.add_argument("out", type=Path)
    args = parser.parse_args()
    check(os.name == "posix", "Use a Linux filesystem in WSL")
    os.umask(0o077)
    out = args.out.absolute()
    if args.command == "build":
        build(args.source, out, args.jobs)
    else:
        private_copy(Path(__file__).resolve().parents[1], args.library, out)


if __name__ == "__main__":
    main()
