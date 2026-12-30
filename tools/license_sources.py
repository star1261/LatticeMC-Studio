"""Reproduce the sixth offline input from the Geant4 11.4.3 source tree.

Run from the repository with python -B -m tools.license_sources GEANT4_ROOT OUT_DIR.
No downloads, installation files, generated build tree or user files are used.
"""
from __future__ import annotations
import argparse
from io import BytesIO
from pathlib import Path
import re
from zipfile import ZipFile, ZipInfo, ZIP_STORED
from .workspace import PACK, child, digest, read_json, require, validate_name

ARCHIVE = "Geant4-11.4.3-CLHEP-source.zip"
CLHEP = "source/externals/clhep/"
VDT = "source/global/management/include/"
FIXED = {"LICENSE", VDT+"G4Exp.hh", VDT+"G4Log.hh"}
CREDIT = "This product includes software developed by Members of the Geant4 Collaboration ( http://cern.ch/geant4 )."


def source_paths(root):
    folder = child(root, CLHEP.rstrip("/"))
    paths = set(FIXED)
    for item in folder.rglob("*"):
        relative = item.relative_to(root).as_posix()
        require(item.resolve() == item and not item.is_symlink(), "Redirected Geant4 source entry")
        if item.is_dir():
            continue
        name = relative.removeprefix(CLHEP)
        require(item.is_file() and (name in {"COPYING", "COPYING.LESSER", "History", "CMakeLists.txt"}
                or re.fullmatch(r"(?:src|include/CLHEP)/[\w/]+\.(?:cc|cdat|h|icc)", name, re.ASCII)),
                "Unexpected CLHEP input: " + name)
        validate_name(relative)
        paths.add(relative)
    require(len(paths - FIXED) == 187, "Expected the complete Geant4 11.4.3 CLHEP directory")
    return paths


def contents(root):
    data = BytesIO()
    with ZipFile(data, "w", ZIP_STORED) as bundle:
        for key in sorted(source_paths(root) | {"NOTICE.txt"}):
            info = ZipInfo(key, (2026, 12, 30, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            body = (CREDIT + "\n").encode("ascii") if key == "NOTICE.txt" else child(root, key).read_bytes()
            bundle.writestr(info, body)
    return data.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("geant4", type=Path)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    blob = contents(args.geant4.resolve(strict=True))
    row = read_json(PACK/"dependencies.lock.json")[ARCHIVE]
    require(len(blob) == row["bytes"] and digest(blob) == row["sha256"],
            "Use clean Geant4 11.4.3 sources with original LF line endings")
    dest = child(args.dest.resolve(strict=True), ARCHIVE)
    with dest.open("xb") as output:
        output.write(blob)
    print(row["sha256"], dest)


if __name__ == "__main__":
    main()
