"""Build and run small deterministic physics probes in disposable directories.

Run inside the same Linux environment as transport.py, with g++ and nvcc on PATH.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import tempfile

TESTS = Path(__file__).resolve().parent
SRC = TESTS.parent / "src"


def probe(name, gpu=False, extended=False):
    compiler = ["nvcc", "--fmad=false", "-arch=native"] if gpu else ["g++", "-ffp-contract=off"]
    if extended:
        compiler.append("-DSTUDIO_CT_EXTENDED_MEDIA")
    source = TESTS / (name + (".cu" if gpu else ".cc"))
    with tempfile.TemporaryDirectory(prefix="studio-" + name + "-") as temp:
        exe = Path(temp) / name
        print(f"Checking {name}", flush=True)
        subprocess.run([*compiler, "-std=c++17", "-O2", "-I", SRC, source, "-o", exe],
                       cwd=temp, check=True)
        work = Path(temp) / 'work'
        work.mkdir()
        subprocess.run([exe], cwd=work, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu-only", action="store_true", help="Skip the device source comparison")
    args = parser.parse_args()
    for case in ("score_grid", "dose_chord", "point_targets", "beam_source"):
        probe(case)
    for case in ("flight_cache", "hybrid_flight"):
        probe(case)
        probe(case, extended=True)
    if not args.cpu_only:
        probe("beam_device", gpu=True)
