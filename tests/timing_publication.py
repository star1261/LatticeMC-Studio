"""Measure single-grid publication without launching a solver or touching the source.

Accept only the synthetic 33-site fixtures made by tests/gpu_grouped/fixture.py.
The scratch copy is produced from the saved checkpoints in a private temporary
directory. The original receipt is checked after timing and never updated.
"""
from __future__ import annotations

import argparse
from contextlib import ExitStack
import functools
import gc
import json
import os
from pathlib import Path
import platform
import re
import shutil
import sys
from tempfile import TemporaryDirectory
from time import perf_counter
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import display
import longjob
import records
import settings as st
import study_job
import study_profiles
import study_regions
from settings import check

CASE_SHA256 = "3a990277c17a1a670456810157ee09c67bf5a030ae3c1e04c306475b8ae9ee2e"


class Clock:
    """Inclusive per-call counters. Only the top-level spans can be added."""

    def __init__(self):
        self.data = {}
        self.stack = []

    def wrap(self, f, key):
        @functools.wraps(f)
        def timed(*args, **kwargs):
            self.stack.append(key)
            label = "/".join(self.stack)
            start = perf_counter()
            try:
                return f(*args, **kwargs)
            finally:
                elapsed = perf_counter() - start
                self.stack.pop()
                span = self.data.setdefault(label, dict(calls=0, seconds=0.))
                span["calls"] += 1
                span["seconds"] += elapsed

        return timed

    def instrument(self, stack):
        for mod, names in (
            (study_job, ("finish", "verify_checkpoint", "publish_arm", "replay",
                         "replay_blocks", "replay_proof", "validate_result")),
            (study_job, tuple(k for k in ("_checkpoint_status", "_assemble_blocks")
                              if hasattr(study_job, k))),
            (study_profiles, ("from_archive",)),
            (records, ("finalize", "digest_record", "verify")),
            (display, ("write_report",)),
        ):
            for name in names:
                stack.enter_context(patch.object(mod, name, self.wrap(getattr(mod, name), name)))
        for module in (study_job, records):
            hashed = self.wrap(module.sha, "sha_bulk")

            def sha(path, hashed=hashed, original=module.sha):
                if path.name == study_job.BLOCKS or (path.name == "gpu.f64" and
                                                      path.parent.parent.name == "chunks"):
                    return hashed(path)
                return original(path)

            stack.enter_context(patch.object(module, "sha", sha))


def history(fixture, source, mode):
    """Expose the original non-submission residual with its two distinct clocks."""
    wall = fixture / (mode + "-wall.txt")
    if not wall.is_file():
        return None
    head = st.read(source / longjob.HEAD)
    log = wall.read_text(encoding="utf8")
    updates = re.findall(r"^" + re.escape(mode) + r" segments (\d+) photons (\d+) seconds ([0-9.]+)$", log, re.M)
    n, photons, last = updates[-1]
    check(int(n) == len(head["seconds"]) and int(photons) == head["trend"][-1]["photons"],
          "Original timer and checkpoint disagree")
    published, verified = re.findall(r"^VERIFIED " + re.escape(mode) +
        r" through publication ([0-9.]+) including independent replay ([0-9.]+)$", log, re.M)[0]
    submit = sum(head["seconds"])
    return dict(submit_s=round(submit, 3), last_update_s=float(last),
                start_to_publish_s=float(published), start_to_verify_s=float(verified),
                before_final_update_outside_submissions_s=round(float(last)-submit, 3),
                post_update_to_publish_s=round(float(published)-float(last), 3))


def run(fixture, scratch, packets, mode):
    fixture = fixture.resolve(strict=True)
    scratch = scratch.resolve(strict=True)
    check(fixture != scratch and fixture not in scratch.parents, "Use scratch outside the fixture")
    marker = st.read(records.regular(fixture / "queue-phantom.json"))
    cases = records.folder(fixture, "cases", "cases")
    case = records.folder(cases, "ctsynthetic", "ctsynthetic")
    check(marker["config"]["case_id"] == "ctsynthetic" and marker["shape"] == [153, 153, 113] and
          marker["case_sha"] == CASE_SHA256 == st.sha(records.regular(case / "case.json")),
          "Not the synthetic benchmark")
    entry = st.read(records.regular(fixture / (mode + "-" + str(packets) + ".json")))
    source = records.folder(records.folder(fixture, "results", "results"), entry["job"])
    request = st.read(records.regular(source / "request.json"))
    check(request.get("case_id") == "ctsynthetic", "Require a synthetic benchmark request")
    cfg = st.validated(request, cases)
    check(len(cfg["points"]) == 33 and cfg["packets"] == packets
          and cfg["engine"] == "gpu" and not cfg["adaptive"] and cfg["save_grid"]
          and cfg["scoring"]["storage"] == "full" and st.ct_acceleration(cfg) == mode,
          "Require a fixed-count 33-site synthetic full-storage archive")
    original = records.regular(source / records.RECEIPT)
    receipt_sha = st.sha(original)
    receipt = st.read(original)
    check(receipt["id"] == source.name, "Invalid source receipt")
    context = study_regions.Context(cases, cfg)
    work, head = longjob._load(source, cfg)
    check(work is not None and head["trend"][-1]["packets"] == packets, "Incomplete fixture")
    length = records.regular(source / "gpu" / study_job.BLOCKS).stat().st_size
    check(shutil.disk_usage(scratch).free > length + 1_000_000_000, "Insufficient scratch space")
    timer = Clock()
    with TemporaryDirectory(prefix="timing-", dir=scratch) as tmp:
        root = Path(tmp) / source.name
        root.mkdir()
        for name in ("request.json", "version.json"):
            shutil.copyfile(records.regular(source / name), root / name)
        with ExitStack() as stack:
            timer.instrument(stack)
            t0 = perf_counter()
            summary = study_job.finish(root, cases, cfg, work, context)
            records.finalize(root, cases, summary, compact=True)
            through_publish = perf_counter()-t0
            actual = records.verify(root, cases)
            with_replay = perf_counter()-t0
        check(summary == actual, "Independent replay failed")
        copy = st.read(root / records.RECEIPT)
        check(copy == receipt and st.sha(original) == receipt_sha,
              "Published files differ from the original receipt")
        gc.collect()
    return dict(schema="publication-timing-v1", python=platform.python_version(), numpy=np.__version__,
                storage="full", engine=mode, packets=packets, bulk_bytes=length,
                study_job_sha256=st.sha(Path(study_job.__file__)),
                photons=summary["status"]["photons"], fixture_sha256=marker["case_sha"],
                receipt_sha256=receipt_sha, files=len(receipt["files"]),
                historical=history(fixture, source, mode), publication_s=through_publish,
                independent_replay_s=with_replay-through_publish, with_replay_s=with_replay,
                inclusive_s=timer.data)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("fixture", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--packets", type=int, choices=(200, 9800), required=True)
    cli.add_argument("--mode", choices=("fast-grouped", "fast-hybrid"), default="fast-grouped")
    args = cli.parse_args()
    check(not os.path.lexists(args.output), "Use a fresh output JSON file")
    result = run(args.fixture, args.output.parent, args.packets, args.mode)
    st.write(args.output, result)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
