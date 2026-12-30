"""Replay native CT evidence and require matched Woodcock and hybrid scores.

The two synthetic archives may be in different directories. No simulation
is launched. Compare one scoring block at a time, without loading a complete
multi-GB dose history in RAM.
"""
import argparse
import io
import json
from pathlib import Path
import zipfile

import numpy as np

import large_compare as lc

st, sj, check = lc.st, lc.sj, lc.check
SAME_FILES = ("centers.txt", "ct-geometry.json", "dose-grid.json", "incident.csv",
              "packet-hashes.csv", "photon-sequence.csv", "spectrum.csv",
              "gamma-nodes.csv", "compton-actions.csv", "conversion-actions.csv")


def compare_grids(ref, cand):
    check(ref.shape == cand.shape and ref.ndim == 3, "Grid shape mismatch")
    outside, peak, total = 0, 0., 0.
    for left, right in zip(ref, cand, strict=True):
        for x, y in zip(left, right, strict=True):
            delta = np.abs(x - y)
            check(np.isfinite(delta).all(), "Nonfinite voxel")
            outside += int(np.count_nonzero(delta > 1e-14 + 2e-12 * np.abs(x)))
            peak = max(peak, float(delta.max()))
            total += float(delta.sum())
    check(outside == 0, f"{outside} block voxel energies outside fixed-stream tolerance")
    return dict(max_abs_MeV=peak, sum_abs_MeV=total, checked_voxels=int(ref.size),
                outside_fixed_tolerance=outside, atol_MeV=1e-14, rtol=2e-12)


def actions(z, name, fields):
    return [tuple(row[k] for k in fields) for row in sj.rows(z, name)]


def match_seed(left, right, seed):
    for name in SAME_FILES:
        check(left.read(name) == right.read(name), f"Different {name} at seed {seed}")
    # Step counts and occupancy change by design. The real reactions must not.
    for name, fields in (("dispatch.csv", ("action", "submitted", "processed")),
                         ("gamma-actions.csv", ("medium", "phot", "compt", "conv", "rayl"))):
        check(actions(left, name, fields) == actions(right, name, fields),
              f"Different {name} reactions at seed {seed}")
    old, new = [z.read("run.log").decode(errors="replace") for z in (left, right)]
    f = lc.measure.hybrid_counts(new)
    line = lc.measure.line_values
    w = line(old, "flight_mode=")
    check(w["flight_mode"] == "woodcock" and
          [int(w[k]) for k in ("wood_real", "wood_exit", "wood_null")] ==
          [f["real"], f["exits"], f["nulls"]], f"Different Woodcock counts at seed {seed}")
    steps = [int(line(log, "bulk_steps=")["bulk_steps"]) for log in (old, new)]
    check(steps[0] - steps[1] == f["same_steps"], f"Unexplained step count at seed {seed}")
    gamma = [line(log, "gamma_port_steps=") for log in (old, new)]
    check(gamma[0]["gamma_port_choices"] == gamma[1]["gamma_port_choices"] and
          int(gamma[0]["gamma_port_steps"]) - int(gamma[1]["gamma_port_steps"]) == f["same_steps"],
          f"Different photon choices at seed {seed}")


def strict_woodcock(old, new, ref, cand):
    a, _, g = ref
    b, _, h = cand
    check(a["seeds"] == b["seeds"] and a["reactions"] == b["reactions"] and
          all(a["totals"][k] == b["totals"][k] for k in
              ("hits", "secondaries", "wood_real", "wood_null", "wood_exit")),
          "Unmatched Woodcock run")
    entries = [st.read(d/"gpu"/sj.LEDGER)["entries"] for d in (old, new)]
    with zipfile.ZipFile(old/"gpu"/sj.PROOF) as z, zipfile.ZipFile(new/"gpu"/sj.PROOF) as w:
        for i, (seed, r, s) in enumerate(zip(a["seeds"], *entries, strict=True)):
            check(r["hits"] == s["hits"], f"Different number of hits at seed {seed}")
            name = f"{i:06d}.zip"
            with zipfile.ZipFile(io.BytesIO(z.read(name))) as left, \
                    zipfile.ZipFile(io.BytesIO(w.read(name))) as right:
                match_seed(left, right, seed)
    stats = compare_grids(g, h)
    hashes = [st.sha(d/"gpu.f32") for d in (old, new)]
    check(hashes[0] == hashes[1], "Changed final float32 dose")
    return dict(**stats, matched_seeds=len(a["seeds"]), identical_files_per_seed=SAME_FILES,
                matched_reaction_counts=True, matched_hits=True, final_f32_sha256=hashes[0])


def replay(reference, candidate, packets, wood, controls):
    hybrid = lc.trial(candidate, "fast-hybrid", packets)
    folder = lc.path(candidate, "fast-hybrid", packets)
    info = hybrid[0]
    results = dict(candidate=info, comparisons={})
    for name in (wood, *controls):
        ref = lc.trial(reference, name, packets)
        result = lc.compare(ref, hybrid)
        if name == wood:
            result["strict"] = strict_woodcock(lc.path(reference, name, packets), folder, ref, hybrid)
        results["comparisons"][name] = dict(reference_run=ref[0], **result)
        print(name, result["transport_speedup"], result.get("primary", {}).get("status"), flush=True)
        del ref
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("candidate", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--packets", type=int, default=9800, choices=(200, 9800))
    p.add_argument("--wood", default="major", choices=("major", "fast-major"))
    p.add_argument("--controls", nargs="*", default=["cpu", "combined", "walk"],
                   choices=("cpu", "combined", "walk", "fast", "fast-walk"))
    args = p.parse_args()
    check(len(set(args.controls)) == len(args.controls), "Duplicate control")
    check(not args.output.exists(), "Choose a new output file")
    summary = replay(args.reference.resolve(), args.candidate.resolve(), args.packets,
                     args.wood, args.controls)
    with args.output.open("x", encoding="utf8", newline="\n") as f:
        json.dump(summary, f, indent=2, allow_nan=False, ensure_ascii=False)
        f.write("\n")
