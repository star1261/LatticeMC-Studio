"""Read-only post-hoc regions, expressed in patient LPS millimetres.

Custom selections are defined on whole dose cells. The user specifies
physical bounds and we select the dose cell centres inside the bounds.
Support, volume, mass and availability of batch data are separate facts.
"""
from __future__ import annotations

import math

import numpy as np

import paired
import structures
import study_job as job
import study_measure
import study_regions
from settings import check


def number(x, *, positive=False):
    return type(x) in (int, float) and math.isfinite(x) and abs(x) < 1e7 and (not positive or x > 0)


def vector(x, *, positive=False):
    return type(x) is list and len(x) == 3 and all(number(v, positive=positive) for v in x)


def validate(region):
    check(type(region) is dict and region.get("kind") in ("box", "sphere", "shell"),
          "请选择球、球壳或长方体。")
    kind = region["kind"]
    extra = {"box": {"size_mm"}, "sphere": {"radius_mm"}, "shell": {"radius_mm", "inner_mm"}}[kind]
    check(set(region) == {"kind", "center_mm"} | extra and vector(region["center_mm"]),
          "区域中心必须是患者 LPS 毫米坐标。")
    if kind == "box":
        check(vector(region["size_mm"], positive=True), "长方体的三个边长都要大于零。")
    else:
        check(number(region["radius_mm"], positive=True), "外半径必须大于零。")
        if kind == "shell":
            check(number(region["inner_mm"], positive=True) and region["inner_mm"] < region["radius_mm"],
                  "球壳内半径应大于零并小于外半径。")


def selection(axes, edges, center, region):
    """Return increasing xyz-flat indices and geometric coverage of the requested shape."""
    validate(region)
    origin = np.asarray(region["center_mm"], dtype="f8")-center
    box = region["kind"] == "box"
    half = np.array(region["size_mm"])*.5 if box else np.repeat(region["radius_mm"], 3)
    low, high = origin-half, origin+half
    left = np.array([edge[0] for edge in edges])
    right = np.array([edge[-1] for edge in edges])
    inner = region.get("inner_mm", 0.)
    full = bool(np.all(low >= left-1e-9) and np.all(high <= right+1e-9))
    if np.any(high <= left) or np.any(low >= right):
        return "unscored", np.empty(0, dtype=np.intp)
    slices = []
    for axis, lo, hi in zip(axes, low, high, strict=True):
        a = np.searchsorted(axis, lo-1e-10)
        b = np.searchsorted(axis, hi-1e-10 if box else hi+1e-10, side="left")
        if box and b <= a:
            return "no_centres", np.empty(0, dtype=np.intp)
        slices.append(np.arange(a, b, dtype=np.intp))
    if not box:
        # Match the exact core/shell convention used at simulation time.
        spec = dict(shape=[len(a) for a in axes], bounds_rel_mm=list(zip(left, right)))
        ids, state = study_regions.sphere_indices(spec, axes, origin, inner, half[0])
        return ("no_centres" if state == "unresolved" else state), ids
    ny, nz = len(axes[1]), len(axes[2])
    x, y, z = slices
    offsets = y[:, None]*nz + z
    ids = (x[:, None]*(ny*nz)+offsets.ravel()).ravel()
    return ("no_centres" if not len(ids) else "full" if full else "partial"), ids


def volumes(ids, edges):
    """Last cells may be smaller than the requested pitch. Unit is mL."""
    dx, dy, dz = (np.diff(e) for e in edges)
    out = dz[ids % len(dz)]*.001
    plane = ids//len(dz)
    out *= dy[plane % len(dy)]
    out *= dx[plane//len(dy)]
    return out


def dose_series(study, arm, ids, grams, mean):
    if not study.saved_count:
        return None
    idx = job.selected_indices(study, ids)
    if idx is None:
        return None
    blocks = study.record["status"]["blocks"]
    raw = job.array(study.root/arm/job.BLOCKS, (blocks, study.saved_count))
    series = np.array([row[idx].sum(dtype="f8") for row in raw])*study_measure.factor(study.cfg)/grams
    check(math.isclose(mean, float(series.mean()), rel_tol=1e-7, abs_tol=1e-43),
          "区域逐批读数不能还原最终剂量。")
    return series


def custom(study, arm, region):
    coverage, ids = selection(study.axes, study.edges, study.center, region)
    result = dict(state=coverage, cells=len(ids), volume_ml=None, grams=None, values=None,
                  reason=coverage, complete_blocks=False, blocks=None)
    if not len(ids):
        return result
    grams = study.grams[ids]
    ml = volumes(ids, study.edges)
    total = float(grams.sum())
    measured = structures.dose_stats(study.dose[arm].reshape(-1)[ids], grams, ml)
    measured["se"] = None
    result.update(grams=total, volume_ml=float(ml.sum()), values=measured)
    if coverage == "full":
        series = dose_series(study, arm, ids, total, measured["mean"])
        if series is None:
            result["reason"] = "missing_blocks" if study.saved_count else "compact"
        else:
            estimates = paired.estimate(series)[0]
            measured.update(se=estimates["se"], rse=estimates["rse"])
            result.update(reason=None, complete_blocks=True, blocks=len(series))
    return result


def preset(row, arm):
    """Use the original partial-cell overlap and its original batch statistic."""
    state = row["state"]
    values = None
    n = None
    if row.get("volume") and row["cells"]:
        actual = row["stats"][arm]
        values = dict(row["volume"][arm], mean=actual["mean"], se=actual["se"], rse=actual["rse"])
        n = actual["n"]
    return dict(state=state, cells=row["cells"], grams=row["grams"], volume_ml=row["volume_ml"],
                coverage=row.get("coverage"), values=values, reason=None if values else "unscored",
                complete_blocks=values is not None, blocks=n)


def compare(rows):
    """Report unpaired descriptive differences, never a made-up uncertainty of B−A."""
    if len(rows) != 2 or not all(r["state"] == "full" and r["values"] for r in rows):
        return None
    a, b = (r["values"] for r in rows)
    return {k: b[k]-a[k] for k in ("mean", "volume_mean", "d2", "d50", "d95", "d98")}
