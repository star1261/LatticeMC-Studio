"""Exploratory spatial noise decomposition for the matched synthetic fixtures.

D_i is an entire trial-minus-reference dose field from independent seed i.
The noise energy in the mean difference is estimated by sum Var(D_i) / n.
Subtracting that estimate from the squared norm of the observed mean gives
the cross-seed product sum_{i != j} <D_i,D_j> / [n(n-1)]. This quantity
estimates the squared norm of a reproducible difference. It may be negative.
No independence assumption is made between voxels. These diagnostics never
change the acceptance decision or estimate a clinical error tolerance.
"""
from __future__ import annotations

import csv
import math

import numpy as np

from accuracy_report import ARM, LABEL, PAIRS, SCENE, measure, run, st


def moments(pairs, shape):
    """Online Welford update using paired fields, one independent unit per seed."""
    avg = np.zeros(shape, dtype="f8")
    ref = np.zeros_like(avg)
    m2 = np.zeros_like(avg)
    n = 0
    for n, (base, candidate) in enumerate(pairs, 1):
        st.check(all(v.shape == tuple(shape) and np.isfinite(v).all() and np.min(v) >= 0
                     for v in (base, candidate)), "剂量场的尺寸或数值无效。")
        diff = np.subtract(candidate, base, dtype="f8")
        ref += (base-ref)/n
        step = diff-avg
        avg += step/n
        m2 += step*(diff-avg)
    st.check(n >= 3, "空间波动分解至少需要三组独立的配对种子。")
    return dict(n=n, reference=ref, mean=avg, variance=m2/(n*(n-1)))


def summarize_field(stats, index, floor):
    """Equal-volume cells within one scene. Normalize by region RMS, never per cell."""
    reference = stats["reference"][index]
    st.check(reference.size > 0, "待比较区域没有体素。")
    base = float(np.mean(np.square(reference)))
    observed = float(np.mean(np.square(stats["mean"][index])))
    noise = float(np.mean(stats["variance"][index]))
    st.check(np.isfinite([base, observed, noise]).all() and noise >= 0, "空间波动估计数值异常。")
    resolved = math.sqrt(base) > floor
    return dict(cells=reference.size, seeds=stats["n"], reference_ms=base,
                observed_ms=observed, noise_ms=noise, excess_ms=observed-noise,
                observed_pct=100*math.sqrt(observed/base) if resolved else None,
                noise_pct=100*math.sqrt(noise/base) if resolved else None,
                excess_pct2=10000*(observed-noise)/base if resolved else None)


def sample_areas(case, scene):
    grid, region, g = measure.geometry(None, case)
    info = st.read(case / "case.json")
    locations = measure.slots(info["points"], grid, region, g)
    areas = {"全域": np.s_[:], LABEL["gtv"]: region}
    for group, name in ((0, "core"), (3, "midpoint")):
        mask = np.zeros(grid.shape, dtype=bool)
        for meta, ids in locations:
            if meta["kind"] == group:
                mask[ids] = True
        areas[LABEL[name]] = mask
    if scene == "layers":
        # Union of exactly the same two-sided slabs used by the primary report.
        mask = np.zeros(grid.shape, dtype=bool)
        for edge in run.EDGES:
            boundary = int((edge + 150)/2.5)
            mask[boundary-1:boundary+1, 44:76, 44:76] = True
        areas["全部界面两侧"] = mask
        areas["界面空气侧"] = mask & (grid == 0)
    return areas


def read_fields(root, rows, shape, ref, arm):
    for row in rows:
        fields = []
        for method in (ref, arm):
            device = "cpu" if method == "cpu" else "gpu"
            job = row["jobs"]["standard" if method == "cpu" else method]["job"]
            path = root / "results" / job / (device+".f32")
            st.check(not path.is_symlink() and path.is_file() and
                     path.stat().st_size == math.prod(shape)*4 and
                     st.sha(path) == row["arms"][method]["dose_sha256"],
                     "体素剂量文件和已验证的统计记录不一致。")
            fields.append(np.memmap(path, mode="r", shape=tuple(shape), dtype="<f4"))
        yield fields


def slab_diagnostics(scenario, arm):
    """Retain all 12 interface comparisons with no local acceptance rule."""
    metrics = scenario["comparisons"][arm+"_vs_cpu"]["metrics"]
    layers = ["水", "空气", "低密度肺", "水", "软组织", "骨", "水"]
    result = []
    for i, edge in enumerate(run.EDGES):
        for side, label in (("左", layers[i]), ("右", layers[i+1])):
            name = f"界面 {edge:g} mm {side}"
            m = metrics[name]
            paired = [row["arms"][arm]["values"][name] - row["arms"]["cpu"]["values"][name]
                      for row in scenario["rows"]]
            result.append(dict(name=name, material=label, arm=ARM[arm], pct=m["pct"],
                               ci=m["ci95_pct"], positive=sum(x > 0 for x in paired),
                               negative=sum(x < 0 for x in paired), n=len(paired)))
    return result


def evaluate(roots, reports):
    result = {}
    for scene in reports[1]["scenes"]:
        areas = sample_areas(roots[1] / "cases" / ("ct"+scene), scene)
        result[scene] = dict(spatial=[], interfaces=[])
        for ref, arm in PAIRS:
            groups = []
            for root, study in zip(roots, reports, strict=True):
                scenario = study["scenes"][scene]
                shape = scenario["geometry"]["shape"]
                stats = moments(read_fields(root, scenario["rows"], shape, ref, arm), shape)
                groups.append({key: summarize_field(stats, mask, study["protocol"]["reference_floor"])
                               for key, mask in areas.items()})
                del stats
            for key in areas:
                result[scene]["spatial"].append(dict(reference=ARM[ref], arm=ARM[arm], region=key,
                    first=groups[0][key], final=groups[1][key]))
            if ref == "cpu" and scene == "layers":
                result[scene]["interfaces"] += slab_diagnostics(reports[1]["scenes"][scene], arm)
    return result


def save(data, output):
    with (output / "spatial.csv").open("x", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["体模", "试验端", "参考端", "区域", "组别", "体素数", "种子数", "参考均方",
                         "观察差均方", "估计噪声均方", "校正后均方估计", "相对均方根差%",
                         "相对噪声均方根%", "相对校正均方估计%²"])
        for scene, item in data.items():
            for row in item["spatial"]:
                for name, key in (("首轮", "first"), ("复核", "final")):
                    writer.writerow([SCENE[scene], row["arm"], row["reference"], row["region"], name,
                                     *(row[key][k] for k in ("cells", "seeds", "reference_ms", "observed_ms",
                                       "noise_ms", "excess_ms", "observed_pct", "noise_pct", "excess_pct2"))])
    if "layers" in data:
        with (output / "interfaces.csv").open("x", encoding="utf-8-sig", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["试验端", "界面位置", "材料", "相对差%", "95%下限%", "95%上限%",
                             "偏高种子数", "偏低种子数", "总种子数"])
            for row in data["layers"]["interfaces"]:
                writer.writerow([row["arm"], row["name"], row["material"], row["pct"],
                    *(row["ci"] or [None, None]), row["positive"], row["negative"], row["n"]])
