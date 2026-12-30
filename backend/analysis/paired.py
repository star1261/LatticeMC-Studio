"""Block estimates for matched irradiations. The sampling unit is 50 packets.

Each mean is first normalized by the actual number of generated primaries.
For a ratio, keep the covariance of numerator and denominator. For matched
runs the per-block differences also retain covariance between engines. No
voxel, scoring location, or ray is counted as an independent patient.
"""
from __future__ import annotations

import math
import numpy as np

from settings import check, columns, DOSE_FACTOR

SIZE = 50
MASK = (1 << 64) - 1
INITIAL = 14695981039346656037
PRIME = 1099511628211


def read_packets(folder, entry):
    """Recreate the C++ digest in order, including each checkpoint prefix."""
    f = folder / "packet-hashes.csv"
    rows = columns(f)
    count = entry["packets"]
    check(len(rows) == count == entry["blocks"] * SIZE, "光子包的记录数有误。")
    value = INITIAL
    prefixes = {}
    hashes = []
    for index, r in enumerate(rows, 1):
        part = int(r["source_hash"])
        check(int(r["packet"]) == index and 0 < part <= MASK, "入射光子包次序或摘要有误。")
        value = ((value ^ part) * PRIME) & MASK
        hashes.append(part)
        if index % SIZE == 0:
            prefixes[index // SIZE] = value
    check(str(value) == entry["source_hash"], "入射光子包不能复现输运记录。")
    if entry["met"] is not None:
        for point in columns(folder / "precision.csv"):
            check(prefixes.get(int(point["blocks"])) == int(point["source_hash"]),
                  "停止检查点与光子包不匹配。")
    return hashes


def verify_sources(root, devices):
    hashes = {arm: read_packets(root / arm, entry) for arm, entry in devices.items()}
    if len(hashes) != 2:
        return 0
    c, g = hashes["cpu"], hashes["gpu"]
    n = min(len(c), len(g))
    check(c[:n] == g[:n], "两端按顺序生成的入射光子包不一致。")
    return n


def _values(x):
    a = np.array(x, dtype=np.float64)
    check(a.ndim == 1 and len(a) >= 2 and np.isfinite(a).all() and (a >= 0).all(),
          "逐批读数应为非负有限值，且至少有两批。")
    return a


def _se(v):
    return float(np.std(v, ddof=1) / math.sqrt(len(v)))


def estimate(x, y=None):
    """Return a JSON record and centered per-block influence values."""
    a = _values(x)
    d = _values(y) if y is not None else None
    check(d is None or d.shape == a.shape, "剂量比的分子与分母批数不同。")
    if d is not None and d.mean() <= 0:
        return dict(n=len(a), mean=None, se=None, rse=None), None
    mean = float(a.mean() if d is None else a.mean() / d.mean())
    influence = a - mean if d is None else (a - mean * d) / d.mean()
    se = _se(influence)
    return dict(n=len(a), mean=mean, se=se, rse=se / mean if mean > 0 else None), influence


def contrast(values, matched):
    """GPU minus CPU, a signed difference and a relative difference in %.

    se has dose units (or is unitless for a ratio). pct_se is in percentage
    points, via the first order delta method. Without full input pairing
    only descriptive differences are computed.
    """
    if set(values) != {"cpu", "gpu"}:
        return None
    (c, u), (g, v) = values["cpu"], values["gpu"]
    a, b = c["mean"], g["mean"]
    if a is None or b is None:
        return None
    row = dict(delta=b-a, se=None, pct=100*(b/a-1) if a > 0 else None, pct_se=None)
    if matched:
        check(c["n"] == g["n"], "配对标准误需要相同的批数。")
        row["se"] = _se(v-u)
        if a > 0:
            row["pct_se"] = 100 * _se(v - (b/a)*u) / a
    return row


def summary(series, matched, denominators=None, keep_blocks=True):
    values = {arm: estimate(x, denominators[arm] if denominators else None)
              for arm, x in series.items()}
    out = {arm: item for arm, (item, influence) in values.items()}
    if keep_blocks and denominators is None:
        for arm in values:
            out[arm]["blocks"] = np.asarray(series[arm]).tolist()
    out["difference"] = contrast(values, matched)
    return out


def summarize(entries, records, energies, pair_count):
    """Doses in µGy per million incident photons for each full block."""
    arms = list(entries)
    check(set(energies) == set(arms) and set(arms) <= {"cpu","gpu"} and arms,
          "统计输入缺少计算引擎。")
    matched = len(arms) == 2 and all(pair_count == entries[k]["packets"] for k in arms)
    factors = {}
    for key in arms:
        row = entries[key]
        n = row["blocks"]
        check(np.shape(energies[key]) == (n, len(records)) and n >= 2 and
              np.isfinite(energies[key]).all() and np.min(energies[key]) >= -1.e-9 and
              row["photons"] > 0 and row["photons"] % n == 0, "批次计数或沉积量无效。")
        factors[key] = DOSE_FACTOR * .001 / (row["photons"] // n)
    masses = np.array([r["grams"] for r in records])
    check((masses > 0).all(), "取样质量无效。")
    regions = []
    for kind in range(4):
        mask = np.array([s["kind"] == kind for s in records])
        if not mask.any() and kind == 3:
            regions.append(None)
            continue
        check(mask.any(), "统计区域为空。")
        mass = float(masses[mask].sum())
        # Neighbor midpoint balls are samples, not a union of occupied voxels.
        regions.append({a: np.maximum(energies[a][:, mask].sum(axis=1), 0.) * factors[a] / mass
                        for a in arms})
    locations = []
    for j, meta in enumerate(records):
        vals = {a: np.maximum(energies[a][:,j], 0.) * factors[a] / masses[j] for a in arms}
        locations.append(summary(vals, matched, keep_blocks=False)["difference"])
    gtv = None
    if any(t["gtv"] is not None for t in entries.values()):
        v = {a: entries[a]["gtv"] for a in entries}
        check(all(t and len(t["blocks_mev"]) == entries[a]["blocks"] and t["grams"] > 0
                  for a, t in v.items()), "靶区逐批数据不完整。")
        gtv = summary({a: np.asarray(t["blocks_mev"])*factors[a]/t["grams"] for a, t in v.items()}, matched)
    return dict(method="paired-block-delta-1", block_packets=SIZE, paired=matched,
                common_packets=pair_count, gtv=gtv,
                regions=[summary(group, matched) if group else None for group in regions],
                core_mid_ratio=summary(regions[0], matched, regions[3]) if regions[3] else None), locations
