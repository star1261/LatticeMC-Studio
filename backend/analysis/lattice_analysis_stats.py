"""Re-select extrema under a common segment bootstrap, keeping pair dependence."""
from __future__ import annotations

from collections import defaultdict

import numpy as np

import study_profiles
from settings import check


class Draws:
    """Use the same seed multiplicities for all profiles and both engines.

    A 100 packet launch contributes ONE replicate even when it stores two
    50-packet arrays. Resample segment energy totals, including any longer
    final segment, and divide by the resampled number of blocks. All blocks
    contain the same number of actual incident photons.
    """
    def __init__(self, size, count, seed, parts=None):
        check(type(size) is int and size >= 2, "至少需要两段独立种子。")
        check(type(count) is int and count > 0 and type(seed) is int and seed >= 0,
              "重抽样参数无效。")
        self.size, self.count, self.seed = size, count, seed
        self.blocks = np.asarray(parts if parts is not None else [1]*size, dtype=np.int64)
        check(self.blocks.shape == (size,) and self.blocks.min() > 0, "每段应含完整的计分块。")
        self.cache = (self._next(self._random(), count) if size*count <= 2_000_000 else None)

    def _random(self):
        return np.random.Generator(np.random.PCG64(self.seed))

    def _next(self, rng, rows):
        n = self.size
        counts = rng.multinomial(n, np.full(n, 1./n), size=rows)
        return counts/(counts @ self.blocks)[:, None]

    def means(self, seeds, scratch=0):
        """Do not allocate a draws × seeds × samples cube."""
        check(seeds.ndim == 2 and len(seeds) == self.size, "独立种子数量不匹配。")
        rng = self._random()
        step = max(1, min(512, 1_000_000//max(self.size, seeds.shape[1], scratch)))
        for i in range(0, self.count, step):
            stop = min(i+step, self.count)
            w = self.cache[i:stop] if self.cache is not None else self._next(rng, stop-i)
            yield np.einsum("ij,jk->ik", w, seeds, optimize=False)


def interval(values):
    """Do not silently drop resamples with a zero denominator."""
    if values is None or not np.isfinite(values).all():
        return None
    return np.quantile(values, [.025, .975]).tolist()


def reselect(profiles, stencil, valley_idx, draws, interpolate=None):
    _, _, _, s, left, gap, right = stencil
    # study_profiles.sample resolves ties at the nearest point to the
    # geometric midpoint, then lower distance from the first core.
    gap = gap[np.argsort(np.abs(gap-len(s)//2), kind="stable")]
    results = []
    for dose in draws.means(profiles, scratch=stencil[0].size):
        if interpolate is not None:
            dose = interpolate(dose)
        peak = (dose[:, left].max(axis=1)+dose[:, right].max(axis=1))*.5
        idx = gap[dose[:, gap].argmin(axis=1)]
        low = dose[np.arange(len(dose)), idx]
        ratio = np.divide(peak, low, out=np.full_like(low, np.nan), where=low > 0)
        results.append(np.column_stack((peak, low, ratio, idx, dose[:, len(s)//2])))
    peak, low, ratio, idx, middle = np.vstack(results).T
    idx = idx.astype(np.intp)
    offset = s[idx]-s[len(s)//2]
    hist = np.bincount(idx, minlength=len(s))
    report = dict(peak_mean=interval(peak), valley=interval(low), pvdr=interval(ratio),
                  mid=interval(middle), valley_offset_mm=interval(offset),
                  valley_repeat=float(hist[valley_idx]/draws.count),
                  valley_histogram=hist.tolist(), zero_valleys=int((low <= 0).sum()))
    return report, ratio.copy()


def _low_width(curve, step, a, b, i):
    """Width of the connected half-prominence dip between the two peaks."""
    threshold = .5*(min(curve[a], curve[b])+curve[i])
    if curve[i] >= threshold:
        return None
    def edge(direction):
        k = i
        while curve[k+direction] < threshold:
            k += direction
        return (k+direction*(threshold-curve[k])/(curve[k+direction]-curve[k]))*step
    return float(edge(1)-edge(-1))


def _mid_sphere(archive, line):
    row = archive.record["locations"][line.info["mid_site"]]
    stats = row.get("stats") or {}
    return stats.get(archive.arm, {}).get("mean") if row["state"] == "full" else None


def arm_profile(archive, line, draws=None):
    """Extract a reproducible profile and keep unsupported states explicit."""
    info, path = line.info, line.stencil
    # F32 dose is the archived value. The segment replicates are built from
    # F64 energy deposition. Coordinates used here are relative to the CT centre.
    base = study_profiles.sample(info, path, archive.dose, np.zeros(3))
    values = dict(status=base["reason"] or "ok", dose=base["dose"],
                  mid=base.get("mid", {}).get("dose"), mid_sphere=_mid_sphere(archive, line),
                  pvdr=base["pvdr"], intervals=None, uncertainty=base["reason"] or archive.why)
    if "valley" not in base:
        return values, None
    a, b, v = [base[k]["index"] for k in ("peak_a", "peak_b", "valley")]
    valley = base["valley"]
    values.update(peak_mean=base["peak_mean"], peak_indices=[a, b], valley=valley["dose"],
                  valley_index=v, valley_mm=valley["s_mm"],
                  valley_rel_mm=valley["lps_mm"],
                  valley_offset_mm=valley["s_mm"]-info["length_mm"]*.5,
                  dip_width_mm=_low_width(base["dose"], info["step_mm"], a, b, v))
    if values["pvdr"] is None or draws is None:
        return values, None
    samples, why = archive.seed_voxels(path)
    values["uncertainty"] = why
    if samples is None:
        return values, None
    voxels, interpolate = samples
    values["intervals"], boot = reselect(voxels, path, v, draws, interpolate)
    if values["intervals"]["pvdr"] is None:
        values["uncertainty"] = "zero_resample"
    return values, boot


def _delta(gpu, cpu, draws):
    if gpu is None or cpu is None or cpu <= 0:
        return None
    bounds = None
    if set(draws) == {"gpu", "cpu"} and all(v is not None for v in draws.values()):
        g, c = draws["gpu"], draws["cpu"]
        if np.isfinite(g).all() and np.isfinite(c).all() and np.all(c > 0):
            bounds = interval(100*(g/c-1.))
    return dict(pct=100*(gpu/cpu-1.), interval_pct=bounds)


def _summary(samples):
    if not samples:
        return None
    q1, median, q3 = np.quantile(samples, [.25, .5, .75])
    return dict(count=len(samples), median=float(median), q25=float(q1), q75=float(q3))


def _group(group, arms):
    """Equal weight per recorded edge; no resampling of correlated edges."""
    rows = [p for p, _ in group]
    first = rows[0]
    result = dict(owner=first["owner"], direction=first["direction"],
                  count=len(rows), arms={})
    eligible = {}
    for arm in arms:
        valid = [(p, d) for p, d in group if p["arms"][arm]["pvdr"] is not None]
        eligible[arm] = {p["mid_site"] for p, _ in valid}
        keys = ("pvdr", "valley", "peak_mean", "mid", "mid_sphere", "dip_width_mm")
        stats = {}
        for k in keys:
            source = rows if k == "mid_sphere" else [p for p, _ in valid]
            values = [p["arms"][arm].get(k) for p in source]
            stats[k] = _summary([v for v in values if v is not None])
        unstable = [p["arms"][arm]["intervals"]["valley_repeat"]
                    for p, _ in valid if p["arms"][arm]["intervals"] is not None]
        stats.update(assessed=len(unstable), below_half=sum(x < .5 for x in unstable))
        result["arms"][arm] = stats
    medians = {}
    for arm in arms:
        resamples = [d[arm] for p, d in group if p["mid_site"] in eligible[arm]]
        if resamples and all(v is not None and np.isfinite(v).all() for v in resamples):
            medians[arm] = np.median(np.stack(resamples), axis=0)
        result["arms"][arm]["median_interval"] = interval(medians.get(arm))
    if set(arms) == {"cpu", "gpu"}:
        common = eligible["gpu"] & eligible["cpu"]
        if common and eligible["gpu"] == eligible["cpu"]:
            result["difference"] = _delta(result["arms"]["gpu"]["pvdr"]["median"],
                                          result["arms"]["cpu"]["pvdr"]["median"], medians)
    return result


def _volumes(archive):
    volumes = []
    for r in archive.record["locations"]:
        if r["role"] not in ("target_union", "GTV"):
            continue
        v = r.get("volume", {}).get(archive.arm, {})
        dvh = v.get("dvh")
        item = dict(role=r["role"], owner=r.get("owner"), state=r["state"],
                    coverage=r.get("coverage"), d10=None, d90=None, vdr=None)
        if dvh is not None:
            check(len(dvh) == 101 and np.isfinite(dvh).all() and
                  min(dvh) >= 0 and np.all(np.diff(dvh) <= 0), "归档 DVH 无效。")
            item.update(d10=dvh[10], d90=dvh[90])
            if dvh[90] > 0 and r["state"] == "full":
                item["vdr"] = dvh[10]/dvh[90]
        volumes.append(item)
    return volumes


def _core_groups(archives):
    """Per-target spread describes different balls. It is not sampling error."""
    output = []
    for archive in archives:
        grouped = defaultdict(list)
        for row in archive.record["locations"]:
            if row["role"] == "site" and row["kind"] == "core":
                stats = (row.get("stats") or {}).get(archive.arm, {})
                grouped[row["owner"]].append(dict(ball=row["a"], state=row["state"],
                                                   mean=stats.get("mean"), rse=stats.get("rse")))
        for owner, cores in sorted(grouped.items()):
            full = [c for c in cores if c["state"] == "full" and c["mean"] is not None]
            values = [c["mean"] for c in full]
            item = dict(owner=owner, arm=archive.arm, cores=cores, full=len(full),
                        cv_pct=None, coolest=None, hottest=None)
            if full:
                item.update(coolest=min(full, key=lambda c: c["mean"])["ball"],
                            hottest=max(full, key=lambda c: c["mean"])["ball"])
                if len(full) > 1 and np.mean(values) > 0:
                    item["cv_pct"] = float(100*np.std(values)/np.mean(values))
            output.append(item)
    return output


def _directional_ratios(groups, arms, pairs):
    """Only compare complete and identical midpoint sphere definitions."""
    table = {(g["owner"], g["direction"]): g for g in groups}
    result = []
    for owner in sorted({p["owner"] for p in pairs}):
        for axis in ("X", "Z"):
            if (owner, axis) not in table or (owner, "Y") not in table:
                continue
            relevant = [p for p in pairs if p["owner"] == owner and p["direction"] in (axis, "Y")]
            if len({p["mid_radius_mm"] for p in relevant}) != 1:
                continue
            row = dict(owner=owner, ratio=axis+"/Y", radius_mm=relevant[0]["mid_radius_mm"],
                       arms={})
            for arm in arms:
                x, y = [table[owner, a] for a in (axis, "Y")]
                num, den = [g["arms"][arm]["mid_sphere"] for g in (x, y)]
                if (num and den and num["count"] == x["count"] and den["count"] == y["count"]
                        and den["median"] > 0):
                    row["arms"][arm] = num["median"]/den["median"]
            if row["arms"]:
                result.append(row)
    return result


def evaluate(archives, repeats=3000, seed=20261226):
    check(1 <= len(archives) <= 2, "需要一个计算端或一组配对。")
    if len(archives) == 2:
        archives[0].check_pair(archives[1])
    check(type(repeats) is int and (repeats == 0 or 100 <= repeats <= 10000)
          and type(seed) is int and 0 <= seed < 2**64, "重复次数应为 0 或 100–10000，种子应为非负整数。")
    first = archives[0]
    draws = None
    if repeats and any(p.info["state"] == "full" for p in first.paths):
        for archive in archives:
            archive.enable_resampling()
        if any(a.why is None for a in archives):
            draws = Draws(len(first.parts), repeats, seed, first.parts)
    buckets = defaultdict(list)
    pairs = []
    arms = [a.arm for a in archives]
    for line in first.paths:
        row = dict(**line.info, arms={})
        boots = {}
        for archive in archives:
            row["arms"][archive.arm], boots[archive.arm] = arm_profile(archive, line, draws)
        if len(archives) == 2:
            row["difference"] = _delta(row["arms"]["gpu"]["pvdr"],
                                       row["arms"]["cpu"]["pvdr"], boots)
        buckets[row["owner"], row["direction"]].append((row, boots))
        pairs.append(row)
    groups = [_group(items, arms) for _, items in sorted(buckets.items())]
    grid = first.record["grid"]
    applied = any(row["intervals"] for p in pairs for row in p["arms"].values())
    return dict(schema="lattice-analysis-1", arms=arms, doses="µGy / 10⁶ incident photons",
                shape=grid["shape"], spacing_mm=grid["spacing_mm"],
                ball_count=len(first.cfg["points"]),
                resampling=dict(method="resample segment totals and divide by drawn photon count; "
                                       "reselect both peaks and valley",
                                paired=len(archives) == 2, varying_counts=len(set(first.parts)) > 1,
                                requested=repeats, draws=repeats if applied else 0, seed=seed,
                                rng="PCG64/multinomial", numpy=np.__version__),
                sources={a.arm: a.provenance() for a in archives},
                volumes={a.arm: _volumes(a) for a in archives},
                direction_ratios=_directional_ratios(groups, arms, pairs),
                directions=groups, cores=_core_groups(archives), pairs=pairs)

