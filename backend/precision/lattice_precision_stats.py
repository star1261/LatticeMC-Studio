"""Fixed-budget, retrospective precision diagnostics on reduced segment totals."""
from __future__ import annotations

import math
import re

import numpy as np

from lattice_analysis_stats import Draws
from lattice_precision_input import validate
from settings import check

POLICY = "lattice-precision-protocol-1"
METRICS = ("target", "core", "midpoint", "shell", "peak", "valley", "pvdr", "organ", "interface")
EXTREMA = ("peak_a", "peak_b", "peak", "valley", "pvdr")
ALIASES = {"inner":"shell", "outer":"shell", "peak_a":"peak", "peak_b":"peak"}


def _positive(value):
    return type(value) in (int, float) and math.isfinite(value) and value > 0


def check_protocol(p):
    limits = dict(draws=(100,10000), seed=(0,2**64-1), min_effective_segments=(2,10000),
                  min_positive_segments=(2,10000), stride_segments=(1,10000), stable_checks=(2,100),
                  max_segments=(2,10000), max_photons=(1,10**15))
    check(set(p) == set(limits)|{"schema","study","near_zero_dose","regions"} and
          p["schema"] == POLICY and isinstance(p["study"], str) and
          re.fullmatch("[A-Za-z0-9_-]{1,64}", p["study"]), "研究预设版本、名称或选项错误。")
    for key, (lo, hi) in limits.items():
        check(type(p[key]) is int and lo <= p[key] <= hi, "研究参数超出可用范围。"+key)
    check(_positive(p["near_zero_dose"]) and set(p["regions"]) == set(METRICS),
          "近零界限或区域清单错误。")
    for metric, spec in p["regions"].items():
        keys = {"agreement_pct","precision_pct"}
        if metric != "pvdr":
            keys |= {"agreement_abs","precision_abs"}
        check(set(spec)==keys and all(_positive(v) for v in spec.values()), "区域容差错误。"+metric)


def schedule(info, p):
    """Only segment lengths and predeclared limits determine the checkpoints."""
    parts = info["parts"]
    block = info["photons_per_block"]
    used = count = 0
    for n in parts[:p["max_segments"]]:
        if used + n*block > p["max_photons"]:
            break
        used += n*block
        count += 1
    sizes = list(range(p["min_effective_segments"], count, p["stride_segments"]))
    if count:
        sizes.append(count)
    checks = []
    for n in sizes:
        total = sum(parts[:n])
        effective = total**2/sum(v*v for v in parts[:n])
        checks.append(dict(segments=n, photons=total*block, effective=effective))
    return dict(checks=checks, used_segments=count, used_photons=used,
                available_segments=len(parts), available_photons=sum(parts)*block,
                capped=count < len(parts))


class Fields:
    """Vectorised interpolation and tied-extremum selection, for every draw."""
    def __init__(self, info, arrays):
        self.info, self.arrays = info, arrays
        self.grams = np.array([r["grams"] for r in info["regions"]])
        self.mass = arrays["mass"]
        self.lookup, self.weights = arrays["lookup"], arrays["weights"]
        self.rows = [dict(r) for r in info["regions"]]
        self.scale = info["scale"]
        self.windows = []
        self.valley_idx = {}
        lines = info["lines"]
        if not lines:
            return
        # Duplicate the first index as padding. Ties resolve to the first
        # occurrence in the pre-recorded nearest-centre/midpoint order.
        for key in ("left","right","gap"):
            width = max(len(line[key]) for line in lines)
            self.windows.append(np.array([[line["offset"]+i for i in
                line[key]+[line[key][0]]*(width-len(line[key]))] for line in lines]))
        for line in lines:
            start = len(self.rows)
            for metric in EXTREMA:
                self.rows.append(dict(id=line["id"]+":"+metric, metric=metric, role="line",
                                      owner=line["owner"], direction=line["direction"]))
            self.valley_idx[start+4] = start+3

    def _curves(self, volume):
        return (volume[:,self.lookup]*self.weights).sum(axis=2)

    def scores(self, regions, volume):
        if not self.windows:
            return regions
        curves = self._curves(volume)
        a, b, v = (curves[:,left] for left in self.windows)
        a, b, v = a.max(axis=2), b.max(axis=2), v.min(axis=2)
        peak = (a+b)*.5
        ratio = np.divide(peak,v,out=np.full_like(peak, np.nan),where=v>0)
        values = np.stack([a,b,peak,v,ratio],axis=-1).reshape(len(volume),-1)
        return np.column_stack((regions, values))

    def observed(self, arm, n):
        signals = self.arrays[arm+"_signals"][:n]
        voxels = self.arrays[arm+"_voxels"][:n]
        shares = self.info["parts"][:n]
        factor = self.scale/sum(shares)
        regions = signals.sum(axis=0)*factor/self.grams
        # At full budget retain the verified order of F64 summation over
        # blocks, including a possible F32 roundoff tie at the minimum.
        volume = (self.arrays[arm+"_final"] if n == len(self.info["parts"]) else
                  (voxels.sum(axis=0)*factor/self.mass).astype("<f4"))
        point = self.scores(regions[None,:], volume[None,:])[0]
        positive = np.count_nonzero(signals, axis=0).tolist()
        locations = {}
        if self.windows:
            curve = self._curves(volume[None,:])[0]
            extrema = []
            for window, select in zip(self.windows, (np.argmax,np.argmax,np.argmin), strict=True):
                ix = select(curve[window],axis=1)
                extrema.append(window[np.arange(len(window)),ix])
            for line, indices in zip(self.info["lines"],zip(*extrema),strict=True):
                start = len(positive)
                hits = []
                for slot, idx in zip((0,1,3),indices,strict=True):
                    locations[start+slot] = (int(idx)-line["offset"])*line["step_mm"]
                    used = self.lookup[idx][self.weights[idx]>0]
                    hits.append(int(np.count_nonzero(np.any(voxels[:,used]>0,axis=1))))
                a, b, v = hits
                positive.extend([a,b,min(a,b),v,min(a,b,v)])
        return point, positive, locations

    def sample(self, arm, n, draws):
        seeds = np.column_stack((self.arrays[arm+"_signals"][:n],self.arrays[arm+"_voxels"][:n]))
        count = len(self.grams)
        result = np.empty((draws.count, len(self.rows)))
        offset = 0
        for data in draws.means(seeds, scratch=self.lookup.size):
            regions = data[:,:count]*self.scale/self.grams
            volume = (data[:,count:]*self.scale/self.mass).astype("<f4")
            result[offset:offset+len(data)] = self.scores(regions,volume)
            offset += len(data)
        return result


def _finite(x):
    return float(x) if np.isfinite(x) else None


def _bounds(samples, length):
    lower, upper = np.full((2,length), np.nan)
    if samples is not None:
        ok = np.isfinite(samples).all(axis=0)
        if np.any(ok):
            lower[ok], upper[ok] = np.quantile(samples[:,ok], [.025,.975], axis=0)
    return lower, upper


def precision(fields, arm, checkpoint, p, draws):
    n = checkpoint["segments"]
    point, positive, locations = fields.observed(arm, n)
    samples = fields.sample(arm, n, draws) if draws is not None else None
    lower, upper = _bounds(samples, len(point))
    stats = []
    for j,row in enumerate(fields.rows):
        metric = ALIASES.get(row["metric"],row["metric"])
        rule = p["regions"][metric]
        value, low, high = map(_finite,(point[j],lower[j],upper[j]))
        result = dict(value=value, positive=positive[j], status="insufficient", reason=None)
        if j in locations:
            result["position_mm"] = locations[j]
        if fields.info["adaptive"]:
            result["reason"] = "adaptive"
        elif checkpoint["effective"] < p["min_effective_segments"]:
            result["reason"] = "too_few_segments"
        elif positive[j] < p["min_positive_segments"]:
            result["reason"] = "sparse"
        elif metric == "pvdr" and (value is None or low is None or
                min(point[fields.valley_idx[j]], lower[fields.valley_idx[j]]) <= p["near_zero_dose"]):
            result["reason"] = "unstable_denominator"
        elif value is None or low is None or high is None or (metric == "pvdr" and value <= 0):
            result["reason"] = "undefined"
        else:
            mode = "abs" if metric != "pvdr" and min(value,low) <= p["near_zero_dose"] else "pct"
            gap = max(abs(value-low),abs(value-high))
            error = gap if mode == "abs" else gap/value*100
            limit = rule["precision_"+mode]
            result.update(lo=low,hi=high,mode=mode,error=error,goal=limit,
                          status="met" if error <= limit else "wide")
        stats.append(result)
    return stats,samples


def compare(rows, final, samples, p):
    """Only called at the predeclared endpoint. All ratios use matched draws."""
    if set(final) != {"gpu","cpu"}:
        return [None]*len(rows)
    comparisons = []
    for j,row in enumerate(rows):
        metric = ALIASES.get(row["metric"],row["metric"])
        test, ref = final["gpu"][j], final["cpu"][j]
        item = dict(status="insufficient")
        comparisons.append(item)
        if test["status"] == "insufficient" or ref["status"] == "insufficient":
            item["reason"] = test.get("reason") or ref.get("reason")
            continue
        gpu, cpu = samples["gpu"][:,j], samples["cpu"][:,j]
        if ref["mode"] == "abs":
            value = test["value"]-ref["value"]
            draws = gpu-cpu
        else:
            if (cpu <= 0).any():
                item["reason"] = "unstable_denominator"
                continue
            value = 100*(test["value"]/ref["value"]-1.)
            draws = 100*(gpu/cpu-1.)
        if not np.isfinite(draws).all() or not np.isfinite(value):
            item["reason"] = "undefined"
            continue
        low, high = np.quantile(draws,[.025,.975]).tolist()
        limit = p["regions"][metric]["agreement_"+ref["mode"]]
        if -limit <= low and high <= limit:
            status = "within"
        elif low > limit or high < -limit:
            status = "beyond"
        else:
            status = "inconclusive"
        item.update(status=status, value=value, lo=low, hi=high, mode=ref["mode"], limit=limit)
    return comparisons


def _drift(previous, current):
    if previous["status"] != "met" or current["status"] != "met":
        return False
    shift = abs(previous["value"]-current["value"])
    if current["mode"] == "pct":
        shift = 100.*shift/current["value"]
    return shift <= current["goal"]


def stability(checks, trajectories, required):
    """Only the final uninterrupted run counts. Never select the earliest passing look."""
    streak = 0
    first = None
    for i, cp in enumerate(checks):
        if all(arm[i]["status"] == "met" for arm in trajectories):
            if first is None:
                first = cp["segments"]
            if streak and all(_drift(arm[i-1],arm[i]) for arm in trajectories):
                streak += 1
            else:
                streak = 1
        else:
            streak = 0
    last = {arm[-1]["status"] for arm in trajectories}
    if "insufficient" in last:
        status = "insufficient"
    elif "wide" in last:
        status = "wide"
    elif streak < required:
        status = "unstable"
    else:
        status = "stable"
    result = dict(status=status, first_met=first, final_streak=streak)
    if status == "stable":
        start, third = checks[-streak], checks[len(checks)-streak+required-1]
        result.update(start=start["segments"],start_photons=start["photons"],
                      confirmed=third["segments"],confirmed_photons=third["photons"])
    return result


def evaluate(info, arrays, p):
    check_protocol(p)
    validate(info, arrays)
    fields = Fields(info, arrays)
    plan = schedule(info,p)
    checks, arms = plan["checks"], info["arms"]
    result = dict(schema="lattice-precision-report-1", study=p["study"], arms=arms,
                  budget=plan, sources=info["sources"], missing=list(info["missing"]),
                  adaptive=info["adaptive"], rows=[])
    history = []
    if not checks:
        result["missing"].append(dict(id="budget",reason="no_complete_segment"))
        return result,history
    for cp in checks:
        n = cp["segments"]
        draws = None
        if not info["adaptive"] and cp["effective"] >= p["min_effective_segments"]:
            draws = Draws(n, p["draws"], p["seed"], info["parts"][:n])
        stats, samples = {}, {}
        for arm in arms:
            stats[arm], samples[arm] = precision(fields, arm, cp, p, draws)
        history.append(stats)
        if cp is checks[-1]:
            differences = compare(fields.rows, stats, samples, p)
        del samples
    for j,meta in enumerate(fields.rows):
        rows = {}
        series = {arm:[step[arm][j] for step in history] for arm in arms}
        for arm in arms:
            track = series[arm]
            rows[arm] = dict(endpoint=track[-1],
                             stability=stability(checks,[track],p["stable_checks"]))
        row = dict(meta, arms=rows)
        if len(arms) == 2:
            row["agreement"] = differences[j]
            row["joint"] = stability(checks,list(series.values()),p["stable_checks"])
        result["rows"].append(row)
    return result,history
