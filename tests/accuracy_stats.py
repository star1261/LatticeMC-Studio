"""Analysis of paired fixed-size Monte Carlo repetitions. One independent unit per seed."""
from __future__ import annotations

import math

import numpy as np
from scipy.stats import t


def verdict(interval, limit):
    if limit is None:
        return "diagnostic"
    if interval is None:
        return "unavailable"
    lo, hi = interval
    if -limit <= lo <= hi <= limit:
        return "pass"
    if hi < -limit or lo > limit:
        return "fail"
    return "inconclusive"


def overall(states):
    states = list(states)
    if not states:
        raise ValueError("缺少主指标。")
    if "fail" in states:
        return "fail"
    return "pass" if all(s == "pass" for s in states) else "inconclusive"


def compare(reference, trial, *, floor, limit=None):
    """Fieller interval for (mean(trial)-mean(reference))/mean(reference).

    Invert paired t tests for y - r*x = 0. Work about the estimated ratio
    to avoid cancellation near 1. Full paired covariance includes the noise
    of the reference. A weak denominator cannot yield an equivalence claim.
    """
    x, y = (np.asarray(row, dtype="f8") for row in (reference, trial))
    if (x.ndim != 1 or y.shape != x.shape or len(x) < 3 or
            not np.isfinite([x, y]).all() or min(x.min(), y.min()) < 0 or
            not math.isfinite(floor) or floor < 0 or
            (limit is not None and not (0 < limit < math.inf))):
        raise ValueError("配对剂量、低剂量下限或容差无效。")
    n = len(x)
    a, b = float(x.mean()), float(y.mean())
    critical = float(t.ppf(.975, n - 1))
    factor = critical ** 2 / n
    ref_se, trial_se = (float(v.std(ddof=1) / math.sqrt(n)) for v in (x, y))
    se = float((y - x).std(ddof=1) / math.sqrt(n))
    interval = None
    pct_se = None
    reason = None
    if a <= floor:
        reason = "参考剂量接近零"
    elif a - critical * ref_se <= floor:
        reason = "参考剂量置信下限过低"
    else:
        ratio = (b - a) / a
        z = x / a
        residual = (y - x) / a - ratio * z
        pct_se = float(100 * residual.std(ddof=1) / math.sqrt(n))
        cov = np.cov(z, residual, ddof=1) * factor
        den = 1. - float(cov[0, 0])
        cross, spread = float(cov[0, 1]), float(cov[1, 1])
        if den > 0:
            radius = math.sqrt(cross**2 + den * spread)
            interval = [100 * (ratio + (sign * radius - cross) / den) for sign in (-1, 1)]
        else:
            reason = "比值区间无界"
    return dict(n=n, reference=a, trial=b, delta=b-a, se=se,
                reference_se=ref_se, trial_se=trial_se,
                delta_ci95=[b-a-critical*se, b-a+critical*se],
                pct=None if a <= floor else 100*(b-a)/a,
                ci95_pct=interval, pct_se=pct_se, reason=reason, limit_pct=limit,
                status=verdict(interval, limit))
