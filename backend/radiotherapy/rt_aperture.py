"""Geometric opening fraction in the rotating collimator frame, never dose.

DICOM defines the control points, not the delivery between them. For this
optional inspection only, interpolate jaw/leaf positions linearly against
meterset in each positive-weight interval. Integrate the interval analytically
at each pixel centre, without treating a zero-weight motion as exposure.
"""
from __future__ import annotations

import math
import numpy as np

from settings import check


def _limit(low, high, coordinate, p0, p1, left):
    """Intersect time bounds with L(t) <= x or x < R(t), 0 <= t <= 1."""
    start = np.asarray(p0, dtype="f8")
    velocity = np.asarray(p1, dtype="f8")-start
    if np.all(velocity == 0):
        outside = coordinate < start if left else coordinate >= start
        np.copyto(high, 0., where=outside)
        return
    t = (coordinate-start)/np.where(velocity == 0, 1., velocity)
    np.maximum(low, t, where=velocity < 0 if left else velocity > 0, out=low)
    np.minimum(high, t, where=velocity > 0 if left else velocity < 0, out=high)
    static_closed = (velocity == 0) & (coordinate < start if left else coordinate >= start)
    np.copyto(high, 0., where=static_closed)


def _mesh(beam, x, y):
    devices = []
    valid = np.ones((len(y), len(x)), dtype=bool)
    for name, dev in beam["devices"].items():
        along_x = name.endswith("X")
        axis = x[None, :] if along_x else y[:, None]
        if name.startswith("MLC"):
            other = y[:, None] if along_x else x[None, :]
            j = np.searchsorted(dev["bounds"], other, side="right")-1
            valid &= (j >= 0) & (j < dev["pairs"])
            j = j.clip(0, dev["pairs"]-1)
        else:
            j = 0
        devices.append((name, axis, j, dev["pairs"]))
    return valid, devices


def fraction(beam, x, y):
    """Return an array in increasing Y, X order. Inputs are isocentre millimetres."""
    x, y = np.asarray(x), np.asarray(y)
    frames = beam["frames"]
    valid, devices = _mesh(beam, x, y)
    result = np.zeros(valid.shape, dtype=np.float64)
    low = np.empty_like(result)
    high = np.empty_like(result)
    for first, last in zip(frames, frames[1:]):
        if first["step"] == 0:
            continue
        low.fill(0.)
        high.fill(1.)
        for name, coordinates, j, n in devices:
            p, q = first["positions"][name], last["positions"][name]
            check(beam["dynamic"] or p == q, "静态射束的出束段中开口发生改变，无法估算累计开口。")
            a, b = np.asarray(p), np.asarray(q)
            _limit(low, high, coordinates, a[j], b[j], True)
            _limit(low, high, coordinates, a[j+n], b[j+n], False)
        result += first["step"]*np.maximum(high-low, 0.)
    result[~valid] = 0.
    check(float(result.max()) <= 1.000000001, "累计开口超出权重范围。")
    return np.minimum(result, 1.)


def opening(beam):
    """Bound the QA raster and CPU work independently of the transport grids."""
    size = max(abs(x) for cp in beam["frames"] for v in cp["positions"].values() for x in v)
    size = max([size, 25.] + [abs(v) for d in beam["devices"].values() for v in d.get("bounds", [])])
    check(size < 5000, "限束范围超出预览限制。")
    n = sum(cp["step"] > 0 for cp in beam["frames"])
    side = min(448, max(64, int(math.sqrt(55_000_000/max(n, 1)))))
    pitch = max(1., math.ceil((size+2)*4/side)/2)
    count = int(math.ceil((size+2)/pitch))*2
    coords = (np.arange(count, dtype="f8")-(count-1)/2)*pitch
    values = fraction(beam, coords, coords)
    return dict(pitch=pitch, size=count, maximum=float(values.max()),
                area_cm2=float(values.sum()*pitch*pitch/100), segments=n), values
