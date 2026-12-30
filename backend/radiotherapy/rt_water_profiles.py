"""Read-only profiles through the independently scored water phantom.

Only a single, fixed beam frame admits a depth-dose curve. A moving frame,
several beams and legacy grids use the three Cartesian isocentre axes.
Interpolation is bounded by voxel centres, not the enclosing cube.
"""
from __future__ import annotations

import math
import numpy as np

from settings import check
import rt_plan
import rt_water_report as report


def frame(beams):
    if len(beams) != 1:
        return None
    beam = beams[0][0]
    steps = beam["frames"]
    if any(abs(a[k+"_delta"]) > 1.e-9 for a in steps[:-1]
           for k in ("gantry", "couch", "collimator")):
        return None
    # Preserve directions only. Never copy the patient's isocentre or source position.
    ref = rt_plan.projection(beam, steps[0])
    if ref is None:
        return None
    for a in steps[1:]:
        v = rt_plan.projection(beam, a)
        if v is None or any(math.dist(v[k], ref[k]) > 1.e-9 for k in ("u", "v", "normal")):
            return None
    return dict(u=ref["u"], v=ref["v"], outward=ref["normal"], sad_mm=beam["sad_mm"])


def _line(grid, xyz, half, step):
    """Trilinear interpolation within the supported volume, in physical mm."""
    p = (xyz+half)/step-.5
    keep = np.all((p >= -1.e-10) & (p <= len(grid)-1+1.e-10), axis=1)
    p = np.clip(p[keep], 0., len(grid)-1)
    low = np.minimum(p.astype(np.intp), len(grid)-2)
    t = p-low
    out = np.zeros(len(p))
    for corner in np.ndindex((2, 2, 2)):
        w = np.where(corner, t, 1.-t).prod(axis=1)
        out += w*grid[tuple((low+corner).T)]
    return keep, out


def extract(grid, frame_info, depth_mm, count):
    n, half = report.N, 150.
    pitch = 2*half/n
    check(grid.shape == (n, n, n) and np.isfinite(grid).all() and grid.min() >= 0.,
          "水箱网格形状或数值异常。")
    check(type(count) is int and count > 0 and type(depth_mm) in (int, float)
          and 0 < depth_mm < 2*half and math.isfinite(depth_mm), "请填写有效的剖面深度。")
    step = np.arange(-n, n+1, dtype="f8")*pitch
    lines = []
    def add(name, s, xyz, norm):
        valid, energy = _line(grid, xyz, half, pitch)
        check(len(energy) > 0, "所选深度超出水箱计分中心范围。")
        energy *= 1.e6/count
        if norm == "max":
            ref = float(energy.max())
        elif norm == "axis":
            ref = float(energy[np.flatnonzero(s[valid] == 0)[0]])
        else:
            ref = float(grid.max())*(1.e6/count)
        lines.append(dict(name=name, x=s[valid].tolist(), transmitted=energy.tolist(),
                          norm=norm, reference=ref, percent=(energy*(100./ref)).tolist() if ref > 0 else None))
    if frame_info is None:
        for name, axis in zip("XYZ", np.eye(3)):
            s = (np.arange(n, dtype="f8")+.5)*pitch-half
            add(name, s, s[:, None]*axis, "volume")
        return dict(mode="isocentre", depth_mm=None, frame=None, lines=lines)
    u, v, w = axes = np.asarray([frame_info[k] for k in ("u", "v", "outward")], dtype="f8")
    check(axes.shape == (3, 3) and np.allclose(axes@axes.T, np.eye(3), atol=1.e-9, rtol=0),
          "固定野方向不一致。")
    entrance = half/np.abs(w).max()
    origin = w*(entrance-depth_mm)
    valid, _ = _line(grid, origin[None, :], half, pitch)
    check(valid[0], "所选深度落在计分中心范围以外，请调整。")
    s = (np.arange(2*n, dtype="f8")+.5)*pitch
    add("depth", s, (entrance-s[:, None])*w, "max")
    for name, axis in (("u", u), ("v", v)):
        add(name, step, origin+step[:, None]*axis, "axis")
    return dict(mode="beam", depth_mm=depth_mm, frame=frame_info, lines=lines,
                ssd_mm=float(frame_info["sad_mm"]-entrance))


def profiles(root, meta, arm, depth_mm):
    """Always select via checked history. No raw grid or basis in the request."""
    grid = meta["grid"]
    check(grid["n"] == report.N and grid["pitch_mm"] == 300./report.N and grid["half_mm"] == 150.
          and grid["order"] == "XYZ, Z-fastest" and grid["units"] == "MeV" and grid["dtype"] == "<f8"
          and grid["centre"] == "virtual-isocentre", "水箱网格坐标或单位未经验证。")
    path = report.verified_grid(root, meta, arm)
    field = np.fromfile(path, dtype="<f8").reshape((report.N,)*3)
    n = meta["request"]["photons"]
    result = meta["results"][arm]
    check(result["verified"] == n and result["arm"] == arm and
          math.isclose(float(field.sum()), result["deposit_mev"], rel_tol=1.e-12),
          "水箱透射计数或能量账本异常。")
    data = extract(field, meta["delivery"].get("fixed_frame"), depth_mm, n)
    return dict(ok=True, version="water-profiles-1", **data, arm=arm, counted="transmitted",
                photons=n, units="MeV / 10^6 transmitted photons", pitch_mm=grid["pitch_mm"],
                grid_sha256=result["grid_sha256"], model=meta["delivery"]["head"],
                spectrum=meta["request"]["spectrum"], absolute_patient_dose=False)
