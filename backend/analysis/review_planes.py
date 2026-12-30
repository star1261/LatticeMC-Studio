"""Patient-space readout for one or two registered CT studies.

Rasterisation is display only. Use the containing dose cell at each
physical point, including for independently clipped final cells. A missing
reading is NaN on the raster and null in JSON, never a replacement zero.
"""
from __future__ import annotations

import struct
import zlib

import numpy as np

import review_regions
import settings as st

PLANES = {"xy": (0, 1, 2), "xz": (0, 2, 1), "yz": (1, 2, 0)}
MAX_WIDTH = 768


def lookup(edges, values):
    return np.searchsorted(edges, values, side="right")-1


def point(study, arm, relative):
    idx = [int(lookup(e, x)) for e, x in zip(study.edges, relative, strict=True)]
    if any(j < 0 or j >= size for j, size in zip(idx, study.shape)):
        return dict(cell=None, dose=None, center_mm=None)
    actual = [float(study.axes[k][i]+study.center[k]) for k, i in enumerate(idx)]
    return dict(cell=idx, dose=float(study.dose[arm][tuple(idx)]), center_mm=actual)


def raster(study, arm, order, u, v, fixed):
    a, b, d = order
    plane = np.full((len(v), len(u)), np.nan, dtype="<f4")
    k = int(lookup(study.edges[d], fixed))
    if 0 <= k < study.shape[d]:
        i, j = lookup(study.edges[a], u), lookup(study.edges[b], v)
        x = np.flatnonzero((i >= 0) & (i < study.shape[a]))
        y = np.flatnonzero((j >= 0) & (j < study.shape[b]))
        values = study.dose[arm].transpose(d, b, a)[k]
        plane[np.ix_(y, x)] = values[np.ix_(j[y], i[x])]
    return plane


def window(studies, dims, relative, view, zoom):
    check = st.check
    check(view in ("dose", "ct") and review_regions.number(zoom) and 1 <= zoom <= 12, "显示范围无效。")
    box = np.asarray(studies[0].g["bounds_rel_mm"], dtype="f8")
    if view == "dose":
        bounds = np.asarray([study.spec["bounds_rel_mm"] for study in studies])
        box = np.stack([bounds[:, :, 0].min(axis=0), bounds[:, :, 1].max(axis=0)], axis=1)
    limits = []
    for axis in dims:
        a, b = box[axis]
        span = (b-a)/zoom
        low = np.clip(relative[axis]-span/2, a, b-span)
        limits.append([float(low), float(low+span)])
    return limits


def indices(study, order, u, v, fixed):
    def native(axis, x):
        return np.clip(np.floor((x+study.g["half_mm"][axis])/study.g["spacing_mm"][axis]),
                       0, study.native[axis]-1).astype(np.intp)
    a, b, d = order
    return native(a, u), native(b, v), int(native(d, fixed))


def outline(study, order, k, roi):
    """One original binary section, ascending in both axes, independent of the display raster."""
    a, b, d = order
    w, h = study.native[a], study.native[b]
    st.check(w*h <= 16_777_216, "原生轮廓切片超出浏览上限，可关闭轮廓后查看。")
    bits = study.mask(roi)
    result = np.empty((h, w), dtype="u1")
    stride = [study.native[1]*study.native[2], study.native[2], 1]
    base = k*stride[d]+np.arange(w, dtype=np.int64)*stride[a]
    for j in range(0, h, 128):
        y = np.arange(j, min(j+128, h), dtype=np.int64)
        linear = base[None, :]+y[:, None]*stride[b]
        result[j:j+128] = (bits[linear//8] >> (linear%8)) & 1
    return result


def encode(slots, request):
    axis = request["axis"]
    st.check(type(axis) is str and axis in PLANES and review_regions.vector(request["point_mm"]),
             "切面或患者坐标无效。")
    ref = slots[0][0]
    p = np.asarray(request["point_mm"], dtype="f8")-ref.center
    st.check(all(lo <= x < hi for x, (lo, hi) in zip(p, ref.g["bounds_rel_mm"], strict=True)),
             "选点不在 CT 范围内。")
    a, b, d = order = PLANES[axis]
    bounds = window([r for r, _ in slots], (a, b), p, request["view"], request["zoom"])
    spans = np.diff(bounds, axis=1).ravel()
    width, height = (max(1, int(round(MAX_WIDTH*q/max(spans)))) for q in spans)

    def coord(pair, n):
        return pair[0]+(np.arange(n)+.5)*((pair[1]-pair[0])/n)
    u, v = coord(bounds[0], width), coord(bounds[1], height)
    if d != 2:
        v = v[::-1]
    i, j, k = indices(ref, order, u, v, p[d])
    hu = ref.scan.transpose(d, b, a)[k][np.ix_(j, i)].astype("<f4")
    frames = [hu, *(raster(r, arm, order, u, v, p[d]) for r, arm in slots)]
    info = dict(axis=axis, width=width, height=height, bounds=bounds, slice=k,
                point_mm=request["point_mm"], readings=[point(r, arm, p) for r, arm in slots],
                hu=float(ref.scan[ref.ct_index(p)]), mask_shape=None)
    if request["roi"] is not None:
        mask = outline(ref, order, k, request["roi"])
        info["mask_shape"] = list(mask.shape)
        frames.append(mask)
    header = st.canonical(info)
    data = bytearray(struct.pack("<I", len(header)))
    data.extend(header)
    data.extend(bytes((-len(header)) % 4))
    for frame in frames:
        data.extend(frame.tobytes())
    return zlib.compress(data, 2)
