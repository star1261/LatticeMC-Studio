"""Shared geometry contract for Studio CT grids.

A geometry object is the single source of truth for voxel size, spacing,
origin, boundaries and sampling.  It is embedded in ``case.json`` (schema 2)
and ``audit.json`` and is copied into ``ct-geometry.json`` for the Linux
transport programs.  All coordinates are in millimetres.

Storage order is always ``[x][y][z]`` with z contiguous
(``index = (x * ny + y) * nz + z``).  Public point coordinates (``points`` in
a case, ``centers.txt`` and the report) are relative to the geometric centre
of the dose grid; adding ``center_mm`` converts them to patient LPS.
"""
from __future__ import annotations

import hashlib
import json
import math

# NumPy is imported lazily: transport.py runs under WSL python3 -S without it
# and must not pull NumPy into sys.modules just by importing this module.

GEOMETRY_SCHEMA = 1
CASE_SCHEMA = 2
KIND_NATIVE = "ct-native"
KIND_LEGACY = "legacy-cube-300"
KINDS = (KIND_NATIVE, KIND_LEGACY)
KINDS_SAMPLE = ("核心", "内壳", "外壳", "近邻中点")
# Largest radius sampled around a point (outer shell).  Points must keep this
# distance from every grid boundary so every sampling sphere is complete.
POINT_MARGIN_MM = 12.5
MIDPOINT_RADIUS_MM = 5.0
SHELLS = ((0.0, 5.0), (5.0, 10.0), (10.0, 12.5))


def canonical(data):
    return (json.dumps(data, sort_keys=True, indent=2, ensure_ascii=False,
                       allow_nan=False) + "\n").encode("utf-8")


def digest(data):
    return hashlib.sha256(canonical(data)).hexdigest()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def _number(value, message):
    check(isinstance(value, (int, float)) and not isinstance(value, bool)
          and math.isfinite(float(value)), message)
    return float(value)


def _vector(values, length, message):
    check(isinstance(values, (list, tuple)) and len(values) == length, message)
    return [_number(v, message) for v in values]


def _dimensions(values):
    check(isinstance(values, (list, tuple)) and len(values) == 3, "网格三轴尺寸应为三个整数。")
    check(all(type(v) is int and 0 < v <= 1_000_000 for v in values), "网格三轴尺寸应为正整数。")
    out = [int(v) for v in values]
    check(math.prod(out) <= 2_000_000_000, "网格体素数超出支持范围。")
    return out


def _close(a, b, rtol=1e-12, atol=1e-9):
    if isinstance(a, (list, tuple)) or isinstance(b, (list, tuple)):
        return (isinstance(a, (list, tuple)) and isinstance(b, (list, tuple))
                and len(a) == len(b) and all(_close(x, y, rtol, atol) for x, y in zip(a, b)))
    try:
        return abs(float(a) - float(b)) <= atol + rtol * max(abs(float(a)), abs(float(b)))
    except (TypeError, ValueError):
        return a == b


def _spacing(values):
    out = _vector(values, 3, "网格三轴间距应为三个正数。")
    check(all(v > 0 for v in out), "网格三轴间距应为正数。")
    return out


def _finish(geometry):
    """Fill derived fields and validate a geometry object in place."""
    shape = geometry["shape"]
    spacing = geometry["spacing_mm"]
    first = geometry["first_center_mm"]
    half = [n * d / 2.0 for n, d in zip(shape, spacing)]
    origin = [f - d / 2.0 for f, d in zip(first, spacing)]
    bounds = [[origin[a], origin[a] + shape[a] * spacing[a]] for a in range(3)]
    center = [bounds[a][0] + shape[a] * spacing[a] / 2.0 for a in range(3)]
    first_rel = [first[a] - center[a] for a in range(3)]
    volume = spacing[0] * spacing[1] * spacing[2]
    geometry.update(
        half_mm=half, origin_mm=origin, bounds_mm=bounds, center_mm=center,
        first_center_rel_mm=first_rel,
        bounds_rel_mm=[[-half[a], half[a]] for a in range(3)],
        voxel_volume_mm3=volume,
        world_half_mm=[half[a] + 150.0 for a in range(3)],
        source_square_half_mm=[half[0] + 75.0, half[2] + 75.0],
    )

    dose = geometry["dose"]
    check(dose["shape"] == shape and dose["spacing_mm"] == spacing,
          "剂量网格应与几何网格一致。")
    dose["first_center_rel_mm"] = list(first_rel)
    dose["first_center_mm"] = list(first)
    dose["voxel_volume_mm3"] = volume

    material = geometry["material"]
    mshape = material["shape"]
    mspacing = material["spacing_mm"]
    repeat = material["repeat"]
    check(all(type(r) is int and r > 0 for r in repeat), "材料网格重复倍数应为正整数。")
    check(all(shape[a] == mshape[a] * repeat[a] for a in range(3)),
          "材料网格与剂量网格尺寸不匹配。")
    check(all(abs(mspacing[a] - spacing[a] * repeat[a]) <= 1e-9 * max(1.0, spacing[a] * repeat[a])
              for a in range(3)), "材料网格间距与剂量网格不匹配。")
    mfirst = material["first_center_mm"]
    expected_mfirst = [center[a] - half[a] + mspacing[a] / 2.0 for a in range(3)]
    check(all(abs(mfirst[a] - expected_mfirst[a]) <= 1e-7 * max(1.0, half[a])
              for a in range(3)), "材料网格原点与几何网格不匹配。")
    material["first_center_rel_mm"] = [-half[a] + mspacing[a] / 2.0 for a in range(3)]
    material["voxel_volume_mm3"] = mspacing[0] * mspacing[1] * mspacing[2]

    crop = geometry["crop"]
    check(isinstance(crop, dict) and crop.get("shape") == shape,
          "裁剪尺寸与网格不一致。")
    offset = crop.get("offset")
    check(isinstance(offset, (list, tuple)) and len(offset) == 3
          and all(type(v) is int and v >= 0 for v in offset), "裁剪偏移无效。")
    source = geometry.get("source_shape")
    check(isinstance(source, (list, tuple)) and len(source) == 3
          and all(type(v) is int and v > 0 for v in source), "原始影像尺寸无效。")
    crop["source_shape"] = list(source)
    geometry["direction"] = {
        "axis_vectors": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        "dicom_iop": [1.0, 0.0, 0.0, 0.0, 1.0, 0.0],
        "tilted": False,
    }
    return geometry


def make_native(shape, spacing, first_center_mm, *, source_shape=None,
                crop_offset=None, virtual=False, unit="HU"):
    """Build a native-grid geometry from the actual input CT grid."""
    shape = _dimensions(shape)
    spacing = _spacing(spacing)
    first = _vector(first_center_mm, 3, "首个体素中心应为三个有限数。")
    source = list(source_shape or shape)
    offset = list(crop_offset or [0, 0, 0])
    check(len(offset) == 3 and all(type(v) is int and v >= 0 for v in offset),
          "裁剪偏移应为三个非负整数。")
    geometry = {
        "schema": GEOMETRY_SCHEMA,
        "kind": KIND_NATIVE,
        "units": "mm",
        "coord": "LPS",
        "order": "xyz-z-fastest",
        "shape": shape,
        "spacing_mm": spacing,
        "first_center_mm": first,
        "source_shape": source,
        "crop": {"offset": offset, "shape": list(shape), "source_shape": source},
        "material": {"shape": list(shape), "spacing_mm": list(spacing),
                     "repeat": [1, 1, 1], "first_center_mm": list(first)},
        "dose": {"shape": list(shape), "spacing_mm": list(spacing),
                 "first_center_mm": list(first)},
        "virtual": bool(virtual),
        "unit": unit,
    }
    return validate(_finish(geometry))


def make_legacy(pitch, source_shape=None, *, kind=KIND_LEGACY, virtual=False, unit="HU",
                center_mm=None):
    """Fixed 300 mm centred cube.  ``pitch`` is the material grid edge in mm.

    Pitch 1 is the retained 1 mm research-precision baseline; pitch 3/6 is
    kept only for reading and reproducing historical cases.
    """
    check(type(pitch) is int and pitch in (1, 3, 6), "旧版材料网格边长应为 1、3 或 6 毫米。")
    check(300 % pitch == 0, "旧版材料网格边长应整除 300 毫米。")
    source = list(source_shape or [300, 300, 300])
    check(len(source) == 3 and all(type(v) is int and v > 0 for v in source), "原始影像尺寸无效。")
    center = [0.0] * 3 if center_mm is None else _vector(center_mm, 3, "旧网格中心无效。")
    n = 300 // pitch
    geometry = {
        "schema": GEOMETRY_SCHEMA,
        "kind": kind,
        "units": "mm",
        "coord": "LPS",
        "order": "xyz-z-fastest",
        "shape": [300, 300, 300],
        "spacing_mm": [1.0, 1.0, 1.0],
        "first_center_mm": [v - 149.5 for v in center],
        "source_shape": source,
        "crop": {"offset": [0, 0, 0], "shape": [300, 300, 300], "source_shape": source},
        "material": {"shape": [n, n, n], "spacing_mm": [float(pitch)] * 3,
                     "repeat": [pitch, pitch, pitch],
                     "first_center_mm": [v - 150.0 + pitch / 2.0 for v in center]},
        "dose": {"shape": [300, 300, 300], "spacing_mm": [1.0, 1.0, 1.0],
                 "first_center_mm": [v - 149.5 for v in center]},
        "virtual": bool(virtual),
        "unit": unit,
        "legacy_pitch_mm": pitch,
    }
    return validate(_finish(geometry))


def validate(geometry):
    check(isinstance(geometry, dict) and geometry.get("schema") == GEOMETRY_SCHEMA,
          "几何数据版本不受支持。")
    kind = geometry.get("kind")
    check(kind in KINDS, "几何类型不受支持。")
    check(geometry.get("units") == "mm" and geometry.get("coord") == "LPS"
          and geometry.get("order") == "xyz-z-fastest", "几何坐标或存储顺序不受支持。")
    shape = _dimensions(geometry.get("shape"))
    spacing = _spacing(geometry.get("spacing_mm"))
    first = _vector(geometry.get("first_center_mm"), 3, "首个体素中心无效。")
    material = geometry.get("material")
    dose = geometry.get("dose")
    check(isinstance(material, dict) and isinstance(dose, dict), "缺少材料或剂量网格。")
    check(isinstance(material.get("shape"), list) and isinstance(material.get("spacing_mm"), list)
          and isinstance(material.get("repeat"), list), "材料网格字段不完整。")
    mshape = _dimensions(material["shape"])
    mspacing = _spacing(material["spacing_mm"])
    repeat = material["repeat"]
    check(all(type(r) is int and r > 0 for r in repeat) and len(repeat) == 3,
          "材料网格重复倍数无效。")
    check(all(shape[a] == mshape[a] * repeat[a] for a in range(3)),
          "材料网格与剂量网格尺寸不匹配。")
    check(all(abs(mspacing[a] - spacing[a] * repeat[a]) <= 1e-9 * max(1.0, spacing[a] * repeat[a])
              for a in range(3)), "材料网格间距与剂量网格不匹配。")
    mfirst = _vector(material.get("first_center_mm"), 3, "材料网格原点无效。")
    expected_center = [first[a] + (shape[a] - 1) * spacing[a] / 2.0 for a in range(3)]
    expected_mfirst = [expected_center[a] - shape[a] * spacing[a] / 2.0 + mspacing[a] / 2.0
                       for a in range(3)]
    check(all(abs(mfirst[a] - expected_mfirst[a]) <= 1e-7 * max(1.0, spacing[a]) for a in range(3)),
          "材料网格原点与几何网格不匹配。")
    dshape = _dimensions(dose.get("shape"))
    dspacing = _spacing(dose.get("spacing_mm"))
    check(dshape == shape and dspacing == spacing, "剂量网格与几何网格不一致。")
    source = geometry.get("source_shape")
    check(isinstance(source, list) and len(source) == 3
          and all(type(v) is int and v > 0 for v in source), "原始影像尺寸无效。")
    crop = geometry.get("crop")
    check(isinstance(crop, dict) and crop.get("shape") == shape,
          "裁剪尺寸与网格不一致。")
    offset = crop.get("offset")
    check(isinstance(offset, (list, tuple)) and len(offset) == 3
          and all(type(v) is int and v >= 0 for v in offset), "裁剪偏移无效。")
    check(crop.get("source_shape") == source, "裁剪记录的原始影像尺寸不一致。")
    if kind == KIND_NATIVE:
        check(all(o + n <= s for o, n, s in zip(offset, shape, source)), "原生网格超出原始影像范围。")
        check(repeat == [1, 1, 1] and mspacing == spacing and mfirst == first,
              "原生材料网格必须与影像一致。")
    else:
        pitch = geometry.get("legacy_pitch_mm")
        check(type(pitch) is int and pitch in (1, 3, 6) and repeat == [pitch] * 3
              and shape == [300] * 3 and spacing == [1.0] * 3 and list(offset) == [0] * 3,
              "旧版网格参数无效。")
    # The derived values must be exactly reproducible from the primary fields.
    expected = _finish(json.loads(json.dumps(geometry)))
    for key in ("half_mm", "origin_mm", "bounds_mm", "center_mm", "first_center_rel_mm",
                "bounds_rel_mm", "voxel_volume_mm3", "world_half_mm", "source_square_half_mm"):
        check(_close(geometry.get(key), expected[key]),
              "几何派生字段与主字段不一致。")
    check(geometry.get("direction") == expected["direction"], "仅支持标准 LPS 轴向网格。")
    for name in ("dose", "material"):
        for key in ("first_center_mm", "first_center_rel_mm", "voxel_volume_mm3"):
            check(_close(geometry[name].get(key), expected[name][key]), "网格原点或体素体积不一致。")
    return geometry


def legacy_from_case(case):
    """Derive the canonical geometry of a schema-1 historical case."""
    check(isinstance(case, dict), "病例摘要无效。")
    if "geometry" in case:
        return validate(case["geometry"])
    pitch = case.get("grid_mm")
    check(type(pitch) is int and pitch in (3, 6), "旧病例材料网格边长无效。")
    return make_legacy(pitch, case.get("ct"), virtual=bool(case.get("virtual")),
                       unit="HU*" if case.get("virtual") else "HU")


def from_case(folder, case=None):
    import json as _json
    if case is None:
        from pathlib import Path
        path = Path(folder)
        if path.is_dir():
            path = path / "case.json"
        case = _json.loads(path.read_bytes())
    return legacy_from_case(case)


def load(path):
    """Load geometry from a geometry JSON file."""
    import json as _json
    from pathlib import Path
    data = _json.loads(Path(path).read_bytes())
    if data.get("schema") == GEOMETRY_SCHEMA and "shape" in data:
        return validate(data)
    if isinstance(data, dict) and "geometry" in data:
        return validate(data["geometry"])
    if "case" in data and isinstance(data["case"], dict):
        return legacy_from_case(data["case"])
    raise ValueError("几何文件格式不受支持。")


def sha256(geometry):
    return digest(geometry)


def half(g):
    import numpy as np
    return np.asarray(g["half_mm"], dtype="f8")


def spacing(g):
    import numpy as np
    return np.asarray(g["spacing_mm"], dtype="f8")


def shape(g):
    return tuple(int(v) for v in g["shape"])


def count(g):
    return int(math.prod(g["shape"]))


def voxel_volume(g):
    return float(g["voxel_volume_mm3"])


def first_rel(g):
    import numpy as np
    return np.asarray(g["first_center_rel_mm"], dtype="f8")


def dose_bytes(g):
    return count(g) * 4


def energy_bytes(g):
    return count(g) * 8


def mask_bytes(g):
    return (count(g) + 7) // 8


def material_count(g):
    return int(math.prod(g["material"]["shape"]))


def material_volume(g):
    return float(g["material"]["voxel_volume_mm3"])


def index_of(g, point_rel):
    import numpy as np
    """Nearest voxel index of a relative-millimetre point (ties upward)."""
    p = np.asarray(point_rel, dtype="f8")
    return np.floor((p + half(g)) / spacing(g)).astype(np.int64)


def center_of(g, index):
    import numpy as np
    """Relative-millimetre centre of a voxel index."""
    idx = np.asarray(index, dtype="f8")
    return -half(g) + (idx + 0.5) * spacing(g)


def lps_to_rel(g, point_lps):
    import numpy as np
    return np.asarray(point_lps, dtype="f8") - np.asarray(g["center_mm"], dtype="f8")


def rel_to_lps(g, point_rel):
    import numpy as np
    return np.asarray(point_rel, dtype="f8") + np.asarray(g["center_mm"], dtype="f8")


def bit_index(g, ijk):
    nx, ny, nz = shape(g)
    x, y, z = (int(v) for v in ijk)
    check(0 <= x < nx and 0 <= y < ny and 0 <= z < nz, "体素索引超出网格范围。")
    return (x * ny + y) * nz + z


def bit_offsets(g):
    import numpy as np
    nx, ny, nz = shape(g)
    x, y, z = np.indices((nx, ny, nz), dtype="i8")
    return (x * ny + y) * nz + z


def slice_axes(axis):
    if axis == "xy":
        return 2, 0, 1, False
    if axis == "xz":
        return 1, 0, 2, True
    if axis == "yz":
        return 0, 1, 2, True
    raise ValueError("未知切面。")


def slice_dims(g, axis):
    s, h, v, _ = slice_axes(axis)
    shp = shape(g)
    return shp[h], shp[v]


def slice_pixels(g, axis, cell):
    """Flat z-fastest offsets of one slice in (row, column) layout.

    Row 0 is the top row of the rendered picture.  Axial slices run +Y
    downward; coronal and sagittal slices run +Z upward.
    """
    import numpy as np
    s, h, v, flip = slice_axes(axis)
    nx, ny, nz = shape(g)
    shape3 = shape(g)
    check(type(cell) is int and 0 <= cell < shape3[s], "切片索引超出范围。")
    rows, cols = shape3[v], shape3[h]
    if not flip:
        # rows are the vertical axis, columns the horizontal axis
        ii = np.arange(rows, dtype="i8")[:, None]
        jj = np.arange(cols, dtype="i8")[None, :]
    else:
        ii = np.arange(rows - 1, -1, -1, dtype="i8")[:, None]
        jj = np.arange(cols, dtype="i8")[None, :]
    coords = [None, None, None]
    coords[h] = jj
    coords[v] = ii
    coords[s] = np.full((rows, cols), cell, dtype="i8")
    return (coords[0] * ny + coords[1]) * nz + coords[2]


def slice_values(values, g, axis, cell):
    """Extract a 2-D (row, column) slice from a z-fastest 3-D array."""
    import numpy as np
    flat = np.asarray(values)
    if flat.ndim == 3:
        flat = flat.reshape(-1)
    return flat[slice_pixels(g, axis, cell)]


def _ball_axes(g, center_rel, rmin, rmax):
    """Squared axis distances in a clipped, inclusive voxel-centre window."""
    import numpy as np
    c = np.asarray(center_rel, dtype="f8")
    h, d = half(g), spacing(g)
    n = np.asarray(shape(g), dtype="i8")
    check(c.shape == (3,) and np.isfinite(c).all() and math.isfinite(rmax) and
          rmax > 0 and 0 <= rmin < rmax, "取样球半径或球心无效。")
    lo = np.maximum(np.floor((c - rmax + h - d / 2.0) / d).astype("i8"), 0)
    hi = np.minimum(np.ceil((c + rmax + h - d / 2.0) / d).astype("i8"), n - 1)
    axes = [np.arange(lo[a], hi[a]+1, dtype="i8") for a in range(3)]
    return lo, [(-h[a] + (v + .5)*d[a] - c[a])**2 for a, v in enumerate(axes)]


def _in_shell(dist2, rmin, rmax):
    inside = dist2 <= rmax*rmax
    if rmin > 0:
        inside &= dist2 > rmin*rmin
    return inside


def ball_indices(g, center_rel, rmin=0.0, rmax=5.0):
    """Return (ix, iy, iz) in Z-fastest order, in physical millimetres.

    Broadcast the three 1-D axis distances instead of materializing full 3-D
    coordinates and deltas. Only the returned integer indices scale with the
    number of selected voxels. Interior excludes the inner shell boundary.
    """
    import numpy as np
    rmin, rmax = float(rmin), float(rmax)
    lo, (x,y,z) = _ball_axes(g, center_rel, rmin, rmax)
    # Keep the original X + Y + Z order at exactly tangent voxel centres.
    # Limit temporary distance arrays to small X slabs on fine grids.
    mask = np.empty((x.size, y.size, z.size), dtype=bool)
    step = max(1, 1_000_000//max(1, y.size*z.size))
    for i in range(0, x.size, step):
        dist2 = x[i:i+step,None,None] + y[None,:,None] + z
        mask[i:i+step] = _in_shell(dist2, rmin, rmax)
    result = np.nonzero(mask)
    for a, ids in enumerate(result):
        ids += lo[a]
    return result


def _has_sample(g, center, rmin, rmax):
    """Importer validation needs just one matching cell, never all the indices."""
    _, (x,y,z) = _ball_axes(g, center, rmin, rmax)
    for xx in x:
        if _in_shell(xx + y[:,None] + z, rmin, rmax).any():
            return True
    return False


def samples(points, owners=None):
    """Deterministic sampling plan shared by import checks and measurement.

    Each item is ``(kind, a, b, mutual, center_rel, rmin, rmax)``; ``a``/``b``
    are zero-based point indices (``b`` is None for shells).
    """
    import numpy as np
    pts = np.asarray(points, dtype="f8")
    check(pts.ndim == 2 and pts.shape[1] == 3 and 2 <= len(pts) <= 64
          and np.isfinite(pts).all(), "晶格应有 2 至 64 个球心。")
    items = []
    for kind, (lo, hi) in enumerate(SHELLS):
        for a, p in enumerate(pts):
            items.append((kind, a, None, False, p.copy(), lo, hi))
    for i,j,mutual in neighbors(pts, owners):
        items.append((3, i, j, mutual, (pts[i]+pts[j])/2., 0., MIDPOINT_RADIUS_MM))
    return items


def neighbors(points, owners=None):
    """Global sphere separation is checked independently. Edges stay within one target."""
    n = len(points)
    if owners is None:
        owners = [0]*n
    check(isinstance(owners,(tuple,list)) and len(owners) == n and
          all(type(v) is int and v >= 0 for v in owners), "球心的靶区编号无效。")
    nearest = [math.inf]*n
    candidates = []
    for i in range(n):
        for j in range(i+1,n):
            if owners[i] != owners[j]:
                continue
            distance = math.dist(points[i], points[j])
            nearest[i] = min(nearest[i], distance)
            nearest[j] = min(nearest[j], distance)
            candidates.append((i,j,distance))
    return [(i,j,d <= min(nearest[i],nearest[j])+1.e-9) for i,j,d in candidates
            if d <= max(nearest[i],nearest[j])+1.e-9]


def validate_points(g, points, owners=None):
    """Check that every shell and midpoint sphere has at least one voxel."""
    import numpy as np
    pts = np.asarray(points, dtype="f8")
    check(pts.ndim == 2 and pts.shape[1] == 3 and 2 <= len(pts) <= 64
          and np.isfinite(pts).all(), "晶格应有 2 至 64 个球心。")
    delta = pts[:, None, :] - pts[None, :, :]
    dist = np.sqrt(np.sum(delta * delta, axis=-1))
    np.fill_diagonal(dist, np.inf)
    check(float(dist.min()) >= 25.9 - 1e-12, "球心间距不足 25.9 毫米。")
    half_mm = half(g)
    check(np.all(np.abs(pts) <= half_mm - POINT_MARGIN_MM + 1e-9),
          "球心距网格边界不足 12.5 毫米。")
    for kind, a, b, _, center, lo, hi in samples(pts, owners):
        check(_has_sample(g, center, lo, hi), "取样球没有可用体素，请检查该处 CT 网格间距与球心位置。")
    return pts
