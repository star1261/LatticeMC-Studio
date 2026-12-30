"""Independent, axis-aligned dose scoring in CT-centred physical coordinates.

The descriptor and estimates use only the standard library (WSL python -S).
Integration is performed after transport, using exact interval intersections.
The native reference remains available for paired conservation checks.
"""
from __future__ import annotations

import math

import geometry as geo

check = geo.check
VOLUME_SCHEMA = "volume-v2"


def volume_v2(root):
    """Keep existing receipts reproducible. Unpublished segments have no version file."""
    import settings as st
    path = root / "version.json"
    if not path.exists():
        return True
    version = st.read(path)
    if "volume_statistics" not in version:
        return False
    check(version["volume_statistics"] == VOLUME_SCHEMA, "不支持此体积交叠与 DVH 统计版本。")
    return True


def coordinate(value):
    check(type(value) in (int, float) and math.isfinite(value), "剂量网格坐标必须为有限数值。")
    return float(value)


def describe(g, request):
    geo.validate(g)
    check(g["kind"] == geo.KIND_NATIVE, "独立剂量网格需要原生 CT，不能使用旧版重采样病例。")
    check(type(request) is dict and set(request) in (
        {"spacing_mm"}, {"spacing_mm", "bounds_rel_mm"}), "独立剂量网格参数不完整。")
    steps = request["spacing_mm"]
    if steps == "native":
        steps = g["spacing_mm"]
    check(type(steps) is list and len(steps) == 3, "请指定三个方向的剂量间距或选择原始 CT 间距。")
    spacing = [coordinate(v) for v in steps]
    check(min(spacing) > 0, "剂量间距必须大于零。")
    bounds = request.get("bounds_rel_mm", g["bounds_rel_mm"])
    check(type(bounds) is list and len(bounds) == 3 and
          all(type(r) is list and len(r) == 2 for r in bounds), "局部计分需要三个方向的起止位置。")
    active = [[coordinate(v) for v in pair] for pair in bounds]
    shape, center, first = [], [], []
    for a, ((lo, hi), d) in enumerate(zip(active, spacing)):
        half = g["half_mm"][a]
        check(-half <= lo < hi <= half, "局部计分范围必须位于原生 CT 内。")
        # Anchor at the requested lower face. Only the physical part of the
        # final voxel inside the upper face contributes mass or energy.
        length = hi - lo
        q = length / d
        check(math.isfinite(q) and q <= 1_000_000, "剂量网格单轴体素数超出支持范围。")
        count = max(1, math.ceil(q - 8 * math.ulp(q)))
        check(math.isfinite(count*d) and lo + d > lo and hi - d < hi,
              "剂量间距或范围超出数值精度。")
        shape.append(count)
        center.append(lo + count*d/2)
        first.append(g["center_mm"][a] + lo + d/2)
    check(math.prod(shape) <= 2_000_000_000, "剂量网格超过 20 亿体素，请缩小范围或调整间距。")
    same = active == g["bounds_rel_mm"] and spacing == g["spacing_mm"]
    if same:
        check(shape == g["shape"], "原生剂量网格尺寸不同。")
        center, first = [0.]*3, list(g["first_center_mm"])
    return dict(schema=1, shape=shape, spacing_mm=spacing, first_center_mm=first,
                center_rel_mm=center, bounds_rel_mm=active, coord="LPS", units="mm",
                direction=g["direction"], order=g["order"], native=same,
                full=active == g["bounds_rel_mm"], geometry_sha256=geo.sha256(g))


def estimate(g, spec, arms=2):
    """Incremental costs of the extra grid in addition to native transport."""
    check(arms in (1, 2), "计算端数量无效。")
    n = math.prod(spec["shape"])
    source = math.prod(g["shape"])
    # Shrink axes before expanding. Each sparse product needs at most
    # source/destination sizes and two contiguous scratch copies.
    matrix = 32 * sum(a+b for a, b in zip(g["shape"], spec["shape"]))
    return dict(cells=n, energy_bytes=8*n, dose_bytes=4*n,
                disk_bytes=12*n*arms + 8*n, gpu_bytes=8*(n+1),
                host_peak_bytes=32*max(n, source) + 24*n + matrix)


def _native_faces(n, pitch, edges):
    """Align coincident CT faces to dose faces, preserving every dose-cell width."""
    import numpy as np
    native = (np.arange(n+1, dtype="f8") - n/2)*pitch
    # A face near zero can result from subtracting two half-extent-sized terms.
    # Bound the rounding allowance in units of that physical coordinate scale.
    tol = 4*math.ulp(n*pitch/2)
    if len(edges) > 2:
        idx = np.searchsorted(edges, native)
        a = edges[np.maximum(0, idx-1)]
        b = edges[np.minimum(idx, len(edges)-1)]
        nearest = np.where(np.abs(native-a) <= np.abs(native-b), a, b)
        aligned = np.where(np.abs(native-nearest) <= tol, nearest, native)
    else:
        aligned = native.copy()
    # Crop faces have priority over an arbitrarily narrow last dose cell.
    for bound in (edges[0], edges[-1]):
        aligned[np.abs(native-bound) <= tol] = bound
    return aligned


def overlap_axis(n, pitch, k, step, bounds, *, stable=True):
    """Sparse (dose, CT) lengths in mm, with half-open lower/upper faces."""
    from scipy.sparse import csr_matrix
    import numpy as np
    low, high = bounds
    half = n * pitch / 2
    edges = np.minimum(low + np.arange(k+1, dtype="f8")*step, high)
    edges[-1] = high
    check(np.all(np.diff(edges) > 0), "计分网格含空体素。")
    if stable:
        original = _native_faces(n, pitch, edges)
    else:
        original = np.arange(n+1, dtype="f8") * pitch - half
        original[-1] = half
    points = np.unique(np.concatenate((edges, original[(original > low) & (original < high)])))
    left = points[:-1]
    row = np.searchsorted(edges, left, side="right") - 1
    col = np.searchsorted(original, left, side="right") - 1
    matrix = csr_matrix((np.diff(points), (row, col)), shape=(k, n))
    check(np.allclose(np.asarray(matrix.sum(axis=1)).ravel(), np.diff(edges), atol=1.e-10, rtol=1.e-12),
          "材料和计分网格交叠长度不一致。")
    return matrix


def integrate(g, spec, values, *, stable=True):
    """Integrate a piecewise constant material field over each dose voxel."""
    import numpy as np
    check(spec["geometry_sha256"] == geo.sha256(g), "材料网格与独立计分配置不匹配。")
    src, dst = g["shape"], spec["shape"]
    data = np.asarray(values, dtype="f8")
    check(data.shape == tuple(src) and np.isfinite(data).all(), "材料场尺寸或数值不正确。")
    # Axis separability avoids a dense material x dose overlap tensor.
    for a in sorted(range(3), key=lambda i: dst[i]/src[i]):
        weights = overlap_axis(src[a], g["spacing_mm"][a], dst[a],
                               spec["spacing_mm"][a], spec["bounds_rel_mm"][a], stable=stable)
        view = np.moveaxis(data, a, 0)
        product = weights @ view.reshape(src[a], -1)
        data = np.moveaxis(product.reshape((dst[a], *view.shape[1:])), 0, a)
    return np.ascontiguousarray(data)


def masses(g, spec, density, *, stable=True):
    """Mass in grams from native density in g/cm³. Never interpolate labels."""
    import numpy as np
    rho = np.asarray(density, dtype="f8")
    check(rho.shape == tuple(g["shape"]) and np.isfinite(rho).all() and np.all(rho > 0),
          "CT 每个体素都需要有限的正密度。")
    if spec["native"]:
        check(spec == describe(g, {"spacing_mm": "native"}), "原生计分描述不一致。")
        return rho * (.001 * g["voxel_volume_mm3"])
    grams = integrate(g, spec, rho, stable=stable)
    grams *= .001
    check(np.isfinite(grams).all() and (grams > 0).all(), "独立剂量网格的质量无效。")
    if spec["full"]:
        expected = float(rho.sum()) * g["voxel_volume_mm3"] * .001
        check(math.isclose(float(grams.sum()), expected, rel_tol=1.e-10),
              "材料网格与全域剂量网格的质量不守恒。")
    return grams


def coverage(g, spec, mask, *, stable=True):
    """Fraction of the original physical ROI volume scored, independent of dose."""
    import numpy as np
    region = np.asarray(mask)
    check(region.dtype == np.bool_ and region.shape == tuple(g["shape"]), "轮廓掩膜与 CT 不匹配。")
    n = int(np.count_nonzero(region))
    if n == 0:
        return dict(fraction=None, state="empty")
    if spec["full"]:
        return dict(fraction=1., state="full")
    area = []
    for count, pitch, (lo, hi) in zip(g["shape"], g["spacing_mm"], spec["bounds_rel_mm"]):
        if stable:
            edges = _native_faces(count, pitch, (lo, hi))
        else:
            edges = (np.arange(count+1, dtype="f8") - count/2)*pitch
        area.append(np.maximum(0., np.minimum(hi, edges[1:]) - np.maximum(lo, edges[:-1])) / pitch)
    frac = float(np.einsum("ijk,i,j,k->", region, *area, optimize=True))/n
    if frac <= 0:
        return dict(fraction=0., state="unscored")
    if math.isclose(frac, 1., rel_tol=1.e-12):
        return dict(fraction=1., state="full")
    check(0 < frac < 1, "轮廓覆盖率异常。")
    return dict(fraction=frac, state="partial")


def available_memory():
    """Host memory available to the current OS, in bytes, when detectable."""
    import os
    if os.name == "nt":
        import ctypes

        class MemoryStatus(ctypes.Structure):
            _fields_ = [("length", ctypes.c_uint32), ("load", ctypes.c_uint32),
                        ("total", ctypes.c_uint64), ("available", ctypes.c_uint64),
                        ("remaining", ctypes.c_uint64 * 5)]

        status = MemoryStatus()
        status.length = ctypes.sizeof(status)
        if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
            return status.available
    else:
        from pathlib import Path
        path = Path("/proc/meminfo")
        if path.is_file():
            for line in path.read_text().splitlines():
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1])*1024
    return None


def verify_capacity(cost, available, resource):
    if available is not None:
        check(cost <= available, f"{resource}不足，预计需要 {cost/2**30:.2f} GiB，"
              f"当前可用 {available/2**30:.2f} GiB。请调整计分范围或间距，程序不会自动降采样。")


def _array(path, values, dtype, write):
    """Store or compare arrays in bounded slices. Never overwrite a previous run."""
    import numpy as np
    check(not path.is_symlink(), "独立网格文件路径不能使用链接。")
    if write:
        with path.open("xb") as f:
            np.asarray(values, dtype=dtype).tofile(f)
    check(path.is_file() and path.stat().st_size == values.size*np.dtype(dtype).itemsize,
          "独立剂量文件尺寸异常。")
    saved = np.memmap(path, dtype=dtype, shape=values.shape, mode="r")
    for i in range(0, len(values), 8):
        check(np.array_equal(saved[i:i+8], np.asarray(values[i:i+8], dtype=dtype)), "独立网格复算不一致。")
    return saved


def evaluate(root, request, g, density, target, devices, *, write, segment_totals=None):
    """Cross-check the independent direct tally against the CT reference ledger."""
    import numpy as np
    import settings as st
    from measure import line_values

    spec = describe(g, request)
    cost = estimate(g, spec, len(devices))
    shape = tuple(spec["shape"])
    stable = volume_v2(root)
    mass = masses(g, spec, density, stable=stable)
    covered = coverage(g, spec, target, stable=stable)
    region_mass = None
    grams = 0.
    if covered["state"] in ("full", "partial"):
        if spec["native"]:
            region_mass = mass * target
        else:
            region_mass = integrate(g, spec, density*target, stable=stable)
            region_mass *= .001
        grams = float(region_mass.sum())
        check(grams > 0 and np.all(region_mass <= mass*(1.+1.e-12)), "计分区域内靶区质量无效。")
    path = root / "dose-grid-mass.f64"
    _array(path, mass, "<f8", write)
    report = dict(grid=spec, resources=cost, grams=float(mass.sum()),
                  mass_sha256=st.sha(path), coverage=covered, target_grams=grams,
                  unit="microgray-per-million-primaries", arms={})
    for arm, entry in devices.items():
        folder = root / arm
        check(st.read(folder / "dose-grid.json") == spec, "两端独立计分参数或材料几何发生变化。")
        if segment_totals is None:
            log = (folder / "run.log").read_text(encoding="utf8", errors="replace")
            ledger = line_values(log, "dose_grid_cells=")
        else:
            check(set(segment_totals) == set(devices), "独立网格累计计算端不完整。")
            ledger = segment_totals[arm]
        energy_path = folder / "dose-grid-energy.f64"
        check(int(ledger["dose_grid_cells"]) == math.prod(shape) and not energy_path.is_symlink()
              and energy_path.is_file() and energy_path.stat().st_size == cost["energy_bytes"],
              "独立计分体素尺寸错误。")
        energy = np.memmap(energy_path, dtype="<f8", mode="r", shape=shape)
        check(np.isfinite(energy).all() and energy.min() >= 0, "独立计分能量无效。")
        inside = float(energy.sum())
        outside = float(ledger["unscored_MeV"])
        check(math.isfinite(outside) and outside >= 0 and (not spec["full"] or outside == 0)
              and math.isclose(float(ledger["deposited_MeV"]), inside, rel_tol=1.e-8, abs_tol=1.e-10)
              and math.isclose(inside+outside, entry["total_mev"], rel_tol=1.e-8),
              "局部和全域沉积能量账目不一致。")
        factor = st.DOSE_FACTOR*.001/entry["photons"]
        dose_path = folder / "dose-grid.f32"
        # Bound conversion scratch space even for a very fine grid.
        dose = np.empty(shape, dtype="<f4")
        # Estimate a mass-weighted mean on the covered GTV only. Within a
        # partially occupied dose cell the reported dose is piecewise constant.
        total = 0.
        for i in range(0, shape[0], 8):
            s = slice(i, i+8)
            values = energy[s]*factor/mass[s]
            dose[s] = values
            if region_mass is not None:
                total += float(np.sum(values*region_mass[s]))
        check(np.isfinite(dose).all(), "独立计分剂量超出数值范围。")
        stored = _array(dose_path, dose, "<f4", write)
        if spec["native"]:
            reference = np.memmap(root / (arm+".f32"), dtype="<f4", mode="r", shape=shape)
            for i in range(0, len(stored), 8):
                check(np.allclose(reference[i:i+8], stored[i:i+8], atol=1.e-12, rtol=2.e-6),
                      "相同间距下两条计分路径的剂量不一致。")
        report["arms"][arm] = dict(mev=inside, unscored_mev=outside,
                                   target_mean=total/grams if grams > 0 else None,
                                   dose_sha256=st.sha(dose_path), energy_sha256=st.sha(energy_path))
    return report
