"""RT Dose in its own DICOM lattice. No writes to CT, ROI or transport scores."""
from __future__ import annotations

import math

import numpy as np
from pydicom import uid
from pydicom.tag import Tag
from scipy.ndimage import map_coordinates

from rt_plan import integer, number, vector
from settings import check

MAX_BYTES = 256 * 1024**2
SUMMATIONS = {"PLAN", "FRACTION", "BEAM", "CONTROL_POINT", "BRACHY", "FRACTION_SESSION",
              "BEAM_SESSION", "BRACHY_SESSION"}


def geometry(ds):
    """DICOM C.8.8.3.2. Frame offsets are distances along row x column."""
    n = integer(ds.get("NumberOfFrames", 1), 1, 65535)
    shape = [n, integer(ds.Rows, 1, 65535), integer(ds.Columns, 1, 65535)]
    origin = vector(ds.ImagePositionPatient, 3)
    orient = np.array(vector(ds.ImageOrientationPatient, 6)).reshape(2, 3)
    check(np.allclose(orient @ orient.T, np.eye(2), rtol=0, atol=2.e-5),
          "剂量平面的方向向量不正交。")
    x, y = orient / np.linalg.norm(orient, axis=1)[:, None]
    z = np.cross(x, y)
    spacing = vector(ds.PixelSpacing, 2)
    check(min(spacing) > 0, "剂量像素间距无效。")
    offsets = [0.]
    if n > 1:
        check(ds.get("FrameIncrementPointer") == Tag(0x3004000c), "剂量层索引标记缺失或无效。")
        offsets = vector(ds.GridFrameOffsetVector, n)
        if abs(offsets[0]) > 1.e-6:
            check(np.allclose(orient, np.eye(3)[:2], rtol=0, atol=1.e-7)
                  and abs(offsets[0]-origin[2]) <= 1.e-6, "无法确定剂量层坐标的基准。")
            offsets = [v-origin[2] for v in offsets]
        offsets[0] = 0.
        delta = np.diff(offsets)
        check(np.all(delta > 0) or np.all(delta < 0), "剂量层偏移重复或顺序不一致。")
    elif "GridFrameOffsetVector" in ds:
        first = number(ds.GridFrameOffsetVector)
        check(first == 0 or (first == origin[2] and np.array_equal(orient, np.eye(3)[:2])),
              "单层剂量坐标不一致。")
    # Rows, columns and frames can have different sampling and handedness.
    # The affine maps LPS to column index, row index and signed frame distance.
    basis = np.array([x*spacing[1], y*spacing[0], z/np.linalg.norm(z)]).T
    matrix = np.linalg.inv(basis)
    return dict(shape=shape, origin=origin, orientation=orient.ravel().tolist(),
                spacing=spacing, offsets=offsets, inverse=matrix.tolist())


def decode(ds):
    check(ds.SOPClassUID == uid.RTDoseStorage and ds.Modality == "RTDOSE",
          "文件不是放疗剂量。")
    check(ds.get("DoseType") == "PHYSICAL", "只支持物理剂量。")
    check(ds.get("DoseUnits") in ("GY", "RELATIVE"), "无法确认剂量单位。")
    check(ds.get("DoseSummationType") in SUMMATIONS, "不支持该剂量累加范围。")
    check(ds.get("SpatialTransformOfDose", "NONE") == "NONE",
          "该剂量依赖空间配准，暂不叠加。")
    g = geometry(ds)
    bits = integer(ds.BitsAllocated)
    check(bits in (16, 32) and ds.BitsStored == bits and ds.HighBit == bits-1 and
          ds.SamplesPerPixel == 1 and ds.PixelRepresentation == 0 and
          ds.PhotometricInterpretation == "MONOCHROME2" and "PixelPaddingValue" not in ds,
          "不支持该剂量像素格式。")
    nbytes = math.prod(g["shape"])*(bits//8)
    check(nbytes <= MAX_BYTES, "单个剂量网格超出本机预览容量。")
    scale = number(ds.DoseGridScaling, positive=True)
    if not ds.file_meta.TransferSyntaxUID.is_compressed:
        check(len(ds.PixelData) == nbytes, "剂量像素长度与网格不符。")
    pixels = ds.pixel_array
    check(pixels.nbytes == nbytes and pixels.dtype.kind == "u" and
          (list(pixels.shape) == g["shape"] or
           g["shape"][0] == 1 and list(pixels.shape) == g["shape"][1:]),
          "无法按声明的网格读取剂量。")
    dtype = "<u"+str(bits//8)
    raw = np.ascontiguousarray(pixels.reshape(g["shape"]), dtype=dtype)
    peak = float(raw.max())*scale
    check(math.isfinite(peak), "剂量范围无效。")
    return (dict(**g, dtype=dtype, bytes=nbytes, scale=scale, maximum=peak, unit=str(ds.DoseUnits),
                 scope=str(ds.DoseSummationType)), raw)


def sample(info, raw, xyz):
    """Trilinear at patient-space positions. NaN means not covered, never zero."""
    pts = np.asarray(xyz, dtype="f8")
    check(pts.ndim == 2 and pts.shape[1] == 3 and np.isfinite(pts).all(), "采样位置无效。")
    col, row, dist = np.asarray(info["inverse"]) @ (pts-info["origin"]).T
    offsets = np.asarray(info["offsets"], dtype="f8")
    frames, rows, cols = info["shape"]
    sign = 1 if offsets[-1] >= 0 else -1
    dist *= sign
    offsets = offsets*sign
    valid = ((col >= -1e-6) & (col <= cols-1+1e-6) & (row >= -1e-6) & (row <= rows-1+1e-6)
             & (dist >= -1e-6) & (dist <= offsets[-1]+1e-6))
    layer = np.interp(dist, offsets, np.arange(frames))
    vals = map_coordinates(raw, [layer, row, col], output=np.float64, order=1,
                           mode="nearest", prefilter=False)
    vals[~valid] = np.nan
    return vals*info["scale"]


def cells(values, edges, points):
    """Look up containing score cells. The final cell may be clipped."""
    ix = np.column_stack([np.searchsorted(edge, points[:, j], side="right")-1
                          for j, edge in enumerate(edges)])
    inside = np.all((ix >= 0) & (ix < values.shape), axis=1)
    out = np.full(len(ix), np.nan)
    out[inside] = values[tuple(ix[inside].T)]
    return out


def distribution(g, mask, info, raw, *, original_voxels, bins=200):
    """Sample packed CT membership in chunks. Only full ROIs get Dxx metrics."""
    return sampled(g, mask, lambda xyz: sample(info, raw, xyz), info["maximum"], info["unit"],
                   original_voxels=original_voxels, bins=bins)


class _Histogram:
    """Streaming equal-volume CT-centre statistics, with no outside padding."""
    def __init__(self, peak, unit, bins, *, percentiles):
        self.peak, self.unit = peak, unit
        self.hist = np.zeros(bins+1, dtype=np.int64)
        self.covered = 0
        self.lo = self.hi = None
        self.sums = []
        self.values = [] if percentiles else None

    def update(self, v):
        if not len(v):
            return
        self.covered += len(v)
        self.sums.append(float(v.sum()))
        self.lo = min(self.lo if self.lo is not None else math.inf, float(v.min()))
        self.hi = max(self.hi if self.hi is not None else -math.inf, float(v.max()))
        if self.peak > 0:
            bins = len(self.hist)-1
            self.hist += np.bincount(np.clip(np.floor(v*bins/self.peak+1.e-10), 0, bins).astype(int),
                                     minlength=bins+1)
        else:
            self.hist[0] += len(v)
        if self.values is not None:
            if self.covered <= 4_000_000:
                self.values.append(v)
            else:
                self.values = None

    def finish(self, original, total, volume):
        n = self.covered
        check(0 <= n <= total <= original, "结构体素计数不一致。")
        full = n == original and n > 0
        result = dict(original=original, total=total, covered=n, full=full,
                      volume_ml=original*volume, sampled_ml=n*volume,
                      min=self.lo, max=self.hi, mean=math.fsum(self.sums)/n if n else None,
                      peak=self.peak, unit=self.unit, dvh=None, dxx=None)
        if n:
            result["dvh"] = (self.hist[::-1].cumsum()[::-1]*100./n).tolist()
        if full and self.values:
            result["dxx"] = dict(zip(("D98", "D95", "D50", "D2"),
                                     np.percentile(np.concatenate(self.values), [2, 5, 50, 98]).tolist()))
        return result


def _regions(g, mask, sources, original, bins):
    n = math.prod(g["shape"])
    step = np.asarray(g["spacing_mm"])
    first = np.asarray(g["first_center_mm"])
    volume = float(np.prod(step))*.001
    separate = [_Histogram(p, u, bins, percentiles=True) for _, p, u in sources]
    common = ([_Histogram(p, u, bins, percentiles=False) for _, p, u in sources]
              if len(sources) > 1 else [])
    total = 0
    for start in range(0, len(mask), 32768):
        k = np.flatnonzero(np.unpackbits(mask[start:start+32768], bitorder="little"))+start*8
        if not len(k):
            continue
        check(k[-1] < n, "结构掩膜超出影像范围。")
        xyz = np.column_stack(np.unravel_index(k, g["shape"]))*step+first
        total += len(k)
        values = [read_values(xyz) for read_values, _, _ in sources]
        ok = [np.isfinite(v) for v in values]
        for h, v, covered in zip(separate, values, ok):
            h.update(v[covered])
        if common:
            both = np.logical_and.reduce(ok)
            for h, v in zip(common, values):
                h.update(v[both])
    all_stats = [h.finish(original, total, volume) for h in separate]
    shared = [h.finish(original, total, volume) for h in common]
    for subset, full in zip(shared, all_stats):
        if subset["full"]:
            subset["dxx"] = full["dxx"]
    return all_stats, shared


def sampled(g, mask, read_values, peak, unit, *, original_voxels, bins=200):
    """Sample a single grid. Partial curves never produce whole-ROI Dxx."""
    results, _ = _regions(g, mask, [(read_values, peak, unit)], original_voxels, bins)
    return results[0]


def paired(g, mask, sources, *, original_voxels, partial=False, bins=200):
    """Aggregate both grids at precisely the same centres in one pass."""
    check(len(sources) == 2, "需要两份剂量。")
    values, shared = _regions(g, mask, sources, original_voxels, bins)
    if partial:
        # A clipped cell may retain its centre but cannot prove entire ROI coverage.
        for row in [values[0], *shared]:
            row.update(full=False, dxx=None)
    check(shared[0]["covered"] == shared[1]["covered"], "共同覆盖区不一致。")
    return dict(study=values[0], hospital=values[1], common=dict(
        study=shared[0], hospital=shared[1], covered=shared[0]["covered"],
        original=original_voxels, ml=shared[0]["sampled_ml"], shape_only=True))
