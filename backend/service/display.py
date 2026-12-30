"""Standalone local report and lossless dynamic slices of a single verified job.

The slice layout follows the case geometry stored in the verified measurement
(``measurement["case"]["geometry"]`` for schema 2).  Historical schema-1
results have no geometry there and fall back to the fixed 300 mm / 1 mm dose
cube with their recorded 3 or 6 mm material repeat.
"""
from __future__ import annotations
from base64 import b64encode
import hashlib
import io
import anatomy
import calibration
import geometry as geo
import json
from pathlib import Path
import re
import zlib

import numpy as np
import measure
import ui
import settings as st
from settings import check, read, sha

NORMAL = {"xy": 2, "xz": 1, "yz": 0}
AXES = ("xy", "xz", "yz")
TEMPLATE = ("result.html", "inspect.css", "inspect.js")
# Base64 budget for the slices embedded in one standalone HTML report.  A
# legacy 300^3 pair result embeds about 25 MB, so 32 MB keeps those reports
# unchanged; larger native grids are trimmed in priority order and all slices
# remain available from the on-line plane endpoint.
EMBED_BUDGET = 32 * 1024 * 1024
LEGACY_SHAPE = [300, 300, 300]


def _source_shape(info):
    source = info.get("ct") if isinstance(info, dict) else None
    if (isinstance(source, (list, tuple)) and len(source) == 3
            and all(type(v) is int and v > 0 for v in source)):
        return list(source)
    return list(LEGACY_SHAPE)


def _pitch(info):
    pitch = info.get("grid_mm") if isinstance(info, dict) else None
    return pitch if type(pitch) is int and pitch in (1, 3, 6) else None


def _infer_pitch(folder):
    """Infer a historical material pitch from ct-material.u8 when needed."""
    if folder is None:
        return None
    try:
        size = (Path(folder) / "ct-material.u8").stat().st_size
    except OSError:
        return None
    cells = round(size ** (1.0 / 3.0))
    if cells > 0 and cells ** 3 == size and 300 % cells == 0 and 300 // cells in (1, 3, 6):
        return 300 // cells
    return None


def case_geometry(info, folder=None):
    """Return ``(geometry, schema2)`` for a case summary or audit snapshot.

    Schema 2 has an embedded geometry that is validated.  Historical schema-1
    summaries only carry ``grid_mm`` (3 or 6) and are mapped to the fixed
    300 mm cube; if even that is missing, the material file size is consulted
    before falling back to 1 mm.
    """
    info = info if isinstance(info, dict) else {}
    if info.get("geometry") is not None:
        return geo.validate(json.loads(json.dumps(info["geometry"]))), True
    pitch = _pitch(info)
    if pitch is None:
        pitch = _infer_pitch(folder)
    virtual = bool(info.get("virtual"))
    return geo.make_legacy(pitch or 1, _source_shape(info), virtual=virtual,
                           unit="HU*" if virtual else "HU"), False


def _memmap(path, dtype, shape, label):
    expected = int(np.prod(shape)) * np.dtype(dtype).itemsize
    check(Path(path).stat().st_size == expected, label + "大小与网格不符。")
    return np.memmap(path, mode="r", dtype=dtype, shape=tuple(int(v) for v in shape))


def _axis_index(letter):
    return "xyz".index(letter)


class Preview:
    """Render any axial slice of one case as a PNG for the workbench."""

    def __init__(self, directory, expected):
        directory = Path(directory)
        self.record = anatomy.verify(directory)
        check(expected == sha(directory / "case.json"), "病例版本已改变。")
        info = read(directory / "case.json")
        self.geom, self.has_geometry = case_geometry(info, directory)
        shape = [int(v) for v in self.geom["shape"]]
        self.scan = _memmap(directory / "scan.i16", "<i2", shape, "影像切片")
        bits = np.fromfile(directory / "gtv.bits", dtype="u1")
        check(bits.size == geo.mask_bytes(self.geom), "靶区掩膜大小与网格不符。")
        self.bits = bits

    def render(self, cell, plan=None):
        shape = [int(v) for v in self.geom["shape"]]
        check(type(cell) is int and 0 <= cell < shape[2], "切片索引超出范围。")
        nx, ny, nz = shape
        offsets = np.arange(nx * ny, dtype="i8") * nz + cell
        target = ((self.bits[offsets >> 3] >> (offsets & 7)) & 1).reshape((nx, ny)).astype(bool)
        out = io.BytesIO()
        if plan is not None:
            import layout_model as lm
            check(self.geom["kind"]==geo.KIND_NATIVE,"方案需要原生 CT。")
            balls=plan["spheres"]
            anatomy._axial_png_native(out,self.scan[:,:,cell],target,[b["center_mm"] for b in balls],
                                      cell,self.geom,[lm.diameter(plan,b)/2 for b in balls])
        elif self.has_geometry:
            anatomy.axial_png(out, self.scan[:, :, cell], target, self.record["points"], cell,
                              geom=self.geom)
        else:
            # Schema 1 keeps the historical fixed 300^3 renderer pixel for pixel.
            anatomy.axial_png(out, self.scan[:, :, cell], target, self.record["points"], cell)
        return out.getvalue()


class Images:
    # Schema 1 slices have no HU and medium extension.
    calibrated = False

    def __init__(self, root, cases, measurement):
        self.record = measurement
        cfg = measurement["config"]
        case = measurement.get("case")
        self.calibrated = bool(case and case.get("calibration"))
        if cfg["phantom"] == "case":
            folder = Path(cases) / cfg["case_id"]
            check(sha(folder / "case.json") == case["case_digest"], "输入版本已更新。")
            self.geom, _ = case_geometry(case, folder)
            shape = [int(v) for v in self.geom["shape"]]
            self.scan = _memmap(folder / "scan.i16", "<i2", shape, "影像切片")
            mshape = [int(v) for v in self.geom["material"]["shape"]]
            self.material = _memmap(folder / "ct-material.u8", "u1", mshape, "CT 材料网格")
            if self.calibrated:
                self.medium = _memmap(folder/calibration.MEDIUM_FILE, "u1", shape, "密度编号")
                self.hu = _memmap(folder/calibration.HU_FILE, "<f4", shape, "原始 CT 强度")
            self.target = np.fromfile(folder / "gtv.bits", dtype="u1")
            check(self.target.size == geo.mask_bytes(self.geom), "靶区掩膜大小与网格不符。")
            self.material_geom = {"shape": list(mshape)}
        else:
            self.geom = geo.make_legacy(1, list(LEGACY_SHAPE))
            labels = measure.geometry(cfg, None)
            labels = labels[0] if isinstance(labels, tuple) else labels
            labels = np.asarray(labels)
            check(tuple(labels.shape) == tuple(self.geom["shape"]), "体模材料网格尺寸异常。")
            self.material = labels
            self.material_geom = {"shape": list(labels.shape)}
            self.target = None
            self.scan = None
        self.pitch = int(self.geom["material"]["repeat"][0])
        self.dims = {axis: tuple(geo.slice_dims(self.geom, axis)) for axis in AXES}
        shape = tuple(int(v) for v in self.geom["shape"])
        self.dose = {arm: _memmap(Path(root) / (arm + ".f32"), "<f4", shape, "剂量网格")
                     for arm in st.modes(cfg)}

    def bytes(self, axis, cell):
        shape = [int(v) for v in self.geom["shape"]]
        dims = self.dims.get(axis)
        check(axis in NORMAL and dims is not None
              and type(cell) is int and 0 <= cell < shape[NORMAL[axis]], "切片索引超出范围。")
        width, height = dims
        normal = geo.slice_axes(axis)[0]
        repeat = [int(v) for v in self.geom["material"]["repeat"]]
        mshape = [int(v) for v in self.material_geom["shape"]]
        mcell = cell // repeat[normal]
        check(0 <= mcell < mshape[normal], "材料切片索引超出范围。")
        mat = geo.slice_values(self.material, self.material_geom, axis, mcell)
        h, v = _axis_index(axis[0]), _axis_index(axis[1])
        if repeat[v] != 1:
            mat = np.repeat(mat, repeat[v], axis=0)
        if repeat[h] != 1:
            mat = np.repeat(mat, repeat[h], axis=1)
        mat = np.ascontiguousarray(mat, dtype="u1")
        check(mat.shape == (height, width), "材料切片尺寸与网格不符。")
        if self.scan is None:
            ct = np.zeros((height, width), dtype="<i2")
            tumor = np.zeros((height, width), dtype="u1")
        else:
            ct = np.ascontiguousarray(geo.slice_values(self.scan, self.geom, axis, cell), dtype="<i2")
            offsets = geo.slice_pixels(self.geom, axis, cell)
            tumor = ((self.target[offsets >> 3] >> (offsets & 7)) & 1).astype("u1")
        segments = [ct.tobytes(), mat.tobytes(), tumor.tobytes()]
        for dose in self.dose.values():
            slice_values = geo.slice_values(dose, self.geom, axis, cell)
            segments.append(np.ascontiguousarray(slice_values, dtype="<f4").tobytes())
        if self.calibrated:
            for field,code in ((self.hu,"<f4"),(self.medium,"u1")):
                segments.append(np.ascontiguousarray(
                    geo.slice_values(field,self.geom,axis,cell),dtype=code).tobytes())
        data = b"".join(segments)
        check(len(data) == width * height * (4 + len(self.dose) * 4 + 5*self.calibrated), "切片数据长度异常。")
        return zlib.compress(data, level=2)

    def _index(self, point, axis):
        shape = [int(v) for v in self.geom["shape"]]
        spacing = [float(v) for v in self.geom["spacing_mm"]]
        half = [float(v) for v in self.geom["half_mm"]]
        letter = axis if len(axis) == 1 else "xyz"[NORMAL[axis]]
        a = _axis_index(letter)
        i = int(np.floor((float(point[a]) + half[a]) / spacing[a]))
        return min(shape[a] - 1, max(0, i))

    def selection(self):
        # Embed human-readable sections even when opened as file://.
        dose = self.record
        positions = dose["config"]["points"]
        idx = 0
        case = dose.get("case")
        if case:
            focus = case.get("display_z_mm", 0)
            try:
                focus = float(focus)
            except (TypeError, ValueError):
                focus = 0.0
            if positions:
                idx = min(range(len(positions)),
                          key=lambda k: abs(float(positions[k][2]) - focus))
        initial = positions[idx]
        shape = tuple(int(v) for v in self.geom["shape"])
        pools = {}
        for a in AXES:
            normal = NORMAL[a]
            keys = [self._index(initial, a), shape[normal] // 2]
            if self.target is not None:
                native = np.unpackbits(self.target, bitorder="little")[:int(np.prod(shape))].reshape(shape)
                axes = tuple(k for k in range(3) if normal != k)
                keys.append(int(native.sum(axis=axes).argmax()))
                del native
            # Cover each selected point and a few edge midpoints.
            keys.extend(self._index(c, a) for c in positions)
            keys.extend(self._index(c["center"], a)
                        for c in dose["locations"] if c["kind"] == 3)
            pools[a] = list(dict.fromkeys(keys))[:12]
        return idx, pools

    def embedded(self, budget=None):
        """Encode the selected slices while keeping the HTML payload bounded.

        Each axis keeps its anchor slice (the initially selected point, or the
        middle when that is the only one that fits).  Remaining candidates are
        added in priority order until the base64 budget is reached.  Online
        plane requests are never limited by this budget.
        """
        budget = EMBED_BUDGET if budget is None else budget
        i, pools = self.selection()
        default = "xy" if self.record.get("case") else "xz"
        order = [default] + [a for a in AXES if a != default]
        data = {}
        chosen = {a: [] for a in AXES}
        used = 0

        def take(axis, k, exempt=False):
            nonlocal used
            key = f"{axis}/{k}"
            if key in data:
                return True
            code = b64encode(self.bytes(axis, k)).decode("ascii")
            if used + len(code) <= budget or (exempt and used == 0):
                chosen[axis].append(k)
                data[key] = code
                used += len(code)
                return True
            return False

        # One anchor slice per axis first; the default plane is never dropped.
        for a in order:
            if pools[a]:
                take(a, pools[a][0], exempt=True)
        # Fill the remaining selected positions round-robin by priority so a
        # large grid keeps the midpoint and tumour-peak slices of every axis
        # before lower-priority point slices of the default axis.  Once the
        # budget rejects several candidates in a row, stop instead of encoding
        # the remaining (similar-sized) slices just to discard them.
        depth = max((len(pools[a]) for a in AXES), default=0)
        rejected = 0
        for rank in range(1, depth):
            stop = False
            for a in order:
                if rank >= len(pools[a]) or pools[a][rank] in chosen[a]:
                    continue
                if take(a, pools[a][rank]):
                    rejected = 0
                else:
                    rejected += 1
                    if rejected >= 8:
                        stop = True
                        break
            if stop:
                break
        return dict(initial=i,
                    indices={a: sorted(chosen[a]) for a in AXES},
                    dims={a: [int(v) for v in self.dims[a]] for a in AXES},
                    voxel_mm=[float(v) for v in self.geom["spacing_mm"]],
                    data=data)


def pack(data):
    return json.dumps(data, allow_nan=False, ensure_ascii=False, separators=(",", ":")).replace("<", "\\u003c")


def independent_slices(root, record, limit=384):
    """One central plane per axis, original dose values with bounded sampling.

    Sample indices are explicit so the offline report can identify the actual
    cells even with an anisotropic grid or a clipped final row/column.
    """
    grid = record["independent_grid"]["grid"]
    shape = tuple(grid["shape"])
    indices = [np.rint(np.linspace(0, n-1, min(n, limit))).astype(int) for n in shape]
    center = [min(n-1, int((hi-lo)/2/d)) for n, (lo, hi), d in
              zip(shape, grid["bounds_rel_mm"], grid["spacing_mm"])]
    frames = dict(indices=[x.tolist() for x in indices], center=center, planes={})
    for arm in st.modes(record["config"]):
        values = np.memmap(root / arm / "dose-grid.f32", mode="r", dtype="<f4", shape=shape)
        for axis, normal in NORMAL.items():
            selected = list(indices)
            selected[normal] = np.array([center[normal]])
            plane = values[np.ix_(*selected)].squeeze(axis=normal).T
            if axis != "xy":
                plane = plane[::-1]
            frames["planes"][axis + "/" + arm] = b64encode(plane.tobytes()).decode("ascii")
    return frames


def make(root, cases, record=None):
    if record is None:
        record = measure.validate_result(root, cases)
    if "scoring" in record["config"]:
        import study_report
        return study_report.make(root,cases,record)
    frames = Images(root, cases, record).embedded()
    if "independent_grid" in record:
        frames["independent_grid"] = independent_slices(root, record)
    body, css, js = [ui.read(path) for path in TEMPLATE]
    for label, content in (("CSS", css), ("JS", js), ("MEASUREMENT", pack(record)), ("SECTIONS", pack(frames))):
        token = "@@" + label + "@@"
        check(body.count(token) == 1, "切片报告模板异常。")
        body = body.replace(token, content)
    check("@@" not in body and not re.search(r"<(?:iframe|embed|object)\b|<script\b[^>]*\bsrc=", body, re.I),
          "报告有未填内容或外部资源。")
    return body.encode("utf8")


def write_report(root, cases, record=None):
    page = make(root, cases, record)
    st.write(root / "report.html", page)
    return hashlib.sha256(page).hexdigest()
