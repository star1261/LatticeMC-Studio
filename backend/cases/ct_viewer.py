"""Build an offline, read-only three-plane view. Never author a transport case."""
from __future__ import annotations

import argparse
import base64
import hashlib
import io
import json
from pathlib import Path
import sys
import warnings
import zlib

import numpy as np
import pydicom

import anatomy
import geometry
import structures
import ui
from anatomy import check

# No arbitrary DICOM text, source paths, identifiers or patient demographics in the page.
LABELS = {"CTV": "CTV", "PTV": "PTV", "GTV": "GTV", "BLADDER": "膀胱",
          "RECTUM": "直肠", "FEMUR_L": "左股骨", "FEMUR_R": "右股骨",
          "HEART": "心脏", "LUNG_L": "左肺", "LUNG_R": "右肺",
          "BODY": "体表", "EXTERNAL": "体表", "ESOPHAGUS": "食管"}
MAX_BYTES = 320 * 1024 * 1024


def _bounds(shape):
    check(len(shape) == 3 and min(shape) > 0 and int(np.prod(shape)) * 2 <= MAX_BYTES,
          "影像超出本地浏览内存限额，请选择更小的序列。不会自动降低分辨率。")


def _focus(mask):
    """Pick a real foreground voxel near the centre of the largest axial section."""
    z = int(np.argmax(mask.sum(axis=(1, 2))))
    y, x = np.nonzero(mask[z])
    i = np.argmin((x - x.mean())**2 + (y - y.mean())**2)
    return [int(x[i]), int(y[i]), z]


class Volume:
    """Pixels and cropped binary ROIs are x-contiguous. Geometry is always XYZ."""
    def __init__(self, pixels, spacing, first, unit, source, *, levels=None, points=()):
        _bounds(pixels.shape)
        check(pixels.dtype in (np.dtype("<i2"), np.dtype("<f4")), "影像像素类型无效。")
        shape = list(pixels.shape[::-1])
        self.buffers = [np.ascontiguousarray(pixels)]
        self.info = dict(shape=shape, spacing=list(spacing), first=list(first), unit=unit,
                         levels=levels, source=source, points=points, dtype=pixels.dtype.str,
                         focus=[v // 2 for v in shape], rois=[])
        self.total = pixels.nbytes

    def roi(self, name, mask, polygons=None):
        check(mask.shape == self.buffers[0].shape and mask.dtype == bool and mask.any(),
              "轮廓与影像不匹配或为空。")
        spans = []
        for axis in (2, 1, 0):
            indices = np.flatnonzero(mask.any(axis=tuple(i for i in range(3) if i != axis)))
            spans.append((int(indices[0]), int(indices[-1]) + 1))
        crop = mask[tuple(slice(*pair) for pair in spans[::-1])]
        self.total += crop.size
        check(self.total <= MAX_BYTES, "所选轮廓超出浏览内存限额，请减少轮廓数量。")
        self.buffers.append(np.ascontiguousarray(crop, dtype="u1"))
        focus = _focus(mask)
        if not self.info["rois"]:
            self.info["focus"] = focus
        self.info["rois"].append(dict(name=name, start=[a for a, _ in spans],
                                      size=[b-a for a, b in spans], focus=focus,
                                      polygons=polygons))

    def write(self, stream):
        """Inline bounded deflate blocks so file:// never needs a server or network."""
        document = ui.read("ct-view.html")
        document = document.replace("/* STYLE */", ui.read("ct-view.css"))
        scripts = ("ct-contours.js", "ct-view.js")
        document = document.replace("/* SCRIPT */", "\n".join(
            ui.read(name) for name in scripts))
        start, end = document.split("<!-- VOLUME -->")
        stream.write(start.encode())
        hashes = []
        for index, buffer in enumerate(self.buffers):
            data = memoryview(buffer).cast("B")
            hashes.append(hashlib.sha256(data).hexdigest())
            for offset in range(0, len(data), 2**22):
                block = data[offset:offset+2**22]
                stream.write(f'<script type="application/octet-stream" data-part="{index}">'.encode())
                stream.write(base64.b64encode(zlib.compress(block, 1)))
                stream.write(b"</script>\n")
        meta = json.dumps(dict(self.info, hashes=hashes), allow_nan=False, separators=(",", ":"))
        stream.write(b'<script id="volume" type="application/json">')
        stream.write(meta.replace("<", r"\u003c").encode())
        stream.write(b"</script>\n")
        stream.write(end.encode())

    def html(self):
        out = io.BytesIO()
        self.write(out)
        return out.getvalue()


def _read_pixels(scan):
    # Keep unknown units unlabeled for viewing. Import additionally requires
    # validated CT scaling, image type and voxel range.
    types = {anatomy.ct_value_info(item).unit for item in scan.items}
    check(len(types) == 1 and types <= {"", "HU", "HU*"}, "此序列的像素单位不一致或不支持。")
    unit = types.pop()
    volume = np.empty(scan.shape[::-1], dtype="<f4")
    integral = True
    for i, (record, path) in enumerate(scan.planes):
        item = pydicom.dcmread(path)
        check(all(item.get(k) == record.get(k) for k in anatomy.TAGS), "读取期间影像发生变化。")
        slope, intercept = float(item.RescaleSlope), float(item.RescaleIntercept)
        check(np.isfinite([slope, intercept]).all() and slope > 0, "重标度参数无效。")
        raw = item.pixel_array
        check(raw.shape == volume.shape[1:] and raw.dtype.kind in "iu" and raw.itemsize <= 2,
              "仅支持单通道、至多 16 位的整数 CT。")
        scaled = raw.astype("f8") * slope + intercept
        check(np.isfinite(scaled).all() and np.max(np.abs(scaled)) < 1e8, "重标度结果异常。")
        volume[i] = scaled
        integral &= slope.is_integer() and intercept.is_integer()
    if integral and volume.min() >= -32768 and volume.max() <= 32767:
        volume = volume.astype("<i2")
    return volume, unit


def _roi_label(name, fallback):
    # Restrict portable HTML to recognized labels. Free-form DICOM text may
    # contain identifying details and stays in the local importer.
    import roi_picker
    if roi_picker.suggested_kind(roi_picker.Entry(name, 0, "", 0)):
        label = LABELS.get(name.upper())
        return name if not label or label == name.upper() else name+" · "+label
    return fallback


def from_dicom(folder, structure=None, names=()):
    scan = anatomy.Scan(folder)
    _bounds(scan.shape)
    check(bool(names) == bool(structure), "请同时选择 RTSTRUCT 和轮廓名称。")
    check(len(set(s.strip().upper() for s in names)) == len(names), "轮廓选择重复。")
    if structure:
        scan.select_structure(structure)
    pixels, unit = _read_pixels(scan)
    first = [float(a[0]) for a in scan.axes]
    view = Volume(pixels, scan.step, first, unit, "dicom", levels=scan.z.tolist())
    for i, name in enumerate(names):
        name = name.strip().upper()
        outlines = scan.contours(name, native=True, role="view")
        mask = anatomy.check_roi(scan, outlines, inner_slices=[])
        # Keep original sub-voxel vertices in XY. XZ and YZ use the checked mask.
        polygons = {}
        for z, xyz in outlines:
            xy = (xyz[:, :2] - first[:2]) / scan.step[:2]
            polygons.setdefault(z, []).append(xy.tolist())
        view.roi(_roi_label(name, f"ROI {i+1}"), mask, polygons)
    return view


def from_case(folder, plan=None):
    meta = anatomy.verify(folder)
    g = geometry.from_case(folder, meta)
    shape = geometry.shape(g)
    _bounds(shape)
    data = np.memmap(folder / "scan.i16", dtype="<i2", mode="r", shape=shape)
    audit = json.loads((folder / "audit.json").read_bytes())
    unit = "HU*" if audit.get("virtual") else audit.get("unit", "")
    native = g["kind"] == geometry.KIND_NATIVE
    first = g["first_center_mm"] if native else g["first_center_rel_mm"]
    # Imported ball centres are relative to the geometrical centre in mm.
    centers = meta["points"]
    if plan is not None:
        import layout_design
        import layout_model
        ctx = layout_design.Context(folder, meta)
        ctx.require(plan)
        centers = [b["center_mm"] for b in plan["spheres"]]
    points = [[(v-f)/s for v, f, s in zip(p, g["first_center_rel_mm"], g["spacing_mm"])]
              for p in centers]
    view = Volume(data.T, g["spacing_mm"], first, unit if unit in ("HU", "HU*") else "",
                  "native" if native else "legacy", points=points)
    if plan is not None:
        view.info.update(revision=plan["revision"], radii=[layout_model.diameter(plan,b)*.5
                                                          for b in plan["spheres"]])
    if meta.get("structures"):
        for i, entry in enumerate(meta["structures"]["items"]):
            label = _roi_label(entry["name"], f'{entry["role"]} {i+1}')
            view.roi(label, structures.read_mask(folder, g, entry).T)
    else:
        bits = np.fromfile(folder / "gtv.bits", dtype="u1")
        mask = np.unpackbits(bits, bitorder="little", count=data.size).view(bool).reshape(shape)
        view.roi("GTV", mask.T)
    return view


def main():
    parser = argparse.ArgumentParser(description="本地只读 CT 三视图，输出文件含原始影像，请保留在私有目录。")
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--dicom", type=Path)
    src.add_argument("--case", type=Path)
    parser.add_argument("--structure", type=Path)
    parser.add_argument("--roi", action="append", default=[])
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.case and (args.roi or args.structure):
        parser.error("已导入病例使用保存的轮廓。")
    if args.output.suffix.lower() != ".html" or args.output.exists():
        parser.error("请选择尚不存在的本地 HTML 文件。")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        view = from_case(args.case) if args.case else from_dicom(args.dicom, args.structure, args.roi)
    with args.output.open("xb") as f:
        view.write(f)
    print("已生成只读 CT 三视图。")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        sys.exit("无法生成本地视图，请检查影像序列、轮廓引用、文件权限和可用内存。")
