"""Immutable, verified RTSTRUCT masks and point ownership for native CT.

Public filenames depend only on an ordinal. Names from the structure set are
display labels only. The historic gtv.bits is always the target union.
"""
from __future__ import annotations

import csv
import hashlib
import math
import re

import geometry as geo
import settings as st

check = geo.check


def names(text):
    """Read the optional semicolon-separated fields in the desktop importer."""
    return [s.strip() for s in re.split("[;；]", text) if s.strip()]


def selection(primary, targets, organs):
    pairs = [("GTV", primary)] + [("GTV", n) for n in targets] + [("OAR", n) for n in organs]
    check(all(type(s) is str and 1 <= len(s.strip()) <= 64 and s.strip().isprintable()
              for _, s in pairs), "轮廓名称须为一至六十四个可见字符。")
    check(len({name.strip().casefold() for _, name in pairs}) == len(pairs),
          "靶区和器官列表中有重复的轮廓名称。")
    return [(kind, label.strip()) for kind, label in pairs]


def path(directory, index):
    return directory / f"roi-{index:04d}.bits"


def point_hints(file):
    """Optional explicit GTV=name in the FCSV desc column resolves overlaps."""
    lines = file.read_text(encoding="utf-8-sig").splitlines()
    header = next((s for s in lines if re.match(r"^#\s*columns\s*=", s, re.I)), "")
    cols = [s.strip().lower() for s in header.partition("=")[2].split(",")]
    desc = cols.index("desc") if "desc" in cols else None
    hints = []
    for row in csv.reader(lines):
        if not row or row[0].startswith("#"):
            continue
        note = row[desc].strip() if desc is not None and len(row)>desc else ""
        hints.append(note.partition("=")[2].strip() if note[:4].upper()=="GTV=" else "")
    return hints


def assign(entries, members, hints):
    check(len(hints) == len(members), "球心表和靶区归属数量不同。")
    result = []
    for i, (options, hint) in enumerate(zip(members, hints), 1):
        check(options, f"第 {i} 个球心不在任何选中靶区内。")
        if hint:
            options = [j for j in options if entries[j]["name"].casefold() == hint.casefold()]
            check(options, f"第 {i} 个球心的指定靶区没有覆盖该球心。")
        check(len(options) == 1, f"第 {i} 个球心位于重叠靶区，请在球心表的 desc 列填写 GTV=靶区名称。")
        result.append(options[0])
    return result


def build(scan, model, views, grid, points, landmarks, primary_mask, primary_contours,
          primary_name, targets, organs):
    """Rasterize the same referenced slices as the primary mask, one ROI at a time."""
    import numpy as np
    import anatomy
    requested = selection(primary_name, targets, organs)
    descriptors, buffers = [], []
    union = np.zeros_like(primary_mask)
    members = [[] for _ in points]
    idx = geo.index_of(grid, np.asarray(points).reshape(-1,3))
    ref_idx = np.asarray([[int(np.argmin(abs(axis-pos))) for axis, pos in zip(scan.axes,
                           geo.rel_to_lps(grid, point))] for point in points])
    for number, (role, name) in enumerate(requested):
        inner_slices = []
        if number == 0:
            source, outlines = primary_mask, primary_contours
        else:
            outlines = scan.contours(name, native=True, role=role)
            source = anatomy.check_roi(scan, outlines, inner_slices=inner_slices if role == "OAR" else None)
        mask = source[views[::-1]].transpose(2, 1, 0)
        n, total = int(np.count_nonzero(mask)), int(np.count_nonzero(source))
        if role == "GTV":
            check(n == total and all(model.z[0] <= outline[:,2].min() and
                  outline[:,2].max() <= model.z[-1] for _, outline in outlines),
                  "建模影像未覆盖完整靶区。")
            union |= source
            for i, inside in enumerate(mask[tuple(idx.T)]):
                if inside and source[tuple(ref_idx[i, ::-1])]:
                    members[i].append(number)
        packed = np.packbits(mask.ravel(), bitorder="little").tobytes()
        descriptors.append(dict(name=name, role=role, index=number, voxels=n,
                                original_voxels=total, contours=len(outlines),
                                format=scan.roi_type, sha256=hashlib.sha256(packed).hexdigest()))
        if role == "OAR":
            faces = scan_edges(source)
            if faces:
                descriptors[-1]["scan_edges"] = faces
            if inner_slices:
                descriptors[-1]["inner_slices"] = sorted(inner_slices)
        buffers.append(packed)
    owners = assign(descriptors, members, point_hints(landmarks) if landmarks is not None else [])
    return union, dict(schema=1, geometry_sha256=geo.sha256(grid), items=descriptors,
                       owners=owners), buffers


def scan_edges(source):
    """Report occupied faces of the original ZYX mask, before model or dose cropping."""
    return [face for face, plane in (
        ("z_min", source[0]), ("z_max", source[-1]),
        ("x_min", source[:, :, 0]), ("x_max", source[:, :, -1]),
        ("y_min", source[:, 0, :]), ("y_max", source[:, -1, :])) if plane.any()]


def contour_notes(entry):
    """Optional original-scan facts, independent of model and scoring coverage."""
    return {key:entry[key] for key in ("scan_edges", "inner_slices") if key in entry}


def write(directory, buffers):
    for index, data in enumerate(buffers):
        st.write(path(directory, index), data)


def read_mask(directory, g, entry):
    import numpy as np
    file = path(directory, entry["index"])
    check(file.is_file() and not file.is_symlink() and file.stat().st_size == geo.mask_bytes(g),
          "轮廓文件缺失或尺寸改变。")
    payload = file.read_bytes()
    check(hashlib.sha256(payload).hexdigest() == entry["sha256"], "轮廓文件摘要不一致。")
    n = geo.count(g)
    if n % 8:
        check(payload[-1] >> (n % 8) == 0, "轮廓填充位非零。")
    bits = np.unpackbits(np.frombuffer(payload, dtype="u1"), bitorder="little", count=n)
    mask = bits.view(bool).reshape(geo.shape(g))
    check(int(mask.sum()) == entry["voxels"], "轮廓体素数发生改变。")
    return mask


def verify(directory, g, group, points, union):
    import numpy as np
    check(type(group) is dict and group.get("schema") == 1 and
          g["kind"] == geo.KIND_NATIVE and group.get("geometry_sha256") == geo.sha256(g),
          "轮廓与原生 CT 坐标不一致。")
    entries, owners = group.get("items"), group.get("owners")
    check(type(entries) is list and len(entries) >= 2 and all(type(e) is dict for e in entries)
          and entries[0].get("role") == "GTV", "轮廓列表无效。")
    n_targets = sum(e.get("role") == "GTV" for e in entries)
    check(type(owners) is list and len(owners) == len(points) and
          all(type(v) is int and 0 <= v < n_targets for v in owners), "球心与靶区归属不符。")
    expected = selection(entries[0].get("name"), [e.get("name") for e in entries[1:n_targets]],
                         [e.get("name") for e in entries[n_targets:]])
    combined = np.zeros(geo.shape(g), dtype=bool)
    indices = geo.index_of(g, points)
    for i, (entry, (role, label)) in enumerate(zip(entries, expected)):
        check(type(entry.get("index")) is int and entry["index"] == i and
              (entry.get("role"), entry.get("name")) == (role, label)
              and entry.get("format") in ("CLOSED_PLANAR", "CLOSEDPLANAR_XOR")
              and all(type(entry.get(k)) is int for k in ("contours", "voxels", "original_voxels"))
              and entry["contours"] >= 2 and entry["original_voxels"] > 0 and
              0 <= entry["voxels"] <= entry["original_voxels"] <= math.prod(g["source_shape"]),
              "轮廓元数据不完整或顺序异常。")
        if "scan_edges" in entry:
            faces = entry["scan_edges"]
            check(role == "OAR" and type(faces) is list and faces and
                  all(f in ("z_min", "z_max", "x_min", "x_max", "y_min", "y_max") for f in faces)
                  and len(set(faces)) == len(faces), "轮廓边界记录异常。")
        if "inner_slices" in entry:
            levels = entry["inner_slices"]
            check(role == "OAR" and entry["format"] == "CLOSED_PLANAR" and
                  type(levels) is list and levels and
                  all(type(z) is int and 1 <= z <= g["source_shape"][2] for z in levels)
                  and sorted(set(levels)) == levels, "轮廓内圈记录异常。")
        mask = read_mask(directory, g, entry)
        if "scan_edges" in entry and tuple(g["source_shape"]) == mask.shape:
            check(scan_edges(mask.T) == entry["scan_edges"], "轮廓边界与掩膜不一致。")
        if role == "GTV":
            check(entry["voxels"] == entry["original_voxels"] and
                  all(mask[tuple(indices[j])] for j, owner in enumerate(owners) if owner == i),
                  "靶区裁剪不完整或没有覆盖所属球心。")
            combined |= mask
    check(np.array_equal(union, combined), "靶区并集与逐个轮廓不一致。")


def point_groups(group):
    if group and sum(e["role"] == "GTV" for e in group["items"]) > 1:
        return list(group["owners"])
    return None


def fraction(g, spec, entry, mask, *, stable=True):
    """Reference coverage includes any original OAR outside a cropped model."""
    import dosegrid
    local = dosegrid.coverage(g, spec, mask, stable=stable)
    captured = entry["voxels"]/entry["original_voxels"]
    actual = captured*(local["fraction"] or 0.)
    state = "full" if actual == 1 else "partial" if actual > 0 else "unscored"
    return dict(state=state, fraction=actual, ct_fraction=captured)


def preview(directory, g, spec, group):
    return [dict(name=e["name"], role=e["role"], **contour_notes(e),
                 **fraction(g, spec, e, read_mask(directory, g, e))) for e in group["items"]]


def public(group):
    """Return no scan paths or DICOM identifiers to the local workbench."""
    if not group:
        return []
    return [dict(name=e["name"], role=e["role"], index=e["index"], **contour_notes(e),
                 points=[i+1 for i, t in enumerate(group["owners"]) if t == e["index"]],
                 ct_fraction=e["voxels"]/e["original_voxels"]) for e in group["items"]]


def target_statistics(group, devices, records, energies, common_packets):
    """Recompute batch means and paired errors from the sites of each GTV."""
    import numpy as np
    import paired
    entries = {a: dict(devices[a], gtv=None) for a in devices}
    result = []
    for target in public(group):
        if target["role"] != "GTV":
            continue
        indices = [j for j, row in enumerate(records)
                   if group["owners"][row["a"]-1] == target["index"]]
        rows = [records[j] for j in indices]
        check(all(not r["b"] or group["owners"][r["b"]-1] == target["index"]
                  for r in rows), "出现跨靶区的内部中点。")
        stats = None
        if indices:
            local = {a: np.asarray(matrix)[:, indices] for a, matrix in energies.items()}
            stats, _ = paired.summarize(entries, rows, local, common_packets)
        result.append(dict(index=target["index"], points=target["points"],
                           midpoints=sum(r["kind"] == 3 for r in rows), statistics=stats))
    return result


def _volume_prefix(vol):
    """In-place pairwise prefix sums. The input is a private, dose-ordered copy."""
    import numpy as np
    # Reduce adjacent pairs, then fill the missing prefixes from large to
    # small strides. Each prefix has logarithmic summation depth, with O(n)
    # total additions and no extra ROI-sized scratch arrays.
    step = 1
    while 2*step <= vol.size:
        vol[2*step-1::2*step] += vol[step-1:-step:2*step]
        step *= 2
    while step > 1:
        step //= 2
        vol[3*step-1::2*step] += vol[2*step-1:-step:2*step]
    # Independent rounding of nearly equal prefixes may differ by one ulp.
    return np.maximum.accumulate(vol, out=vol)


def dose_stats(dose, mass, volume=None, *, stable=True):
    """D(p) is the highest dose reached by at least p% of the covered volume.

    The 101 cumulative DVH samples use integer volume percentages. Native
    cells have equal volume. A partial independent cell contributes only its
    intersection with the ROI, assuming uniform dose inside the dose cell.
    """
    import numpy as np
    values = np.asarray(dose, dtype="f8").ravel()
    grams = np.asarray(mass, dtype="f8").ravel()
    check(grams.size == values.size and values.size > 0 and np.isfinite(values).all()
          and np.min(values) >= 0 and np.isfinite(grams).all() and np.min(grams) > 0,
          "计分范围内剂量或质量无效。")
    mean = float(np.sum(values*grams) / grams.sum())
    level = np.arange(101, dtype="i8")
    if volume is not None:
        vol = np.asarray(volume, dtype="f8").ravel()
        check(vol.size == values.size and np.isfinite(vol).all() and np.min(vol) > 0,
              "计分范围内的相交体积无效。")
    if volume is None or (stable and np.min(vol) == np.max(vol)):
        # Equal-volume cells use exact integer ranks, even for a custom ROI.
        volume_mean = float(values.mean())
        sorted_dose = np.sort(values)[::-1]
        index = np.maximum(0, (level * values.size + 99)//100 - 1)
    else:
        volume_mean = float(np.sum(values*vol) / vol.sum())
        order = np.argsort(values, kind="stable")[::-1]
        sorted_dose = values[order]
        cumulative = _volume_prefix(vol[order]) if stable else np.cumsum(vol[order], dtype="f8")
        threshold = level * (cumulative[-1] / 100.)
        # Do not drop an entire cell over roundoff at an exact step.
        index = np.searchsorted(cumulative, threshold * (1. - 1.e-12), side="left")
        index[-1] = values.size-1
    dvh = sorted_dose[index].tolist()
    return dict(mean=mean, volume_mean=volume_mean, rse=None, d2=dvh[2], d50=dvh[50],
                d95=dvh[95], d98=dvh[98], dvh=dvh)


def analyze(root, case, group, g, density, devices, independent=None):
    """Compute ROI results from the same immutable maps used for verification."""
    import numpy as np
    import dosegrid
    stable = dosegrid.volume_v2(root)
    native = dosegrid.describe(g, {"spacing_mm": "native"})
    specs = {"native": native}
    if independent is not None:
        specs["independent"] = independent["grid"]
    result = []
    for entry in group["items"]:
        mask = read_mask(case, g, entry)
        reference_volume = entry["original_voxels"]*geo.voxel_volume(g)
        record = dict(name=entry["name"], role=entry["role"], index=entry["index"],
                      original_ml=reference_volume*.001, **contour_notes(entry))
        for key, spec in specs.items():
            status = fraction(g, spec, entry, mask, stable=stable)
            covered = reference_volume*status["fraction"]
            row = dict(**status, covered_ml=covered*.001, grams=0., arms={a: None for a in devices})
            record[key] = row
            if status["state"] == "unscored":
                continue
            if spec["native"]:
                selected = mask
                volumes = None
                masses = density[mask]*(geo.voxel_volume(g)*.001)
            else:
                overlap = dosegrid.integrate(g, spec, mask, stable=stable)
                selected = overlap > 0
                volumes = overlap[selected]
                del overlap
                check(math.isclose(float(volumes.sum()), covered, rel_tol=1.e-9, abs_tol=1.e-9),
                      "轮廓交叠体积与计分覆盖率不一致。")
                masses = dosegrid.integrate(g, spec, density*mask, stable=stable)[selected]*.001
            row["grams"] = float(masses.sum())
            for arm in devices:
                file = root / (arm+".f32") if key == "native" else root / arm / "dose-grid.f32"
                data = np.memmap(file, mode="r", dtype="<f4", shape=tuple(spec["shape"]))
                row["arms"][arm] = dose_stats(data[selected], masses, volumes, stable=stable)
                del data
            del selected, volumes, masses
        result.append(record)
    return result
