"""Reduce an approved synthetic archive once. No inference or tuning here."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import zipfile

import numpy as np

import lattice_analysis_archive as source
import paired
import records
import settings as st
import study_job as sj
from settings import check

# This research fixture contains five synthetic materials and no hospital objects.
# Check this *before* loading any measurement or CT arrays.
SYNTHETIC = "3a990277c17a1a670456810157ee09c67bf5a030ae3c1e04c306475b8ae9ee2e"
SCHEMA = "lattice-precision-input-1"
MAX_REDUCED = 64*1024**2


def digest(data):
    return hashlib.sha256(data).hexdigest()


def encode(obj):
    return (json.dumps(obj, ensure_ascii=False, sort_keys=True, separators=(",", ":"),
                       allow_nan=False)+"\n").encode("utf-8")


def interfaces(material):
    """One layer on each side of each ordered material pair, no duplicate cells."""
    check(material.ndim == 3 and material.dtype == np.dtype("u1"), "需要三维原生材料编号。")
    flattened = material.ravel()
    ids = np.arange(material.size, dtype="i4").reshape(material.shape)
    pieces = {}
    for axis in range(3):
        grid = np.moveaxis(material, axis, 0)
        index = np.moveaxis(ids, axis, 0)
        crossing = grid[:-1] != grid[1:]
        left, right = index[:-1][crossing], index[1:][crossing]
        for a, b in ((left, right), (right, left)):
            codes = flattened[a].astype("i4")*256 + flattened[b]
            for code in np.unique(codes):
                pieces.setdefault(divmod(int(code), 256), []).append(a[codes == code])
    return {key: np.unique(np.concatenate(pieces[key])) for key in sorted(pieces)}


def _region(row):
    role, owner, kind = row["role"], row.get("owner"), row.get("kind")
    if role in ("GTV", "target_union", "OAR"):
        metric = "organ" if role == "OAR" else "target"
        label = "target:all" if role == "target_union" else f"{metric}:{owner}"
    elif role in ("site", "group") and kind in ("core", "inner", "outer", "midpoint"):
        metric = kind
        if role == "group":
            label = f"{kind}:group:{'all' if owner is None else owner}"
        else:
            ball = str(row["a"]) + ("-"+str(row["b"]) if kind == "midpoint" else "")
            label = f"{kind}:site:{ball}"
    else:
        return None
    return dict(id=label, metric=metric, role=role, owner=owner,
                cells=row.get("cells"), grams=row.get("grams"), coverage=row.get("coverage"))


def _line_id(line):
    return f"line:{line.info['a']}-{line.info['b']}"


def _layout(arc, material):
    regions, sites, lines, sides, missing, paths = [], [], [], [], [], []
    for row in arc.record["locations"]:
        meta = _region(row)
        if meta is None:
            continue
        if row["state"] != "full" or not row.get("grams") or row.get("coverage", 1.) < 1.-1e-9:
            missing.append(dict(id=meta["id"], reason="incomplete_region", state=row["state"],
                                coverage=row.get("coverage")))
            continue
        regions.append(meta)
        sites.append(row["index"])
    if not any(r["role"] == "OAR" for r in arc.record["locations"]):
        missing.append(dict(id="organ", reason="no_organ_masks"))
    if not any(r["role"] == "GTV" for r in arc.record["locations"]):
        missing.append(dict(id="target:separate", reason="no_separate_masks"))
    ix = None
    if arc.storage == "standard" and arc.saved:
        ix = sj.array(arc._file(sj.INDEX), (arc.saved,), "<i4")
        check(0 <= ix[0] <= ix[-1] < arc.n and np.all(ix[1:] > ix[:-1]), "保存索引错误。")
    if not arc.paths:
        missing.append(dict(id="line", reason="no_neighbours"))
    for line in arc.paths:
        label = _line_id(line)
        if line.info["state"] != "full":
            missing.append(dict(id=label, reason=line.info["state"]))
        elif not arc.saved:
            missing.append(dict(id=label, reason="no_blocks"))
        elif source._columns(ix, source._support(line.stencil)) is None:
            missing.append(dict(id=label, reason="missing_voxels"))
        else:
            paths.append(line)
    if material is None:
        missing.append(dict(id="interface", reason="no_native_material"))
    else:
        for (a, b), support in interfaces(material).items():
            label = f"interface:{a}>{b}"
            if not arc.saved or source._columns(ix, support) is None:
                missing.append(dict(id=label, reason="no_blocks" if not arc.saved else "missing_voxels"))
                continue
            sides.append(support)
            regions.append(dict(id=label, metric="interface", role="side", owner=None, coverage=1.,
                                cells=len(support), grams=float(arc.mass[support].sum()),
                                material=a, next_to=b))
        if not sides and not any(x["id"].startswith("interface") for x in missing):
            missing.append(dict(id="interface", reason="homogeneous"))
    cells = (np.unique(np.concatenate([source._support(p.stencil) for p in paths])) if paths
             else np.empty(0, dtype="i8"))
    lookup, weights = [], []
    offset = 0
    for line in paths:
        ids, w, _, s, left, gap, right = line.stencil
        loc = np.zeros_like(ids, dtype="i4")
        loc[w > 0] = np.searchsorted(cells, ids[w > 0])
        lookup.append(loc)
        weights.append(w)
        order = gap[np.argsort(np.abs(gap-len(s)//2), kind="stable")]
        lines.append(dict(id=_line_id(line), owner=line.info["owner"], direction=line.info["direction"],
                          offset=offset, samples=len(s), step_mm=line.info["step_mm"],
                          left=left.tolist(), gap=order.tolist(), right=right[::-1].tolist()))
        offset += len(s)
    arrays = dict(mass=arc.mass[cells],
                  lookup=np.vstack(lookup) if lookup else np.empty((0,8), dtype="i4"),
                  weights=np.vstack(weights) if weights else np.empty((0,8)))
    return regions, sites, lines, sides, missing, cells, ix, arrays


def _blocks(arc, ix, cells, sides):
    """Stream once per arm. Retain raw voxel energy for lines, side sums for interfaces."""
    selected = np.zeros((len(arc.parts), len(cells)))
    boundaries = np.zeros((len(arc.parts), len(sides)))
    if not len(cells) and not sides:
        return selected, boundaries, np.empty(0, dtype="<f4")
    check(selected.nbytes+boundaries.nbytes <= MAX_REDUCED, "合成任务降维矩阵超出限额。")
    union = np.unique(np.concatenate([cells, *sides]))
    offsets = np.searchsorted(union, cells)
    side_offsets = [np.searchsorted(union, x) for x in sides]
    columns = source._columns(ix, union)
    check(columns is not None, "缺少完整的计分区域。")
    key = arc.arm + "/" + sj.BLOCKS
    expected = arc.ledger["files"][sj.BLOCKS]
    check(expected == arc.hashes[key], "计分块清单不一致。")
    path = sj.file(arc.root/key, arc.blocks*arc.saved*8)
    spans = []
    for lo in range(0, arc.saved, source.STREAM_VALUES):
        hi = min(lo+source.STREAM_VALUES, arc.saved)
        a, b = np.searchsorted(columns, [lo, hi])
        spans.append(((hi-lo)*8, slice(a,b), columns[a:b]-lo))
    h = hashlib.sha256()
    total = np.zeros(len(union))
    part = np.empty_like(total)
    with path.open("rb") as handle:
        for i, count in enumerate(arc.parts):
            part.fill(0.)
            for _ in range(count):
                for n, window, ids in spans:
                    data = handle.read(n)
                    check(len(data) == n, "逐批数据被截断。")
                    h.update(data)
                    if len(ids):
                        values = np.frombuffer(data, dtype="<f8")[ids]
                        check(np.isfinite(values).all() and np.all(values >= 0), "局部能量记录异常。")
                        part[window] += values
                        total[window] += values
            selected[i] = part[offsets]
            for j, side in enumerate(side_offsets):
                boundaries[i, j] = part[side].sum()
        check(not handle.read(1) and h.hexdigest() == expected, "逐批数据与归档摘要不符。")
    arc.consumed[key] = expected
    arc._verify_selected(union, total)
    return selected, boundaries, arc.dose[cells]


def reduce_archives(arcs, material=None):
    """No protocol parameters here. The same reduced evidence can be reviewed repeatedly."""
    first = arcs[0]
    check(len(arcs) == 1 or len(arcs) == 2, "只可分析单端或匹配双端。")
    if len(arcs) == 2:
        first.check_pair(arcs[1])
    if material is not None:
        check(list(material.shape) == first.record["grid"]["shape"], "材料网格形状不匹配。")
    regions, sites, lines, sides, missing, cells, ix, arrays = _layout(first, material)
    for arc in arcs:
        if arc is not first and ix is not None:
            check(arc.hashes[sj.INDEX] == first.hashes[sj.INDEX], "双端保存范围不一致。")
            arc._file(sj.INDEX)
        values = sj.array(arc.root/arc.arm/sj.SIGNALS, (arc.blocks, len(arc.record["locations"])))
        signals = np.add.reduceat(values[:, sites], np.cumsum((0, *arc.parts[:-1])), axis=0)
        for j, index in enumerate(sites):
            row = arc.record["locations"][index]
            measured = signals[:,j].sum()*(arc.scale/arc.blocks)/row["grams"]
            check(math.isclose(measured, row["stats"][arc.arm]["mean"], rel_tol=1e-11,
                               abs_tol=1e-20), "逐段计分与最终区域均值不符。")
        voxels, edges, final = _blocks(arc, ix, cells, sides)
        arrays[arc.arm+"_voxels"] = voxels
        arrays[arc.arm+"_final"] = final
        arrays[arc.arm+"_signals"] = np.column_stack((signals, edges))
    info = dict(schema=SCHEMA, case_digest=first.case_digest, arms=[a.arm for a in arcs],
                sources={a.arm: a.provenance() for a in arcs}, parts=list(first.parts),
                scale=first.scale, adaptive=bool(first.cfg["adaptive"]),
                photons_per_block=paired.SIZE*st.photons_per_packet(first.cfg["points"]),
                lines=lines, regions=regions, missing=missing)
    validate(info, arrays)
    return info, arrays


def extract(job, phantom, reference=None):
    """Only the approved non-patient research fixture may be exported by this CLI."""
    case = Path(phantom)
    manifest = records.regular(case/"case.json")
    check(source._sha(manifest) == SYNTHETIC, "仅允许指定的非患者合成体模。")
    for root in [job] + ([reference] if reference is not None else []):
        version = st.read(records.regular(Path(root)/"version.json"))
        check(version.get("case_digest") == SYNTHETIC, "归档不属于指定合成体模。")
    arc = source.Archive(job)
    arcs = [arc]
    if reference is not None:
        check(arc.cfg["engine"] == "gpu", "只为单端 GPU 记录另配参考。")
        arcs.append(source.Archive(reference, "cpu"))
    elif arc.cfg["engine"] == "pair":
        arcs.append(source.Archive(job, "cpu"))
    check(all(a.case_digest == SYNTHETIC for a in arcs), "合成体模签名不符。")
    meta = st.read(manifest)
    grid = arc.record["grid"]
    material = None
    if grid.get("native") and grid.get("full") and grid["shape"] == meta["ct"]:
        check(grid["geometry_sha256"] == meta["geometry_sha256"], "原生材料与剂量几何不符。")
        file = records.regular(case/"ct-material.u8")
        check(source._sha(file) == meta["hashes"][file.name], "原生材料摘要不符。")
        material = sj.array(file, tuple(meta["ct"]), "u1")
    info, arrays = reduce_archives(arcs, material)
    info["material_sha256"] = meta["hashes"]["ct-material.u8"] if material is not None else None
    return info, arrays


def validate(info, arrays):
    check(info["schema"] == SCHEMA and info["arms"] in (["gpu"], ["cpu"], ["gpu","cpu"]),
          "降维文件的计算端无效。")
    parts = info["parts"]
    check(parts and all(type(n) is int and n > 0 for n in parts) and
          type(info["photons_per_block"]) is int and info["photons_per_block"] > 0 and
          type(info["adaptive"]) is bool and math.isfinite(info["scale"]) and info["scale"] > 0,
          "分段或剂量换算无效。")
    n, regions, mass = len(parts), info["regions"], arrays["mass"]
    check(mass.ndim == 1 and np.all(mass > 0) and
          all(r["grams"] > 0 and math.isfinite(r["grams"]) for r in regions), "质量无效。")
    check(len({r["id"] for r in regions}) == len(regions), "统计位置重复。")
    check(len({r["id"] for r in info["lines"]}) == len(info["lines"]), "近邻连线重复。")
    count = 0
    for line in info["lines"]:
        check(line["offset"] == count and all(line[k] and min(line[k]) >= 0 and
              max(line[k]) < line["samples"] for k in ("left","right","gap")), "峰谷搜索范围错误。")
        count += line["samples"]
    idx, weights = arrays["lookup"], arrays["weights"]
    check(idx.shape == weights.shape == (count,8) and np.issubdtype(idx.dtype, np.integer)
          and (not idx.size or idx.max() < len(mass))
          and np.allclose(weights.sum(axis=1), 1., rtol=0, atol=1e-12), "插值权重或索引无效。")
    for arm in info["arms"]:
        check(arrays[arm+"_signals"].shape == (n,len(regions)) and
              arrays[arm+"_voxels"].shape == (n,len(mass)) and
              arrays[arm+"_final"].shape == mass.shape and
              info["sources"][arm]["photons"] == sum(parts)*info["photons_per_block"],
              "降维能量与分段记录不匹配。")
    check(all(np.isfinite(a).all() and np.all(a >= 0) for a in arrays.values()), "降维数据无效。")


def save(directory, info, arrays):
    check(info["case_digest"] == SYNTHETIC, "只允许保存本轮合成数据。")
    validate(info, arrays)
    directory = Path(directory)
    directory.mkdir(parents=True)
    path = directory/"samples.npz"
    with path.open("xb") as f:
        np.savez_compressed(f, **arrays)
    (directory/"inputs.json").write_bytes(encode(dict(info, samples_sha256=source._sha(path))))


def load(directory):
    directory = Path(directory)
    info = st.read(records.regular(directory/"inputs.json"))
    path = records.regular(directory/"samples.npz")
    check(info["case_digest"] == SYNTHETIC and info["samples_sha256"] == source._sha(path),
          "合成证据摘要不符。")
    with zipfile.ZipFile(path) as f:
        check(sum(entry.file_size for entry in f.infolist()) <= MAX_REDUCED, "降维档案超出限额。")
    with np.load(path, allow_pickle=False) as entries:
        arrays = {key: entries[key] for key in entries.files}
    validate(info, arrays)
    return info, arrays
