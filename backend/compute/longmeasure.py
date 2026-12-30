"""Combine independently seeded, fully audited transport segments.

Every checkpoint is a new directory. The caller commits it only on success.
Retain one double-precision energy grid per arm plus a compact ledger:
scores.f64 is row-major, one row per *50 packets*, columns ordered as the
locations in measurement.json (and finally GTV for CT), units MeV per block.
packets.u64 contains the original per-packet source fingerprints. Both are
little-endian. Never estimate uncertainty from averaged segment doses.
"""
from __future__ import annotations

from copy import deepcopy
import csv
import hashlib
import math
import os
import shutil

import numpy as np

import geometry as geo
import measure
import paired
import settings as st
from settings import check, read, sha, write


LEDGER = ("scores.f64", "packets.u64", "segments.json", "proof.txt")
ENERGY = "energy.f64"
SECONDARY = "dose-grid-energy.f64"
SCHEMA = 1


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def _folder(root, arm):
    path = root / arm
    check(path.is_dir() and not path.is_symlink() and path.resolve().parent == root.resolve(),
          "计算引擎目录已改变。")
    return path


def _file(path, size=None):
    check(path.is_file() and not path.is_symlink() and path.resolve().parent == path.parent.resolve()
          and (size is None or path.stat().st_size == size), "累计计算文件缺失或长度异常。")
    return path


def _copy(source, dest, tail=None):
    with dest.open("xb") as out:
        if source is not None:
            with _file(source).open("rb") as src:
                shutil.copyfileobj(src, out, 1024 * 1024)
        if tail is not None:
            out.write(tail)


def _sum_grid(dest, segment, old, expected, g, *, size=None):
    """One pass in small slices. Never write to the previous checkpoint."""
    if size is None:
        size = geo.energy_bytes(g)
    part = hashlib.sha256()
    total = hashlib.sha256()
    with _file(segment, size).open("rb") as src, dest.open("xb") as out:
        previous = _file(old, size).open("rb") if old else None
        try:
            for start in range(0, size, 8 * 1024**2):
                length = min(size - start, 8 * 1024**2)
                values = np.fromfile(src, dtype="<f8", count=length // 8)
                check(values.nbytes == length, "能量分段未完整读入。")
                part.update(values)
                if previous:
                    values += np.fromfile(previous, dtype="<f8", count=length // 8)
                check(np.isfinite(values).all() and values.min() >= 0., "累计能量网格无效。")
                total.update(values)
                out.write(values)
        finally:
            if previous:
                previous.close()
    check(part.hexdigest() == expected, "分段能量在复核后改变。")
    return total.hexdigest()


def _block_data(folder, cfg, result, arm):
    """Extract double scores from a segment after measure.evaluate audited it."""
    device = result["devices"][arm]
    n = device["blocks"]
    nsites = 3 * len(cfg["points"])
    rows = result["locations"]
    scores = np.empty((n, len(rows) + int(bool(result["case"]))), dtype="<f8")
    for first, count, filename in ((0, nsites, "site-blocks.csv"),
                                   (nsites, len(rows)-nsites, "midpoint-blocks.csv")):
        with _file(folder / filename).open(encoding="utf-8-sig", newline="") as stream:
            cumulative = np.fromiter((float(r["cumulative_MeV"]) for r in csv.DictReader(stream)),
                                     dtype="<f8").reshape(n, count)
        scores[:, first:first+count] = np.diff(cumulative, axis=0, prepend=0.)
    if result["case"]:
        scores[:, -1] = device["gtv"]["blocks_mev"]
    direct = scores[:, :len(rows)]
    measure.close(direct.sum(axis=0), [r[arm]["mev"] for r in rows], "分段局部读数发生变化。")
    positive = direct.mean(axis=0) > 0
    if positive.any():
        measure.close(measure.batch_rse(direct[:, positive]),
                      [r[arm]["rse"] for r, ok in zip(rows, positive) if ok],
                      "分段局部误差发生变化。", rtol=2.e-7, atol=1.e-9)
    return scores


def _append(work, previous, segment, cfg, result, arm, g):
    src = _folder(segment, arm)
    prior = _folder(previous, arm) if previous else None
    folder = work / arm
    folder.mkdir()
    info = deepcopy(result["devices"][arm])
    proof = _file(src / "proof.txt")
    check(not prior or sha(prior / "proof.txt") == sha(proof), "分段计算程序或运行库发生变化。")
    _copy(proof, folder / "proof.txt")
    geometry_file = src / "ct-geometry.json"
    if geometry_file.exists():
        measure.check_ct_geometry(src, g)
        _copy(geometry_file, folder / "ct-geometry.json")
    scores = _block_data(src, cfg, result, arm)
    hashes = np.array(paired.read_packets(src, info), dtype="<u8")
    _copy(prior / "scores.f64" if prior else None, folder / "scores.f64", scores)
    _copy(prior / "packets.u64" if prior else None, folder / "packets.u64", hashes)
    if info["gtv"]:
        del info["gtv"]["blocks_mev"]
    items = read(prior / "segments.json") if prior else []
    items.append(dict(seed=result["config"]["seed"], device=info,
                      scores_sha256=_digest(scores), source_sha256=_digest(hashes),
                      proof_sha256=sha(proof), measurement_sha256=sha(segment / "measurement.json")))
    if "dose_grid" in cfg:
        import dosegrid
        plan = dosegrid.describe(g, cfg["dose_grid"])
        extra = result["independent_grid"]
        check(extra["grid"] == plan == read(_file(src / "dose-grid.json")),
              "分段的独立网格规格改变。")
        _copy(src / "dose-grid.json", folder / "dose-grid.json")
        part = extra["arms"][arm]
        cells = math.prod(plan["shape"])
        digest = _sum_grid(folder / SECONDARY, src / SECONDARY, prior / SECONDARY if prior else None,
                           part["energy_sha256"], g, size=8*cells)
        items[-1]["independent"] = dict(cells=cells, mev=part["mev"], unscored=part["unscored_mev"],
                                        part_sha256=part["energy_sha256"], cumulative_sha256=digest)
    write(folder / "segments.json", items)
    return _sum_grid(folder / ENERGY, src / ENERGY, prior / ENERGY if prior else None,
                     info["energy_sha256"], g)


def _read_scores(folder, n, width):
    path = _file(folder / "scores.f64", n * width * 8)
    values = np.fromfile(path, dtype="<f8").reshape(n, width)
    check(np.isfinite(values).all() and values.min() >= -1.e-9, "累计逐批能量无效。")
    return values


def read_increments(root, arm, measurement):
    """Return audited per-location increments in MeV, excluding the GTV column."""
    n = measurement["devices"][arm]["blocks"]
    width = len(measurement["locations"])
    return _read_scores(_folder(root, arm), n, width + int(bool(measurement["case"])))[:, :width]


def _read_arm(root, arm, cfg, width, plan):
    folder = _folder(root, arm)
    proof = sha(_file(folder / "proof.txt"))
    entries = read(_file(folder / "segments.json"))
    check(isinstance(entries, list) and 0 < len(entries) <= len(plan), "累计分段个数异常。")
    packet_count = sum(plan[:len(entries)])
    scores = _read_scores(folder, packet_count // paired.SIZE, width)
    packets = np.fromfile(_file(folder / "packets.u64", packet_count * 8), dtype="<u8")
    per_packet = st.photons_per_packet(cfg["points"])
    start = 0
    seeds, sources = set(), set()
    devices = []
    for index, entry in enumerate(entries):
        part = entry["device"]
        if arm=="gpu":
            flight=part.get("flight",{"mode":"standard"})
            check(flight["mode"]==st.flight(cfg), "各段光子追踪模式必须与任务一致。")
            if flight["mode"]=="woodcock":
                check(all(type(flight[k]) is int and flight[k]>=0 for k in ("real","exits","nulls"))
                      and flight["real"]>0, "分段 Woodcock 计数无效。")
        count = plan[index]
        seed = entry["seed"]
        check(seed == st.segment_config(cfg, index)["seed"] and seed not in seeds and
              entry["proof_sha256"] == proof and entry["source_sha256"] not in sources and
              part["packets"] == count and part["blocks"] * paired.SIZE == count and
              part["photons"] == per_packet * count and part["met"] is None and
              bool(part["gtv"]) == (cfg["phantom"] == "case"),
              "累计分段种子、样本、运行库或光子计数不符。")
        seeds.add(seed)
        sources.add(entry["source_sha256"])
        end = start + count
        blocks = scores[start // paired.SIZE:end // paired.SIZE]
        hashes = packets[start:end]
        check(_digest(blocks) == entry["scores_sha256"] and
              _digest(hashes) == entry["source_sha256"] and hashes.min() > 0,
              "累计逐批读数或入射样本已改变。")
        value = paired.INITIAL
        for h in hashes.tolist():
            value = ((value ^ h) * paired.PRIME) & paired.MASK
        check(str(value) == part["source_hash"], "分段入射样本摘要错误。")
        if part["gtv"]:
            measure.close(blocks[:, -1].sum(), part["gtv"]["mev"], "肿瘤逐批能量不匹配。")
        if devices:
            base = devices[0]
            check(all(part.get(k) == base.get(k) for k in
                      ("device", "cut_and_materials", "ct_navigation"))
                  and all((k in part) == (k in base) for k in
                          ("device_dose", "charged_boundary", "photoelectric")),
                  "累计任务中途改变了设备、材料或物理设置。")
        devices.append(part)
        start = end
    return devices, scores, _digest(packets)


def _max_error(err):
    return float(np.max(err)) if np.isfinite(err).all() else None


def _statistics(scores, plan, samples, per_packet):
    """One linear pass over the ledger. Chan's merged moments preserve precision."""
    width = len(samples)
    masks = [np.array([meta["kind"] == k for meta, _ in samples]) for k in range(4)]
    masses = np.array([meta["grams"] for meta, _ in samples])
    mass = np.array([masses[mask].sum() for mask in masks])
    states = []
    seen = 0
    for count in plan:
        n = count // paired.SIZE
        chunk = scores[seen:seen+n]
        local = chunk[:, :width]
        gross = [local[:, mask].sum(axis=1) for mask in masks]
        values = np.column_stack((local, *gross, chunk[:, width:]))
        avg = values.mean(axis=0)
        ss = np.square(values - avg).sum(axis=0)
        if seen:
            delta = avg - mean
            ss += m2 + np.square(delta) * (seen*n/(seen+n))
            avg = mean + delta * (n/(seen+n))
        seen += n
        mean, m2 = avg, ss
        error = np.divide(np.sqrt(m2 / (seen * (seen-1))), mean,
                          out=np.full_like(mean, np.nan), where=mean > 0.)
        factor = st.DOSE_FACTOR * .001 / (paired.SIZE*per_packet)
        regional = error[width:] if mass[3] else np.delete(error[width:], 3)
        states.append(dict(local=_max_error(error[:width]), regional=_max_error(regional),
                           core=float(mean[width] * factor / mass[0]),
                           mid=float(mean[width+3] * factor / mass[3]) if mass[3] else None))
    return states, error


def _status(cfg, plan, states):
    primary = "gpu" if "gpu" in states else "cpu"
    streak = 0
    packets = 0
    for j, size in enumerate(plan):
        check(not cfg["adaptive"] or streak < 2, "达到统计目标后出现了额外分段。")
        packets += size
        def maximum(name):
            values = [rows[j][name] for rows in states.values()]
            return max(values) if None not in values else None
        local, regional = maximum("local"), maximum("regional")
        passed = (packets >= 600 and regional is not None and local is not None
                  and regional <= st.REGION_BP/10000 and local <= st.LOCAL_BP/10000)
        streak = streak+1 if passed else 0
    row = states[primary][-1]
    return dict(packets=packets, photons=packets * st.photons_per_packet(cfg["points"]),
                segments=len(plan), blocks=packets // paired.SIZE, met=streak >= 2, streak=streak,
                core=row["core"], mid=row["mid"], ratio=row["core"]/row["mid"] if row["mid"] and row["mid"] > 0 else None,
                local_rse=local, worst_rse=local, regional_rse=regional, region_rse=regional)


def _ledger(root, cfg, samples):
    plan = st.segment_plan(cfg)
    arms = st.modes(cfg)
    ledgers, states = {}, {}
    for arm in arms:
        items, scores, source = _read_arm(root, arm, cfg, len(samples) + int(cfg["phantom"]=="case"), plan)
        n = len(items)
        if ledgers:
            other = ledgers[arms[0]]
            check(other[2] == source and [s["input_kev"] for s in items] ==
                  [s["input_kev"] for s in other[0]], "各段 GPU 和 CPU 的入射样本不同。")
        states[arm], errors = _statistics(scores, plan[:n], samples, st.photons_per_packet(cfg["points"]))
        ledgers[arm] = items, scores, source, errors
    return ledgers, _status(cfg, plan[:n], states)


def _context(cases, cfg):
    cfg = st.validated(cfg, cases)
    check(st.is_long(cfg), "请使用累计任务设置。")
    case = measure.checked_case(cases, cfg)
    grid, region, g = measure.geometry(cfg, case)
    density = measure.Density(grid, case)
    samples = measure.slots(cfg["points"], grid, region, g, cfg.get("point_targets"), density)
    return cfg, case, grid, region, samples, g


def _secondary_totals(folder, spec, count):
    """Verify the independent direct tally from committed per-segment energy (MeV)."""
    entries = read(_file(folder / "segments.json"))
    cells = math.prod(spec["shape"])
    check(len(entries) == count and count > 0 and read(_file(folder / "dose-grid.json")) == spec,
          "累计独立网格的分段数量或几何不符。")
    energies, outside = [], []
    for e in entries:
        data = e.get("independent")
        check(isinstance(data, dict) and data["cells"] == cells, "独立网格分段账目缺失。")
        a, b = data["mev"], data["unscored"]
        check(all(math.isfinite(v) and v >= 0 for v in (a,b)) and (not spec["full"] or b == 0.)
              and math.isclose(a+b, e["device"]["total_mev"], rel_tol=1.e-8),
              "分段的独立计分与原生能量账目不一致。")
        energies.append(a)
        outside.append(b)
    check(entries[0]["independent"]["part_sha256"] == entries[0]["independent"]["cumulative_sha256"],
          "独立网格首段摘要不符。")
    digest = sha(_file(folder / SECONDARY, 8*cells))
    check(digest == entries[-1]["independent"]["cumulative_sha256"], "独立网格累计能量已改变。")
    return dict(dose_grid_cells=cells, deposited_MeV=math.fsum(energies),
                unscored_MeV=math.fsum(outside), energy_sha256=digest)


def _checkpoint(work, cfg, case, state, g, grids=None):
    files = {}
    for arm in st.modes(cfg):
        folder = _folder(work, arm)
        for name in LEDGER:
            files[arm + "/" + name] = sha(_file(folder / name))
        path = _file(folder / ENERGY, geo.energy_bytes(g))
        files[arm + "/" + ENERGY] = grids[arm] if grids else sha(path)
        if "dose_grid" in cfg:
            import dosegrid
            tally = _secondary_totals(folder, dosegrid.describe(g, cfg["dose_grid"]), state["segments"])
            files[arm + "/" + SECONDARY] = tally["energy_sha256"]
            files[arm + "/dose-grid.json"] = sha(_file(folder / "dose-grid.json"))
        geometry_file = folder / "ct-geometry.json"
        if geometry_file.exists():
            files[arm + "/ct-geometry.json"] = sha(_file(geometry_file))
    return dict(schema=SCHEMA, version=st.VERSION, config_sha256=_digest(st.canonical(cfg)),
                case_digest=sha(case / "case.json") if case else None,
                geometry_sha256=geo.sha256(g), files=files, **state)


def _verify(work, cfg, case, samples, g):
    saved = read(_file(work / "checkpoint.json"))
    _, state = _ledger(work, cfg, samples)
    check(saved == _checkpoint(work, cfg, case, state, g), "累计检查点与输入或文件不一致。")
    return saved


def verify_checkpoint(work, cases, cfg):
    cfg, case, _, _, samples, g = _context(cases, cfg)
    return _verify(work, cfg, case, samples, g)


def add(work, cases, cfg, segment, result, previous=None):
    """Create a checkpoint without replacing or removing the committed one."""
    cfg, case, _, _, samples, g = _context(cases, cfg)
    prior = _verify(previous, cfg, case, samples, g) if previous else None
    index = prior["segments"] if prior else 0
    check(not (prior and cfg["adaptive"] and prior["met"]), "累计任务已达统计目标。")
    part = st.segment_config(cfg, index)
    check(result["version"] == st.VERSION and result["config"] == part and
          read(_file(segment / "request.json")) == part and
          read(_file(segment / "measurement.json")) == result and
          set(result["devices"]) == set(st.modes(cfg)) and part["save_grid"] and not part["adaptive"],
          "分段模拟版本、参数或读数与累计任务不匹配。")
    check(len(result["locations"]) == len(samples) and all(
          all(row[k] == v for k, v in meta.items()) for row, (meta, _) in zip(result["locations"], samples)),
          "累计任务的取样位置或质量改变。")
    if case:
        check(result["case"]["case_digest"] == sha(case / "case.json"), "分段使用的影像发生变化。")
    work.mkdir(exist_ok=True)
    grids = {arm: _append(work, previous, segment, cfg, result, arm, g) for arm in st.modes(cfg)}
    _, state = _ledger(work, cfg, samples)
    saved = _checkpoint(work, cfg, case, state, g, grids)
    write(work / "checkpoint.json", saved)
    return saved


def _aggregate(ledger, state, cfg, samples, grid, region, g, density=None):
    if density is None:
        density = measure.Density(grid)
    items, scores, source, errors = ledger
    entry = deepcopy(items[0])
    for field in ("packets", "photons", "blocks", "hits", "input_kev", "steps", "iterations"):
        if entry[field] is not None:
            entry[field] = sum(item[field] for item in items)
    entry["total_mev"] = math.fsum(item["total_mev"] for item in items)
    for field in ("material_mev", "medium_mev", "interactions"):
        if entry.get(field) is not None:
            entry[field] = [sum(v) for v in zip(*(item[field] for item in items), strict=True)]
    if entry.get("flight",{}).get("mode")=="woodcock":
        for k in ("real","exits","nulls"):
            entry["flight"][k]=sum(item["flight"][k] for item in items)
    if "photoelectric" in entry:
        entry["photoelectric"]["processed"] = sum(item["photoelectric"]["processed"] for item in items)
        entry["geometry_caution"] = any(item["geometry_caution"] for item in items)
    if "charged_boundary" in entry:
        for key in entry["charged_boundary"]:
            entry["charged_boundary"][key] = sum(item["charged_boundary"][key] for item in items)
    if "device_dose" in entry:
        for key in ("dose_primaries", "dose_map_d2h", "energy_map_d2h", "gtv_trace_d2h", "material_totals_d2h"):
            entry["device_dose"][key] = sum(item["device_dose"][key] for item in items)
    def error(k):
        return float(errors[k]) if np.isfinite(errors[k]) else None
    width = len(samples)
    factor = st.DOSE_FACTOR / entry["photons"] * .001
    entry["source_hash"] = source
    entry["met"] = state["met"] if cfg["adaptive"] else None
    entry["regional_rse"] = [error(width+k) for k in range(3)]
    entry["_blocks"] = scores[:, :width]
    entry["signals"] = [dict(dose=float(energy*factor/meta["grams"]), mev=float(energy), rse=error(j))
                        for j, ((meta, _), energy) in enumerate(zip(samples, scores.sum(axis=0)))]
    if region is not None:
        grams = float(density[region].sum()) * geo.voxel_volume(g) * .001
        total = float(scores[:, -1].sum())
        entry["gtv"] = dict(grams=grams, voxels=int(region.sum()), mev=total, mean=factor*total/grams,
                            rse=error(-1), blocks_mev=scores[:, -1].tolist())
    return entry


def _dose(root, arm, entry, grid, region, samples, digest, generate, keep, g, density=None):
    """Recheck each retained voxel and independently integrate the float dose."""
    if density is None:
        density = measure.Density(grid)
    folder = _folder(root, arm)
    shape = geo.shape(g)
    volume = geo.voxel_volume(g)
    energy_path = folder / ENERGY
    dose_path = root / (arm + ".f32")
    factor = st.DOSE_FACTOR / entry["photons"]
    entry["energy_sha256"] = digest
    if generate or keep or energy_path.exists():
        check(sha(_file(energy_path, geo.energy_bytes(g))) == digest, "累计三维能量发生改变。")
        energies = np.memmap(energy_path, mode="r", dtype="<f8", shape=shape)
    else:
        energies = None
    if generate:
        with dose_path.open("xb") as out:
            for i in range(0, shape[0], 12):
                section = energies[i:i+12]*factor / (density[i:i+12]*volume)
                out.write(section.astype("<f4"))
    entry["dose_sha256"] = sha(_file(dose_path, geo.dose_bytes(g)))
    dose = np.memmap(dose_path, mode="r", dtype="<f4", shape=shape)
    if energies is not None:
        for i in range(0, shape[0], 12):
            section = energies[i:i+12]*factor / (density[i:i+12]*volume)
            check(np.array_equal(dose[i:i+12], section.astype("<f4")), "累计剂量逐格换算失败。")
        measure.close(energies.sum(), entry["total_mev"], "累计三维能量与各段合计不符。")
    parts, gtv, sites = measure.energy_from_dose(dose, grid, region, samples, factor, g, density)
    measure.close(parts.sum(), entry["total_mev"], "累计剂量无法还原总能量。", rtol=1.e-7)
    if density.model:
        measure.close(parts, entry["medium_mev"], "累计剂量与密度分档能量不符。", rtol=1.e-7)
    measure.close(density.by_tissue(parts), entry["material_mev"], "累计剂量与各材料能量不符。", rtol=1.e-7)
    measure.close(sites, [s["mev"] for s in entry["signals"]],
                  "累计剂量与局部能量不符。", rtol=1.e-7)
    if region is not None:
        measure.close(gtv, entry["gtv"]["mev"], "累计剂量与肿瘤能量不符。", rtol=1.e-7)


def _rebuild(root, context, hashes, *, generate):
    cfg, case, grid, region, samples, g = context
    ledgers, state = _ledger(root, cfg, samples)
    check(state["packets"] == cfg["packets"] or cfg["adaptive"] and state["met"],
          "累计任务未达到光子包数或统计目标。")
    devices = {}
    density = measure.Density(grid, case)
    for arm, ledger in ledgers.items():
        entry = _aggregate(ledger, state, cfg, samples, grid, region, g, density)
        _dose(root, arm, entry, grid, region, samples, hashes[arm], generate, cfg["save_grid"], g, density)
        devices[arm] = entry
    common = state["packets"] if len(devices) == 2 else 0
    result = measure.combine(cfg, case, grid, region, samples, devices, common)
    if "dose_grid" in cfg:
        import dosegrid
        spec = dosegrid.describe(g, cfg["dose_grid"])
        totals = {arm:_secondary_totals(_folder(root, arm), spec, state["segments"]) for arm in devices}
        result["independent_grid"] = dosegrid.evaluate(root, cfg["dose_grid"], g, density[:], region,
                                                      devices, write=generate, segment_totals=totals)
    measure.analyze_structures(result, root, case, grid, g, density)
    result["long_run"] = dict(schema=SCHEMA, **state,
                              segment_packets=st.segment_plan(cfg)[:state["segments"]],
                              seed_list=[st.segment_config(cfg, k)["seed"] for k in range(state["segments"])])
    return result


def finish(root, cases, cfg, work):
    """Export to a fresh result directory. Keep the checkpoint until committed."""
    context = _context(cases, cfg)
    cfg, case, _, _, samples, g = context
    checkpoint = _verify(work, cfg, case, samples, g)
    hashes = {}
    for arm in st.modes(cfg):
        folder = root / arm
        folder.mkdir()
        for name in (*LEDGER, ENERGY):
            _copy(work / arm / name, folder / name)
        if "dose_grid" in cfg:
            for name in ("dose-grid.json", SECONDARY):
                _copy(work / arm / name, folder / name)
                check(sha(folder / name) == checkpoint["files"][arm + "/" + name],
                      "独立网格在发布期间发生变化。")
        geometry_file = work / arm / "ct-geometry.json"
        if geometry_file.exists():
            _copy(geometry_file, folder / "ct-geometry.json")
        hashes[arm] = checkpoint["files"][arm + "/" + ENERGY]
    result = _rebuild(root, context, hashes, generate=True)
    measure.save_csv(root / "positions.csv", measure.tabulate(result))
    write(root / "measurement.json", result)
    return result


def validate_result(root, cases):
    saved = read(_file(root / "measurement.json"))
    context = _context(cases, read(_file(root / "request.json")))
    cfg, case, _, _, _, g = context
    version = read(_file(root / "version.json"))
    check(version["version"] in (st.VERSION, "0.14.0-woodcock", "0.13.0-long") and
          (not case or version["case_digest"] == sha(case / "case.json")),
          "累计任务的版本或原始影像已改变。")
    current = version["version"] == st.VERSION
    for arm in st.modes(cfg):
        measure.check_ct_geometry(root / arm, g, case,
                                  required=current and measure.generic(g))
    hashes = {a: saved["devices"][a]["energy_sha256"] for a in st.modes(cfg)}
    try:
        rebuilt = _rebuild(root, context, hashes, generate=False)
    except Exception:
        if current:
            raise
        rebuilt = None
    if rebuilt == saved:
        return saved
    if current:
        check(False, "累计任务无法从逐批记录复算。")
    # Historical long results whose producer/validator no longer reproduce
    # byte-identically stay readable after checking their stored file receipt.
    import records
    receipt = read(_file(root / records.RECEIPT))
    check(isinstance(receipt, dict) and receipt.get("id") == root.name
          and isinstance(receipt.get("files"), dict), "累计任务校验记录无效。")
    for key, digest in receipt["files"].items():
        check(sha(records.regular(root / key)) == digest, "累计任务文件与完成时的记录不同。")
    return saved
