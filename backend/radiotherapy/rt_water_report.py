"""Independent water source checks and local nonclinical energy records."""
from __future__ import annotations

import csv
import hashlib
import math
import re

import numpy as np

import records
import rt_water_native as native
import settings as st
from settings import check

N = native.BINS
MASK = (1 << 64)-1
STEP = np.uint64(0x9E3779B97F4A7C15)


def digest(data):
    return hashlib.sha256(st.canonical(data)).hexdigest()


def _mix(z):
    z = (z ^ (z >> 30))*np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> 27))*np.uint64(0x94D049BB133111EB)
    return z ^ (z >> 31)


def _bins(ordinal, seed, cumulative):
    # Independently reconstruct CounterSource.hh's integer spectrum stream.
    total = cumulative[-1]
    threshold = np.uint64(2**32) % total
    key = ordinal | np.uint64(seed << 32)
    v = (_mix(key+STEP) >> 32)*total
    while np.any(retry := ((v & 0xffffffff) < threshold)):
        key[retry] += STEP
        v[retry] = (_mix(key[retry]+STEP) >> 32)*total
    return np.searchsorted(cumulative, v >> 32, side="right")


def _source(root, cfg):
    raw = st.spectrum_bytes(cfg["spectrum"]).decode("ascii").splitlines()
    levels, weight = np.asarray([[int(r["energy_kev"]), int(r["weight"])]
                                 for r in csv.DictReader(raw)], dtype=np.uint64).T
    cdf = weight.cumsum()
    counts = np.zeros(len(levels), dtype=np.int64)
    packet = native.PACKET
    signatures = []
    source = records.regular(root/"water.rays")
    check(source.stat().st_size == 48*cfg["photons"] and st.sha(source) == cfg["rays_sha256"],
          "入射文件大小或校验值不一致。")
    with source.open("rb") as file:
        for start in range(0, cfg["photons"], packet*8):
            end = min(cfg["photons"], start+packet*8)
            rays = np.frombuffer(file.read(48*(end-start)), dtype="<u8").reshape(-1, 6)
            ordinal = np.arange(start, end, dtype=np.uint64)
            bins = _bins(ordinal, cfg["seed"], cdf)
            counts += np.bincount(bins, minlength=len(counts))
            code = (ordinal << 32) | levels[bins]
            for i, field in enumerate(rays.T):
                updated = (code ^ field)*STEP
                code = np.where(field.view("<f8") == 0, code, updated) if i == 4 else updated
            signatures.extend(np.bitwise_xor.reduce(_mix(code).reshape(-1, packet), axis=1).tolist())
    combined = 14695981039346656037
    for value in signatures:
        combined = ((combined ^ value)*1099511628211) & MASK
    spectrum = list(zip(levels.tolist(), weight.tolist(), counts.tolist()))
    return signatures, str(combined), spectrum


def _rows(folder, filename):
    path = records.regular(folder/filename)
    check(path.stat().st_size <= 2**20, "水箱统计文件过大。")
    with path.open(encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def _grid(folder):
    path = records.regular(folder/"energy.f64")
    check(path.stat().st_size == 8*N**3, "水箱网格长度错误。")
    return path


def _result(folder, arm, cfg, expected):
    n = cfg["photons"]
    signatures, combined, spectrum = expected
    gpu = arm == "gpu"
    events = n//native.PACKET//int(native.flags(arm)["LAB_PACKET"])
    log = records.regular(folder/"run.log").read_text(encoding="utf8", errors="replace").splitlines()
    check(log.count(f"rt_water_primaries={n}") == 1 and
          (gpu or log.count(f"geant4_checked_primaries={n}") == 1), "水箱射束源没有完成核验。")
    rows = [r for r in log if r.startswith("mode=")]
    check(len(rows) == 1, "缺少水箱输运摘要。")
    info = dict(x.split("=", 1) for x in rows[0].split() if "=" in x)
    check(info["mode"] == ("pipeline" if gpu else "mt") and int(info["photons"]) == n
          and int(info["source_seed"]) == cfg["seed"] and info["source_hash"] == combined
          and int(info["transport_seed"]) == st.seed2(cfg["seed"])
          and int(info["batches"]) == events and info["dims"] == f"{N},{N},{N}"
          and info["spacing_mm"] == "2.5,2.5,2.5", "输运配置与水箱请求不一致。")
    ledgers = _rows(folder, "resident.csv")
    check(len(ledgers) == 1, "水箱入射记录缺失。")
    ledger = ledgers[0]
    check(ledger["source_engine"] == "1" and int(ledger["primary_count"]) == n
          and ledger["source_hash"] == combined and int(ledger["event_count"]) == events
          and int(ledger["staged_batches"]) == (events if gpu else 0)
          and int(ledger["primary_payload_h2d"]) == (n*int(ledger["primary_bytes"]) if gpu else 0),
          "水箱入射光子数或传送量不符。")
    observed = [(int(r["packet"]), int(r["source_hash"])) for r in _rows(folder, "packet-hashes.csv")]
    check(observed == list(enumerate(signatures, 1)), "输运的光子位置、方向或能量与计划源不一致。")
    energies = [(int(r["energy_kev"]), int(r["weight"]), int(r["photons"]))
                for r in _rows(folder, "incident.csv")]
    check(energies == spectrum, "输运能谱与选定的研究能谱不一致。")
    incident = sum(e*c for e, _, c in energies)
    batches = _rows(folder, "batches.csv")
    check(len(batches) == events and all(int(r["batch"]) == i for i, r in enumerate(batches)),
          "水箱计分批次不完整。")
    # The native scorer partitions energy into disjoint regions. Only the
    # sum represents the water phantom, irrespective of incidental labels.
    totals = np.array([math.fsum(float(r[k]) for k in ("other", "target", "within", "between"))
                       for r in batches])
    grid = _grid(folder)
    a = np.fromfile(grid, dtype="<f8")
    total = float(a.sum())
    check(np.isfinite(a).all() and a.min() >= 0 and 0 < total < incident*.001
          and int(info["input_kev"]) == incident and np.all(totals >= 0)
          and math.isclose(float(info["MeV"]), total, rel_tol=1e-8)
          and math.isclose(float(totals.sum()), total, rel_tol=1e-8), "水箱能量核算不一致。")
    seconds = float(info["beam_and_copy_s"])
    check(math.isfinite(seconds) and seconds > 0, "输运计时错误。")
    return dict(arm=arm, primary_hash=combined, verified=n, input_kev=incident,
                deposit_mev=total, peak_mev=float(a.max()), grid_sha256=st.sha(grid),
                kev_per_transmitted=total*1000/n, events=events, transport_s=seconds,
                total_rse=float(totals.std(ddof=1)/math.sqrt(events)/totals.mean()) if events >= 10 else None)


def collect(root, cfg, delivery, source, identity):
    arms = native.validate(cfg)
    expected = _source(root, cfg)
    results = {}
    for arm in arms:
        folder = records.folder(root, arm, r"cpu|gpu")
        results[arm] = _result(folder, arm, cfg, expected)
    counts = source["counts"]
    check(len(counts) == len(delivery["segments"]) and sum(counts) == cfg["photons"]
          and all(s["mu_mm2"] > 0 or n == 0 for n, s in zip(counts, delivery["segments"])),
          "光子在控制点之间的分配不一致。")
    import research_trace
    return dict(id=root.name, identity=identity, request=cfg, results=results, delivery=delivery,
                source_ledger=research_trace.water(cfg,delivery,counts),
                counts=counts, grid=dict(n=N, pitch_mm=300/N, half_mm=150,
                order="XYZ, Z-fastest", units="MeV", dtype="<f8", centre="virtual-isocentre"))


def save(root, result):
    data = st.canonical(result)
    st.write(root/"report.json", data)
    # Commit marker is written last. Incomplete tasks cannot appear as reusable.
    row = dict(id=root.name, key=digest(result["identity"]),
               sha=hashlib.sha256(data).hexdigest(), demo=result["identity"]["demo"],
               photons=result["request"]["photons"], engine=result["request"]["engine"],
               group=result["delivery"]["group"], beam=result["delivery"]["beam"])
    st.write(root/"complete.json", row)
    return row


def row(root):
    p = records.regular(root/"complete.json")
    check(p.stat().st_size <= 1024, "水箱记录索引过大。")
    item = st.read(p)
    check(type(item) is dict and set(item) == {"id", "key", "sha", "demo", "photons",
          "engine", "group", "beam"} and item["id"] == root.name and type(item["demo"]) is bool
          and type(item["group"]) is int and (item["beam"] is None or type(item["beam"]) is int)
          and item["photons"] in native.PHOTONS and item["engine"] in native.ENGINES
          and all(re.fullmatch("[a-f0-9]{64}", item[k]) for k in ("key", "sha")),
          "水箱索引有误。")
    return item


def load(root, *, verify_grids=False):
    item = row(root)
    path = records.regular(root/"report.json")
    check(path.stat().st_size <= 32*1024**2 and st.sha(path) == item["sha"], "水箱报告校验失败。")
    report = st.read(path)
    check(report["id"] == root.name and digest(report["identity"]) == item["key"]
          and set(report["results"]) == set(native.validate(report["request"])),
          "水箱记录与请求不一致。")
    if "source_ledger" in report:
        import research_trace
        check(report["source_ledger"]==research_trace.water(report["request"],report["delivery"],
                                                            report["counts"]),"水箱归一化记录与控制点不一致。")
    if verify_grids:
        for arm in report["results"]:
            verified_grid(root, report, arm)
    return report


def verified_grid(root, report, arm):
    check(arm in ("cpu", "gpu") and arm in report["results"], "所选水箱结果不存在。")
    grid = _grid(records.folder(root, arm, r"cpu|gpu"))
    check(st.sha(grid) == report["results"][arm]["grid_sha256"], "三维水箱数据已经改变，请重新模拟。")
    return grid
