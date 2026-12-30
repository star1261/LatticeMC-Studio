"""Read-only input for the independent line-dose reanalysis.

Check the exact files consumed, without importing a CT or replaying transport.
This is deliberately not a replacement for records.verify (full replay).
"""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import io
import math
from pathlib import Path
import zipfile

import numpy as np

import geometry
import paired
import records
import settings as st
import study_job as sj
import study_measure
import study_profiles
import study_regions
from settings import check

# Bound the additional resident F64 matrix per line to 64 MiB. A very
# long, very finely sampled line can exceed this independently of CT size.
SEED_MATRIX_BYTES = 64 * 1024**2
STREAM_VALUES = 2**19  # 4 MiB of F64 data


@dataclass
class Line:
    info: dict
    stencil: tuple | None


def lines(record):
    """Use the same centre coordinates, radii and nearest-neighbour ties as scoring."""
    cfg, grid = record["config"], record["grid"]
    axes = study_regions.cell_axes(grid)[1]
    sites = [r for r in record["locations"] if r["role"] == "site"]
    cores = {r["a"]: r for r in sites if r["kind"] == "core"}
    points = cfg["points"]
    owners = cfg.get("point_targets", [0] * len(points))
    check(len(cores) == len(points) == len(owners) and
          set(cores) == set(range(1, len(points) + 1)), "晶格核心编号不完整。")
    for i, center in enumerate(points, 1):
        check(cores[i]["center"] == center and cores[i]["owner"] == owners[i-1],
              "晶格球心或靶区与请求不符。")
    expected = {(i+1, j+1) for i, j, _ in geometry.neighbors(points, owners)}
    result = []
    for site in sites:
        if site["kind"] != "midpoint":
            continue
        a, b = site["a"], site["b"]
        check((a, b) in expected, "归档中存在重复、非近邻或跨靶区球对。")
        expected.remove((a, b))
        ca, cb = cores[a], cores[b]
        check(ca["owner"] == cb["owner"] == site["owner"], "近邻连线不能跨靶区。")
        da, db = (np.asarray(c["center"], dtype="f8") for c in (ca, cb))
        check(np.allclose(site["center"], (da+db)*.5, rtol=0, atol=1.e-9),
              "中点坐标与球心不符。")
        item, stencil = study_profiles.path(grid, axes, da, db, ca["rmax_mm"], cb["rmax_mm"])
        vector = (db-da)/item["length_mm"]
        main = int(np.argmax(np.abs(vector)))
        axis = "XYZ"[main] if np.max(np.abs(np.delete(vector, main))) < 1.e-9 else "oblique"
        item.update(a=a, b=b, owner=site["owner"], mid_site=site["index"],
                    mid_radius_mm=site["rmax_mm"], mid_state=site["state"],
                    direction=axis, unit_vector=vector.tolist(), mutual=site["mutual"])
        result.append(Line(item, stencil))
    check(not expected, "归档缺少近邻球对。")
    return result


def _sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _signature(record, case_digest):
    # Identical fields and canonical ordering to study_regions.Context.signature().
    metadata = [{k: v for k, v in row.items() if k not in ("stats", "volume")}
                for row in record["locations"]]
    data = dict(grid=record["grid"], regions=metadata, cfg=record["config"],
                case_digest=case_digest, stored=record["cost"]["stored_cells"])
    return hashlib.sha256(st.canonical(data)).hexdigest()


def _columns(index, ids):
    """Return saved columns, or None if any contributing voxel was not kept."""
    if index is None:
        return ids
    pos = np.searchsorted(index, ids)
    if np.any(pos >= index.size) or not np.array_equal(index[pos], ids):
        return None
    return pos


def _support(stencil):
    ids, weights = stencil[:2]
    return np.unique(ids[weights > 0])


def _stream(path, columns, size, parts):
    """Gather sorted columns during the checksum pass, never scanning twice.

    Each physical block contributes its energy before the next block. Keep
    this summation order for the archived final F32 dose comparison.
    """
    digest = hashlib.sha256()
    selected = np.zeros((len(parts),len(columns)), dtype="f8")
    total = np.zeros(len(columns), dtype="f8")
    width = min(STREAM_VALUES, size)
    spans = []
    for lo in range(0, size, width):
        hi = min(size, lo+width)
        left, right = np.searchsorted(columns, [lo, hi])
        spans.append((hi-lo, slice(left, right), columns[left:right]-lo))
    with path.open("rb") as f:
        for sums, count in zip(selected, parts, strict=True):
            for _ in range(count):
                for n, out, ids in spans:
                    data = f.read(n*8)
                    check(len(data) == n*8, "逐批体素文件不完整。")
                    digest.update(data)
                    if len(ids):
                        values = np.frombuffer(data, dtype="<f8")[ids]
                        check(np.isfinite(values).all() and np.all(values >= 0), "连线逐批能量无效。")
                        sums[out] += values
                        total[out] += values
        check(not f.read(1), "逐批体素文件长度超出预期。")
    return selected, total, digest.hexdigest()


class Archive:
    def __init__(self, root, arm=None):
        self.root = Path(root).resolve(strict=True)
        receipt_path = records.regular(self.root / records.RECEIPT)
        self.receipt_hash = _sha(receipt_path)
        receipt = st.read(receipt_path)
        check(receipt["schema"] == 1 and receipt["id"] == self.root.name,
              "请选择已完成且带正确校验清单的任务目录。")
        self.hashes = receipt["files"]
        self.consumed = {}
        self.record = m = st.read(self._file("measurement.json"))
        check(m.get("schema") == sj.SCHEMA, "本项分析需要已完成的独立计分网格任务。")
        # Curves and peak locations are reconstructed below, not read from
        # the prior report. Free its copy before holding the second engine.
        m.pop("profiles", None)
        self.cfg = cfg = st.read(self._file("request.json"))
        version = st.read(self._file("version.json"))
        self.case_digest = version["case_digest"]
        check(m["config"] == cfg and "scoring" in cfg
              and m["block_packets"] == paired.SIZE and
              m["order"] == "xyz-z-fastest-little-endian" and
              m["units"] == "µGy / 10⁶ incident photons" and
              m["version"] == version["version"] and
              self.hashes["request.json"] == version["input_digest"] and
              m["grid"]["geometry_sha256"] == version["geometry_sha256"],
              "需要配置、几何和剂量单位一致的独立计分归档。")
        self.arm = arm or st.modes(cfg)[0]
        check(self.arm in ("cpu", "gpu") and self.arm in st.modes(cfg),
              "任务缺少所需的计算端。")
        records.folder(self.root, self.arm, r"(cpu|gpu)")
        self.device = dev = m["devices"][self.arm]
        key = self.arm + "/" + sj.LEDGER
        self.ledger = ledger = st.read(self._file(key))
        check(self.hashes[key] == dev["ledger_sha256"] and
              ledger["schema"] == sj.SCHEMA and
              ledger["signature"] == _signature(m, self.case_digest), "计分归档签名不符。")
        self.entries = entries = ledger["entries"]
        self.n = math.prod(m["grid"]["shape"])
        check(len(m["grid"]["shape"]) == 3 and
              all(type(k) is int and 0 < k <= 1_000_000 for k in m["grid"]["shape"]) and
              self.n <= 2_000_000_000, "剂量网格尺寸不在可用范围内。")
        self.saved = m["cost"]["stored_cells"]
        self.storage = m["storage"]
        check(self.storage in ("standard", "compact", "full") and
              self.storage == cfg["scoring"].get("storage", "standard") and
              0 <= self.saved <= self.n and
              (self.storage != "full" or self.saved == self.n) and
              (self.storage != "compact" or self.saved == 0), "计分保存范围无效。")
        self.parts = tuple(len(e["inside"]) for e in entries)
        self.blocks = sum(self.parts)
        self.scale = study_measure.factor(cfg)
        plan = st.segment_plan(cfg)
        check(0 < len(entries) <= len(plan) and
              len(entries) == m["status"]["segments"] and
              (len(entries) == len(plan) or cfg["adaptive"]) and
              len({e["seed"] for e in entries}) == len(entries) and
              len({e.get("pool_trial") for e in entries}) == 1, "分段数、种子或调度记录无效。")
        ppp = st.photons_per_packet(cfg["points"])
        for i, e in enumerate(entries):
            packets = plan[i]
            check(e["seed"] == 1 + (cfg["seed"]-1+st.SEGMENT_STRIDE*i) % 1_000_000_000
                  and len(e["inside"]) == len(e["outside"]) == packets//paired.SIZE
                  and e["photons"] == packets*ppp and isinstance(e["source"], str)
                  and e["source"].isdecimal() and int(e["source"]) > 0,
                  "分段光子记录与种子不符。")
        check(self.blocks == m["status"]["blocks"] == dev["blocks"] and
              self.blocks*paired.SIZE == m["status"]["packets"] == dev["packets"] and
              dev["photons"] == m["status"]["photons"] == self.blocks*paired.SIZE*ppp,
              "光子数与计分块数不符。")
        dose_name = self.arm + ".f32"
        check(self.hashes[dose_name] == dev["dose_sha256"] == ledger["dose"],
              "归档剂量摘要与任务摘要不符。")
        self.dose = sj.array(self._file(dose_name), (self.n,), "<f4")
        self.mass = sj.array(self._file(sj.MASS), (self.n,))
        self.paths = lines(m)
        self.packet_digest = self._verify_packets()
        self._check_site_means()
        self.raw = self.index = self.compact = None
        self.why = "not_requested"

    def _file(self, name):
        # Name is only ever selected from a fixed list. Never traverse receipt keys.
        path = records.regular(self.root / name)
        check(name in self.hashes and _sha(path) == self.hashes[name],
              f"用于分析的文件与完成时的记录不同。{name}")
        self.consumed[name] = self.hashes[name]
        return path

    def _verify_packets(self):
        """Check ordered source packet fingerprints without requiring the original CT."""
        name = self.arm + "/" + sj.PROOF
        check(self.hashes[name] == self.ledger["files"][sj.PROOF], "分段凭据摘要不符。")
        digest = hashlib.sha256()
        with zipfile.ZipFile(self._file(name)) as outer:
            names = [f"{i:06d}.zip" for i in range(len(self.entries))]
            check(outer.namelist() == names, "分段凭据顺序无效。")
            for key, entry in zip(names, self.entries, strict=True):
                proof = outer.read(key)
                check(hashlib.sha256(proof).hexdigest() == entry["proof_sha256"],
                      "分段凭据已改变。")
                with zipfile.ZipFile(io.BytesIO(proof)) as section:
                    packets = sj.rows(section, "packet-hashes.csv")
                check(len(packets) == len(entry["inside"])*paired.SIZE, "光子包数量异常。")
                value = paired.INITIAL
                for i, packet in enumerate(packets, 1):
                    h = int(packet["source_hash"])
                    check(int(packet["packet"]) == i and 0 < h <= paired.MASK,
                          "光子包顺序或摘要有误。")
                    digest.update(h.to_bytes(8, "little"))
                    value = ((value ^ h)*paired.PRIME) & paired.MASK
                check(str(value) == entry["source"], "光子包摘要无法复现。")
        return digest.hexdigest()

    def _check_site_means(self):
        """Keep the geometric midpoint sphere independent of the interpolated midpoint."""
        name = self.arm + "/" + sj.SIGNALS
        check(self.hashes[name] == self.ledger["files"][sj.SIGNALS], "区域计分摘要不符。")
        rows = self.record["locations"]
        signal = sj.array(self._file(name), (self.blocks, len(rows)))
        for i, r in enumerate(rows):
            check(r["index"] == i, "统计区域序号有误。")
            if r["role"] != "site" or not r["grams"]:
                continue
            values = signal[:, i]*(self.scale/r["grams"])
            check(np.isfinite(values).all() and np.all(values >= 0) and
                  math.isclose(float(np.mean(values)), r["stats"][self.arm]["mean"],
                               rel_tol=1.e-12, abs_tol=1.e-20), "逐批统计与球区均值不符。")

    def check_pair(self, other):
        """Only pair identical source histories. Do not align by array length."""
        def common(cfg):
            return {k: v for k, v in cfg.items() if k not in ("engine", "flight", "threads")}

        def signature(s):
            return [(e["seed"], e["source"], e["incident_kev"], e["photons"]) for e in s.entries]

        check(self.arm == "gpu" and other.arm == "cpu", "配对要求 GPU 候选与 Geant4 参考。")
        check(self.case_digest == other.case_digest and
              self.record["grid"] == other.record["grid"] and
              self.hashes[sj.MASS] == other.hashes[sj.MASS] and
              common(self.cfg) == common(other.cfg) and
              signature(self) == signature(other) and self.parts == other.parts and
              self.packet_digest == other.packet_digest,
              "只支持几何、配置及逐段种子、光源、能量都匹配的配对。可分别做单端分析。")
        check([l.info for l in self.paths] == [l.info for l in other.paths],
              "两端球对、采样范围或靶区不一致。")

    def enable_resampling(self):
        """Validate large files once per arm only when the caller requests uncertainty."""
        if self.raw is not None or self.compact is not None:
            return
        if not self.saved:
            self.why = "no_blocks"
        elif self.cfg["adaptive"]:
            self.why = "adaptive"
        elif len(self.parts) < 2:
            self.why = "too_few_seeds"
        else:
            if self.storage == "standard":
                self.index = ix = sj.array(self._file(sj.INDEX), (self.saved,), "<i4")
                check(0 <= ix[0] <= ix[-1] < self.n, "逐批体素索引越界。")
                for start in range(0, len(ix)-1, 2**20):
                    part = ix[start:start+2**20+1]
                    check(np.all(part[1:] > part[:-1]), "逐批体素索引无效。")
            supports = []
            for line in self.paths:
                if line.info["state"] == "full":
                    ids = _support(line.stencil)
                    if (len(ids)*len(self.parts)*8 <= SEED_MATRIX_BYTES and
                            _columns(self.index, ids) is not None):
                        supports.append(ids)
            if not supports:
                # No eligible complete path. seed_voxels reports the individual
                # reason without unnecessarily reading the entire block file.
                self.why = None
                return
            cells = np.unique(np.concatenate(supports))
            name = self.arm + "/" + sj.BLOCKS
            check(self.hashes[name] == self.ledger["files"][sj.BLOCKS],
                  "统计块摘要与计分清单不符。")
            if len(cells)*len(self.parts)*8 <= SEED_MATRIX_BYTES:
                path = sj.file(self.root/name, self.blocks*self.saved*8)
                columns = _columns(self.index, cells)
                values, total, digest = _stream(path, columns, self.saved, self.parts)
                check(digest == self.hashes[name], f"用于分析的文件与完成时的记录不同。{name}")
                self.consumed[name] = digest
                self._verify_selected(cells, total)
                self.compact = cells, values
            else:
                # If the union is too large, keep only one line matrix at a time.
                self.raw = sj.array(self._file(name), (self.blocks, self.saved))
            self.why = None

    def _verify_selected(self, cells, cumulative):
        grams = self.mass[cells]
        check(np.all(np.isfinite(grams) & (grams > 0)), "连线涉及无效体素质量。")
        restored = (cumulative*(self.scale/self.blocks)/grams).astype("<f4")
        check(np.array_equal(restored, self.dose[cells]), "连线逐批剂量与最终剂量不一致。")

    def _line_totals(self, cells, columns):
        if self.compact is not None:
            support, selected = self.compact
            indices = np.searchsorted(support, cells)
            check(np.array_equal(support[indices], cells), "连线使用了未核对的体素。")
            return selected[:, indices]
        check(self.raw is not None, "缺少逐批体素。")
        per_seed = np.empty((len(self.parts), len(cells)), dtype="f8")
        cumulative = np.zeros(len(cells), dtype="f8")
        rows = max(1, 1_000_000//len(cells))
        start = 0
        for seed, block_count in enumerate(self.parts):
            segment = np.zeros(len(cells), dtype="f8")
            for lo in range(start, start+block_count, rows):
                chunk = self.raw[lo:min(lo+rows, start+block_count), columns]
                check(np.isfinite(chunk).all() and np.all(chunk >= 0), "连线逐批能量无效。")
                for row in chunk:
                    cumulative += row
                    segment += row
            per_seed[seed] = segment
            start += block_count
        self._verify_selected(cells, cumulative)
        return per_seed

    def seed_voxels(self, stencil):
        """Read only the unique interpolation support, in bounded row batches."""
        if self.why:
            return None, self.why
        ids, weights = stencil[:2]
        use = weights > 0
        cells, inverse = np.unique(ids[use], return_inverse=True)
        columns = _columns(self.index, cells)
        if columns is None:
            return None, "missing_voxels"
        grams = self.mass[cells]
        check(np.all(np.isfinite(grams) & (grams > 0)), "连线涉及无效体素质量。")
        n = len(self.parts)
        # No allocation proportional to the full CT × number of scoring blocks.
        if n*len(cells)*8 > SEED_MATRIX_BYTES:
            return None, "memory_limit"
        per_seed = self._line_totals(cells, columns)
        lookup = np.zeros_like(ids)
        lookup[use] = inverse

        def interpolate(voxels):
            # Reproduce the archived f32 map BEFORE interpolating. Interpolating
            # independent f64 segment profiles first can split a flat valley on
            # roundoff alone and spuriously move its apparent minimum.
            values = (voxels*self.scale/grams).astype("<f4")[:, lookup]
            return (values*weights).sum(axis=2)

        return (per_seed, interpolate), None

    def provenance(self):
        return dict(arm=self.arm, flight=st.flight(self.cfg, self.arm),
                    photons=self.device["photons"], packets=self.device["packets"],
                    blocks=self.blocks, segments=len(self.parts), storage=self.storage,
                    packets_by_segment=[n*paired.SIZE for n in self.parts],
                    photons_per_packet=st.photons_per_packet(self.cfg["points"]),
                    version=self.record["version"], seed=self.cfg["seed"],
                    packet_digest=self.packet_digest, receipt_sha256=self.receipt_hash,
                    consumed_sha256=self.consumed.copy())

