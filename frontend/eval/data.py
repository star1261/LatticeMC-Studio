"""Read-only dose evaluation under the same analysis lock as review_data.

The list and open operations return JSON data. For one selected arm, dose
and rse are little-endian float32 in dose-grid order (xyz, z fastest).
CT uses scan_type and the native geometry. ROI bits use that same native
order, low bit first. All binary operations require the opened receipt digest.
"""
from __future__ import annotations

import numpy as np

import measure
import review_data
import study_job as job
import study_profiles
from settings import check


# Only the measurement reconstructed by study_job.replay is public. Do not
# merge the case manifest, history, notebook, filenames or other local metadata.
_MEASUREMENT = (
    "schema", "version", "config", "geometry", "grid", "storage", "cost",
    "devices", "paired", "block_packets", "status", "locations", "ratios",
    "change_pct", "units", "order", "source_ledger", "profiles",
)
_TILE_ELEMENTS = 1 << 20  # At most 8 MiB of float64 samples per reduction.


def _open(slots):
    result = review_data.open_studies(slots)
    records = {}
    for item, (study, arm) in zip(result["studies"], slots, strict=True):
        if study.digest not in records:
            record = {k: study.record[k] for k in _MEASUREMENT if k in study.record}
            if record.get("profiles") is None:
                fields = {a: v.reshape(-1) for a, v in study.dose.items()}
                record["profiles"] = study_profiles.from_archive(study.root, record, fields, study.grams)
            records[study.digest] = record
        item.update(record=records[study.digest], digest=study.digest,
                    dose_sha256=study.record["devices"][arm]["dose_sha256"],
                    shape=list(study.shape), spacing_mm=study.spec["spacing_mm"],
                    axes=[v.tolist() for v in study.axes], edges=[v.tolist() for v in study.edges],
                    scan_type=study.scan.dtype.str)
    return result


def _rse(study, arm):
    """Single-arm 100 * sample SD / sqrt(blocks) / mean, voxel by voxel.

    The verified blocks have equal photon counts. The factor that converts
    energy to dose is constant across blocks at each voxel and cancels.
    Never pool arms or interpret this as the uncertainty of a difference.
    """
    check(study.record["storage"] != "compact", "精简归档没有保存逐批体素，无法计算体素相对标准误。")
    n = study.record["devices"][arm]["blocks"]
    count = study.saved_count
    result = np.full(study.n, np.nan, dtype="<f4")
    if n < 2 or not count:
        return result
    raw = job.array(study.root/arm/job.BLOCKS, (n, count))
    # Keep all batches for a bounded strip of cells. Limit the working set
    # of both NumPy's centered variance and the sparse-to-grid scatter.
    width = max(1, _TILE_ELEMENTS // n)
    for start in range(0, count, width):
        span = slice(start, min(start + width, count))
        block = np.array(raw[:, span], dtype="<f8", order="C", copy=True)
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            rse = measure.batch_rse(block)
        if rse is None:
            continue
        valid = (block.min(axis=0) >= 0) & np.isfinite(rse)
        indices = span if study.saved is None else study.saved[span]
        result[indices] = np.where(valid, 100 * rse, np.nan)
    return result


def process(review, data):
    """Use only verified selections. Refuse paths, extra fields and stale requests."""
    check(type(data) is dict, "剂量评价请求格式有误。")
    op = data.get("op")
    if op == "list":
        check(set(data) == {"op"}, "获取列表不需要其他参数。")
        return review_data.catalog(review.app)
    check(op in ("open", "dose", "ct", "mask", "rse"), "未知的剂量评价操作。")
    keys = {"op", "picks"}
    if op != "open":
        keys.add("digest")
    if op == "mask":
        keys.add("roi")
    check(set(data) == keys, "剂量评价请求字段不完整或含未知字段。")
    if op != "open":
        check(type(data["picks"]) is list and len(data["picks"]) == 1, "读取数据时请选择一个结果。")
    slots = review.select(data["picks"])
    if op == "open":
        result = _open(slots)
    else:
        study, arm = slots[0]
        check(data["digest"] == study.digest, "任务归档已变化，请重新打开后再读取。")
        if op == "dose":
            values = study.dose[arm]
        elif op == "ct":
            values = study.scan
        elif op == "mask":
            values = study.mask(data["roi"])
        else:
            values = _rse(study, arm)
        result = memoryview(values).cast("B").toreadonly()
    # Both arms of one study share a single archived file set.
    for study in {s.digest: s for s, _ in slots}.values():
        review.unchanged(study)
    return result
