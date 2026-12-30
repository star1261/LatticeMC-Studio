"""Read-only queries against the already verified result held by ResultView.

All requests are scoped by the result id AND its measurement digest. Resolve
the case on the server. No client-selected paths, case names or machine data.
"""
from __future__ import annotations

import math
import numpy as np

import geometry as geo
import rt_api
import rt_dose
import rt_store
import settings as st
from settings import check


def coordinates(value, half):
    check(type(value) is list and len(value) == 3 and all(
        type(x) in (float, int) and math.isfinite(x) and abs(x) <= h+1e-6
        for x, h in zip(value, half)), "取样坐标超出 CT 范围。")
    return np.asarray(value, dtype=float)


def region(view, index):
    item = rt_api._at(view.record["locations"], index)
    check(item["index"] == index, "结构索引不一致。")
    if item["role"] == "target_union":
        return rt_api._mask(view, 0, union=True)
    rows = view.meta.get("structures", {}).get("items", [])
    for i, row in enumerate(rows):
        if (row["index"] == item.get("owner") and row["name"] == item["label"]
                and row["role"] == item["role"] and row["role"] in ("GTV", "OAR")):
            return rt_api._mask(view, i)
    raise ValueError("无法核对该结构的原始掩膜。")


def query(view, data):
    required = {"id", "digest", "action", "arm"}
    ref = {"bundle", "plan", "dose", "sha"}
    choices = {"catalog": set(), "dose": ref, "dvh": ref | {"roi"},
               "sample": {"start", "end", "steps"}}
    op = data.get("action")
    check(type(op) is str and op in choices and set(data) == required | choices[op],
          "报告仅支持读取剂量、剖面和结构分布。")
    check(data["digest"] == view.digest, "模拟记录已经改变，请重新打开报告。")
    record = view.record
    arm = data["arm"]
    arms = st.modes(record["config"])
    check(arm in arms and record["units"] == "µGy / 10⁶ incident photons", "读取的模拟端或剂量单位无效。")
    field = view.dose[arms.index(arm)]
    if op == "sample":
        # Endpoints use the CT-relative LPS frame used by study_regions.
        a = coordinates(data["start"], view.g["half_mm"])
        b = coordinates(data["end"], view.g["half_mm"])
        n = data["steps"]
        check(type(n) is int and 0 <= n <= 32768 and (n or np.array_equal(a, b)), "剖面采样数无效。")
        values = rt_dose.cells(field, view.edges, np.linspace(a, b, n+1))
        return {"samples": [v if math.isfinite(v) else None for v in values.tolist()]}
    if op == "catalog":
        # Optional attachments must not disable full-resolution local browsing.
        if view.g.get("kind") != geo.KIND_NATIVE:
            return {"plans": []}
        try:
            return {"plans": rt_api.plan_list(view)}
        except (OSError, ValueError, KeyError, TypeError, IndexError):
            return {"plans": [], "unavailable": True}
    check(view.g.get("kind") == geo.KIND_NATIVE, "医院剂量对照需要原生 CT。")
    directory, manifest = rt_store.manifest(view.case, data["bundle"], view.sha)
    row = rt_api._at(manifest["plans"], data["plan"])
    info = rt_api._at(row["doses"], data["dose"])
    check(data["sha"] == info["sha"], "所选医院剂量已变化。")
    path = rt_store.checked_file(directory, info["sha"], ".bin", length=info["bytes"])
    if op == "dose":
        return path.read_bytes()
    check(info["dtype"] in ("<u2", "<u4"), "剂量格式无效。")
    raw = np.memmap(path, mode="r", dtype=info["dtype"], shape=tuple(info["shape"]))
    mask, original = region(view, data["roi"])
    center = np.asarray(view.g["center_mm"])
    sources = [(lambda xyz: rt_dose.cells(field, view.edges, xyz-center),
                record["devices"][arm]["dose_max"], record["units"]),
               (lambda xyz: rt_dose.sample(info, raw, xyz), info["maximum"], info["unit"])]
    return rt_dose.paired(view.g, mask, sources, original_voxels=original,
                          partial=record["locations"][data["roi"]]["state"] != "full")
