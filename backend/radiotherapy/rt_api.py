"""Read-only hospital review. No paths, machine commands or mutable plans."""
from __future__ import annotations

import hashlib

import numpy as np

import geometry as geo
import layout_api
import records
import review_data
import rt_dose
import rt_plan
import rt_store
import settings as st
import structures
from settings import check

POPCOUNT = np.unpackbits(np.arange(256, dtype="u1")).reshape(-1, 8).sum(axis=1).astype("u1")


def _at(rows, i):
    check(type(i) is int and 0 <= i < len(rows), "医院计划、剂量或结构序号无效。")
    return rows[i]


def _mask(ctx, index, *, union=False):
    rows = ctx.meta.get("structures", {}).get("items")
    if rows and not union:
        row = _at(rows, index)
        file = structures.path(ctx.case, row["index"])
        sha = row["sha256"]
    else:
        check(type(index) is int and index == 0, "该病例没有这个结构。")
        file = ctx.case/"gtv.bits"
        sha = ctx.meta["hashes"][file.name]
    check(records.regular(file).stat().st_size == geo.mask_bytes(ctx.g), "结构掩膜尺寸改变。")
    data = file.read_bytes()
    check(hashlib.sha256(data).hexdigest() == sha, "原始结构掩膜摘要改变。")
    packed = np.frombuffer(data, dtype="u1")
    count = row["original_voxels"] if rows and not union else int(POPCOUNT[packed].sum())
    return packed, count


def plan_list(ctx):
    plans = []
    for key, i, row in rt_store.distinct(rt_store.bundles(ctx.case, ctx.sha)):
        doses = [{k: v for k, v in d.items() if k != "source"} for d in row["doses"]]
        plans.append(dict(bundle=key, plan=i, beams=row.get("beams", 0),
                          controls=row.get("controls", 0), issue=row.get("issue"),
                          skipped=row.get("skipped", 0), doses=doses))
    return plans


def _catalog(ctx, app):
    plans = plan_list(ctx)
    check(plans, "请重新导入含配套 RTPLAN 的病例文件夹。")
    studies = [dict(id=s["id"], arm=arm, balls=s["balls"], seed=s["seed"], grid=s["grid"],
                    name=s["name"], revision=s["revision"])
               for s in review_data.catalog(app)["studies"] if s["case"] == ctx.case.name
               for arm in s["arms"]]
    return dict(ok=True, plans=plans, studies=studies, can_recalculate=False,
                reason="缺少匹配机型及实测标定，未启用独立剂量重算。")


def _research(ctx, data, review):
    """Use the existing result verifier. Never convert a research dose into Gy."""
    check(review is not None, "无法校验模拟记录。")
    study, arm = review.select([dict(id=data["id"], arm=data["arm"])])[0]
    check(study.case == ctx.case and study.case_sha == ctx.sha and study.g == ctx.g,
          "所选模拟与医院计划的病例或几何不一致。")
    values = study.dose[arm]
    check(values.nbytes <= rt_dose.MAX_BYTES, "对照结果超过本机叠加容量，可在剂量对比窗口浏览。")
    check(study.record["units"] == "µGy / 10⁶ incident photons", "无法确认模拟剂量单位。")
    peak = study.record["devices"][arm]["dose_max"]
    check(peak > 0, "该次模拟没有正剂量，无法比较分布。")
    review.unchanged(study)
    if data["action"] == "study":
        receipt = st.read(records.regular(study.root/records.RECEIPT))
        return dict(ok=True, digest=study.digest, sha=receipt["files"][arm+".f32"],
                    maximum=peak, shape=list(study.shape), bytes=values.nbytes,
                    edges=[axis.tolist() for axis in study.edges], center=study.center.tolist(),
                    photons=study.record["devices"][arm]["photons"])
    check(data["digest"] == study.digest, "模拟结果已改变，请重新选择。")
    if data["action"] == "study-volume":
        return memoryview(values).cast("B")
    mask, total = _mask(ctx, data["roi"])

    def lookup(xyz):
        return rt_dose.cells(values, study.edges, xyz-study.center)

    stats = rt_dose.sampled(ctx.g, mask, lookup, peak, study.record["units"], original_voxels=total)
    review.unchanged(study)
    return dict(ok=True, stats=stats)


def action(app, data, review=None):
    op = data.get("action")
    keys = {"case_id", "action"}
    args = {"catalog": set(), "plan": {"bundle", "plan"}, "dose": {"bundle", "plan", "dose"},
            "dvh": {"bundle", "plan", "dose", "roi"},
            "study": {"id", "arm"}, "study-volume": {"id", "arm", "digest"},
            "study-dvh": {"id", "arm", "digest", "roi"},
            "opening": {"bundle", "plan", "beam"}}
    check(type(op) is str and op in args and set(data) == keys | args[op],
          "仅支持读取已导入的医院计划、剂量和统计。")
    ctx = layout_api.context(app, data["case_id"], browse=True)
    check(ctx.rows and ctx.g["kind"] == geo.KIND_NATIVE, "请选择原生 CT 与结构集。")
    if op == "catalog":
        return _catalog(ctx, app)
    if op.startswith("study"):
        check(rt_store.bundles(ctx.case, ctx.sha), "当前病例没有医院计划。")
        return _research(ctx, data, review)
    directory, bundle = rt_store.manifest(ctx.case, data["bundle"], ctx.sha)
    row = _at(bundle["plans"], data["plan"])
    if op in ("plan", "opening"):
        check("sha" in row, "此计划没有可回放的控制点。")
        plan = st.read(rt_store.checked_file(directory, row["sha"], ".json"))
        if op == "opening":
            import rt_aperture
            info, values = rt_aperture.opening(_at(plan["beams"], data["beam"]))
            return dict(ok=True, **info, pixels=layout_api.encoded(values, "<f4"))
        for beam in plan["beams"]:
            for frame in beam["frames"]:
                frame["projection"] = rt_plan.projection(beam, frame)
        return dict(ok=True, **plan)
    info = _at(row["doses"], data["dose"])
    path = rt_store.checked_file(directory, info["sha"], ".bin", length=info["bytes"])
    if op == "dose":
        return path.read_bytes()
    check(info["dtype"] in ("<u2", "<u4"), "剂量格式无效。")
    raw = np.memmap(path, mode="r", dtype=info["dtype"], shape=tuple(info["shape"]))
    mask, count = _mask(ctx, data["roi"])
    stats = rt_dose.distribution(ctx.g, mask, info, raw, original_voxels=count)
    return dict(ok=True, stats=stats)
