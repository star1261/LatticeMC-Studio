"""Offline photon-head evidence review. Nothing here can select a patient source.

A bundle contains numeric research profiles, provenance digests and anonymous
model aliases only. The original measured files are not transferred or edited.
"""
from __future__ import annotations

from collections import defaultdict
from hashlib import sha256
import math
import re

import numpy as np

from settings import canonical, check

SCHEMA = "lattice-head-review-1"
SUBSETS = ("fit", "independent", "holdout")
STAGES = {
    "open": ("pdd", "cross", "inline", "output", "gy_mu"),
    "small": ("pdd", "cross", "inline", "output"),
    "dynamic": ("slit", "cross"),
    "water_ct": ("pdd", "cross"),
    "heterogeneous": ("pdd", "cross"),
    "fixed": ("cross", "dvh"),
    "imrt": ("cross", "dvh"),
    "vmat": ("cross", "dvh"),
    "lattice": ("cross", "dvh", "peak_valley"),
}
# Units of the absolute error limit, supplied by the research protocol.
UNITS = dict(pdd="percent", cross="percent", inline="percent", output="ratio",
             slit="ratio", gy_mu="Gy/MU", dvh="percent", peak_valley="ratio")
PARTS = ("target", "primary", "filter", "jaws", "mlc")
HEX = re.compile("[0-9a-f]{64}")
ALIAS = re.compile("[A-Za-z0-9][A-Za-z0-9._-]{0,39}")


def _numeric(value):
    """JSON export/reimport can erase a numeric .0 or a signed zero."""
    if type(value) is dict:
        return {k: _numeric(v) for k, v in value.items()}
    if type(value) is list:
        return [_numeric(v) for v in value]
    if type(value) is float and value.is_integer():
        return int(value)
    return value


def _hash(data):
    return sha256(canonical(_numeric(data))).hexdigest()


def _fields(d, keys, name):
    check(type(d) is dict and set(d) == set(keys.split()), name+"的字段与模板不符。")


def _digest(value):
    check(type(value) is str and HEX.fullmatch(value) and value != "0"*64, "资料指纹缺失或无效。")
    return value


def _number(x, *, zero=False):
    check(type(x) in (float, int) and abs(x) <= 1e15 and math.isfinite(x) and
          (x >= 0 if zero else x > 0), "数值无效，请核对单位和符号。")
    return float(x)


def _array(arr, low=1, high=8192, *, positive=False):
    check(type(arr) is list and low <= len(arr) <= high and all(
        type(x) in (float, int) and abs(x) <= 1e15 and math.isfinite(x)
        and (not positive or x >= 0) for x in arr), "取样点、长度或数值不合要求。")
    return np.asarray(arr, dtype=np.float64)


def _choice(value, allowed):
    check(type(value) is str and value in allowed, "资料含未知类型或不支持的单位。")
    return value


def check_model(m):
    _fields(m, "alias revision nominal_mv mode sad_mm source components geometry reference", "机头模型")
    for k in ("alias", "revision"):
        check(type(m[k]) is str and ALIAS.fullmatch(m[k]), "请使用匿名设备代号和版本号。")
    _number(m["nominal_mv"])
    _choice(m["mode"], ("standard", "fff"))
    sad = _number(m["sad_mm"])
    src = m["source"]
    _fields(src, "kind sha256 plane_mm spot_sigma_mm counted", "光源")
    _choice(src["kind"], ("phase_space", "spectrum"))
    _choice(src["counted"], ("incident", "transmitted"))
    _digest(src["sha256"])
    plane = _number(src["plane_mm"], zero=True)
    check(plane < sad, "源平面必须位于等中心之前。")
    if src["kind"] == "phase_space":
        check(plane > 0 and src["spot_sigma_mm"] is None, "相空间已包含源位置，不再附加焦斑展宽。")
    else:
        _number(src["spot_sigma_mm"], zero=True)

    # Exactly one owner per head element, never inferred from the model name.
    _fields(m["components"], " ".join(PARTS), "机头部件")
    for k in PARTS:
        origin = _choice(m["components"][k], ("in_source", "modeled", "absent"))
        if k == "filter" and m["mode"] == "fff":
            check(origin == "absent", "FFF 模型不能重复设置均整器。")
        else:
            check(origin != "absent", "常规机头部件缺少归属。")
        if k == "target":
            check(origin == "in_source", "光子源必须已包含靶的影响。")
    c = m["components"]
    behind = c["jaws"] == c["mlc"] == "in_source"
    check(behind == (src["counted"] == "transmitted"), "源平面归属与入射或透射光子分母不一致。")
    g = m["geometry"]
    _fields(g, "jaw_plane_mm leaf_plane_mm bank leaf_edges_mm jaw_transmission leaf_transmission "
               "leaf_tip_radius_mm", "铅门和叶片")
    for k, loc in (("jaws", "jaw_plane_mm"), ("mlc", "leaf_plane_mm")):
        z = _number(g[loc])
        check(z < sad and z != plane and (z < plane) == (c[k] == "in_source"),
              "源平面与铅门或叶片的归属冲突。")
    _choice(g["bank"], ("MLCX", "MLCY"))
    edges = _array(g["leaf_edges_mm"], 2, 1025)
    check(np.all(np.diff(edges) > 0), "叶片边界必须递增。")
    for k in ("jaw_transmission", "leaf_transmission"):
        check(_number(g[k], zero=True) <= 1., "透射率超出范围。")
    _number(g["leaf_tip_radius_mm"], zero=True)
    ref = m["reference"]
    _fields(ref, "ssd_mm depth_mm field_mm dose_medium", "参考条件")
    _number(ref["ssd_mm"])
    _number(ref["depth_mm"])
    check(np.all(_array(ref["field_mm"], 2, 2) > 0), "参考野边长须为正数。")
    _choice(ref["dose_medium"], ("DOSE_TO_WATER", "DOSE_TO_MEDIUM"))
    return _hash(m)


def _series(data, metric):
    _fields(data, "x y", "曲线")
    low = 1 if metric in ("gy_mu", "peak_valley") else 2
    x = _array(data["x"], low)
    y = _array(data["y"], len(x), len(x), positive=True)
    check(np.all(np.diff(x) > 0), "曲线横坐标必须严格递增。")
    if metric == "gy_mu":
        check(len(x) == 1 and x[0] == 0 and y[0] > 0, "参考场仅允许一个正剂量读数。")
    if metric in ("pdd", "output", "slit", "dvh", "peak_valley"):
        check(x[0] >= 0, "深度、野宽、间隙、剂量或球对编号不能为负。")
    if metric == "dvh":
        check(y.max() <= 100 and np.all(np.diff(y) <= 0), "累计体积曲线须递减，体积百分比不能超过 100。")
    if metric == "peak_valley":
        check(np.array_equal(x, np.floor(x)) and np.all(y > 0), "峰谷比需要整型球对编号和有效分母。")
    return x, y


def _read_sample(row, model, model_sha):
    _fields(row, "cohort subset stage metric origin period measurement_sha256 prediction_sha256 "
                 "measurement prediction unit prediction_unit model_sha256 uncertainty field_mm "
                 "depth_mm detector_correction_sha256", "测量记录")
    check(row["model_sha256"] == model_sha, "计算记录与模型版本不一致。")
    key = _choice(row["stage"], STAGES)
    metric = _choice(row["metric"], STAGES[key])
    subset = _choice(row["subset"], SUBSETS)
    _choice(row["period"], ("session", "course"))
    _choice(row["origin"], ("measurement", "synthetic"))
    for k in ("cohort", "measurement_sha256", "prediction_sha256"):
        _digest(row[k])
    check(row["measurement_sha256"] != row["prediction_sha256"], "测量与计算不能指向同一文件。")
    pred_unit = "Gy/"+model["source"]["counted"] if metric == "gy_mu" else UNITS[metric]
    check(row["unit"] == UNITS[metric] and row["prediction_unit"] == pred_unit,
          "测量或模拟的归一化单位不匹配。")
    field = _array(row["field_mm"], 2, 2)
    check(field.min() > 0, "射野边长必须为正。")
    _number(row["depth_mm"], zero=True)
    if key == "small":
        _digest(row["detector_correction_sha256"])
    elif row["detector_correction_sha256"] is not None:
        _digest(row["detector_correction_sha256"])
    if metric == "gy_mu":
        ref = model["reference"]
        check(row["field_mm"] == ref["field_mm"] and row["depth_mm"] == ref["depth_mm"]
              and row["period"] == "session", "参考点、归一化或野尺寸不符。")
    u = _number(row["uncertainty"], zero=True)
    x, y = _series(row["measurement"], metric)
    xs, ys = _series(row["prediction"], metric)
    if metric in ("peak_valley", "output", "slit", "gy_mu"):
        check(np.array_equal(xs, x), "输出因子、狭缝、峰谷比与参考剂量必须逐点配对。")
    # Never extrapolate to missing depths or field edges.
    keep = (x >= xs[0]) & (x <= xs[-1])
    return (key, metric, subset, u, x, y, np.interp(x[keep], xs, ys), keep)


def evaluate(bundle):
    """No treatment plan, dose grid or executable source is accepted here."""
    _fields(bundle, "schema origin model limits samples", "核验包")
    check(bundle["schema"] == SCHEMA, "核验包版本不支持。")
    origin = _choice(bundle["origin"], ("measurement", "synthetic"))
    model = bundle["model"]
    model_sha = check_model(model)
    limits = bundle["limits"]
    _fields(limits, " ".join(UNITS), "预设误差限")
    for value in limits.values():
        _number(value)
    samples = bundle["samples"]
    check(type(samples) is list and len(samples) <= 512, "每次最多核对 512 条记录。")
    rows, owners, unique, references = [], {}, set(), set()
    files, roles = defaultdict(set), {}
    fits = []
    for row in samples:
        stage, metric, subset, uncertainty, x, y, pred, keep = _read_sample(row, model, model_sha)
        check(row["origin"] == origin, "不能混用实测、合成或医院剂量。")
        check(origin != "measurement" or (model["alias"] != "DEMO" and
              model["source"]["sha256"] != _hash("synthetic-source")), "示例数据不可作为实测。")
        for k in ("cohort", "measurement_sha256", "prediction_sha256"):
            digest = row[k]
            check(owners.setdefault(digest, subset) == subset, "建模、独立验证和留出组身份重叠。")
            check(roles.setdefault(digest, k) == k, "病例、测量与计算指纹角色冲突。")
        # A renamed duplicate is still the same measured curve. Scalar reference
        # readings can coincide after rounding, so only files bind those.
        if len(x) > 1:
            fingerprint = _hash([stage, metric, row["period"], row["field_mm"],
                                 row["depth_mm"], x.tolist(), y.tolist()])
            check(owners.setdefault(fingerprint, subset) == subset, "同一测量曲线被用于多个分组。")
        key = _hash(row)
        check(key not in unique, "同一条测量记录重复提交。")
        unique.add(key)
        files[subset].add(row["cohort"])
        if metric == "gy_mu":
            check(row["measurement_sha256"] not in references, "同一参考点测量不能重复参与比例估计或验证。")
            references.add(row["measurement_sha256"])
            if subset == "fit":
                fits.append((float(pred[0]), float(y[0])))
        rows.append((stage, metric, subset, uncertainty, x, y, pred, keep, row))
    # One reference parameter only. All other head parameters are frozen.
    # predicted Gy per counted photon is converted ONLY at the reference point.
    gain = None
    if fits:
        denominator = math.fsum(v*v for v, _ in fits)
        check(denominator > 0, "参考剂量数值过小。")
        gain = math.fsum(v*t for v, t in fits)/denominator
        check(math.isfinite(gain) and gain > 0, "参考点比例无效。")
    results, status = [], defaultdict(list)
    for j, (stage, metric, subset, uncertainty, x, y, pred, keep, row) in enumerate(rows):
        covered = int(np.count_nonzero(keep))
        why = "ok"
        if metric == "gy_mu":
            if gain is None:
                why = "no_reference"
            else:
                pred = pred*gain
        if covered != len(x):
            why = "incomplete"
        errors = None
        if covered and not (metric == "gy_mu" and gain is None):
            diff = pred-y[keep]
            check(np.all(np.isfinite(diff)), "对照结果超出数值范围。")
            worst = int(np.argmax(np.abs(diff)))
            err = float(abs(diff[worst]))
            errors = dict(max_abs=err, rms=float(math.hypot(*diff)/math.sqrt(len(diff))),
                          delta=float(diff[worst]), at=float(x[keep][worst]))
            if why == "ok":
                if err > limits[metric]:
                    why = "outside"
                elif err+uncertainty > limits[metric]:
                    why = "uncertain"
        result = dict(index=j, stage=stage, metric=metric, subset=subset, period=row["period"],
                      covered=covered, total=len(x), unit=UNITS[metric], limit=limits[metric],
                      uncertainty=uncertainty, errors=errors, state=why,
                      measurement=row["measurement_sha256"], prediction=row["prediction_sha256"])
        results.append(result)
        status[(stage, subset, metric, row["period"])].append(why)
    stages = []
    blocked = False
    for stage, metrics in STAGES.items():
        periods = ("session", "course") if stage in ("fixed", "imrt", "vmat", "lattice") else ("session",)
        missing = []
        for subset in ("independent", "holdout"):
            for metric in metrics:
                for period in periods:
                    if (stage, subset, metric, period) not in status:
                        missing.append([subset, metric, period])
        failed = [r["index"] for r in results if r["stage"] == stage and r["state"] != "ok"]
        state = "failed" if failed else "missing" if missing else "waiting" if blocked else "consistent"
        blocked |= state != "consistent"
        stages.append(dict(key=stage, state=state, missing=missing, failures=failed))
    return dict(schema=SCHEMA, origin=origin, model=model, model_sha256=model_sha, bundle_sha256=_hash(bundle),
                groups={s: len(files[s]) for s in SUBSETS}, limits=limits, stages=stages, results=results,
                reference=dict(counted=model["source"]["counted"], photons_per_mu=gain, fit_count=len(fits)),
                independent_validation=False, machine_enabled=False, absolute_patient_dose=False,
                barriers=["external_provenance_unverified", "no_linked_machine_transport"] +
                         (["synthetic"] if origin == "synthetic" else []) +
                         (["incomplete_evidence"] if blocked else []))


def example():
    """Mathematical fixtures only, never presented as device data or limits."""
    model = dict(alias="DEMO", revision="synthetic-1", nominal_mv=6, mode="standard", sad_mm=1000,
                 source=dict(kind="spectrum", sha256=_hash("synthetic-source"), plane_mm=300,
                             spot_sigma_mm=0.8, counted="incident"),
                 components=dict(target="in_source", primary="in_source", filter="in_source",
                                 jaws="modeled", mlc="modeled"),
                 geometry=dict(jaw_plane_mm=400, leaf_plane_mm=500, bank="MLCX",
                               leaf_edges_mm=[-50, -25, 0, 25, 50], jaw_transmission=0.001,
                               leaf_transmission=0.012, leaf_tip_radius_mm=80),
                 reference=dict(ssd_mm=900, depth_mm=100, field_mm=[100, 100], dose_medium="DOSE_TO_WATER"))
    model_sha = check_model(model)
    limits = {k: (2. if u == "percent" else .025 if u == "ratio" else .0002) for k, u in UNITS.items()}
    samples = []
    for n, subset in enumerate(SUBSETS):
        for stage, metrics in STAGES.items():
            if subset == "fit" and stage != "open":
                continue
            if stage not in ("open", "small", "dynamic"):
                continue
            for metric in metrics:
                x, y = {"pdd": ([10, 20, 50, 100, 200], [90., 100., 85., 72., 48.]),
                        "cross": ([-60, -45, 0, 45, 60], [3., 75., 100., 75., 3.]),
                        "inline": ([-60, -45, 0, 45, 60], [4., 74., 100., 74., 4.]),
                        "slit": ([1, 3, 5], [.02, .05, .09]),
                        "output": ([5, 10, 30], [.6, .8, .9]),
                        "gy_mu": ([0], [.01])}[metric]
                if stage == "small" and metric == "cross":
                    x = [v/10 for v in x]
                pred = y if metric != "gy_mu" else [1.e-13]
                data = [v*(1.+0.001*n) for v in y]
                # This deliberate outlier makes a failed independent test visible.
                if metric == "slit" and subset == "holdout":
                    data[-1] += .04
                width = 10 if stage == "small" else 100
                samples.append(dict(subset=subset, stage=stage, metric=metric, model_sha256=model_sha,
                              cohort=_hash(["demo", subset]), origin="synthetic", period="session",
                              measurement_sha256=_hash(["measured", subset, stage, metric]),
                              prediction_sha256=_hash(["simulated", subset, stage, metric]),
                              measurement=dict(x=x, y=data), prediction=dict(x=x, y=pred),
                              unit=UNITS[metric], prediction_unit="Gy/incident" if metric == "gy_mu"
                              else UNITS[metric], uncertainty=limits[metric]*.1, field_mm=[width, width],
                              depth_mm=100, detector_correction_sha256=_hash(["synthetic", stage])
                              if stage == "small" else None))
    return dict(schema=SCHEMA, origin="synthetic", model=model, limits=limits, samples=samples)


def request(data):
    """Stateless local analysis only. Neither a path nor an uploaded plan can run."""
    if data == {"action": "example"}:
        bundle = example()
        return dict(ok=True, bundle=bundle, review=evaluate(bundle))
    check(type(data) is dict and set(data) == {"action", "contents"} and
          data["action"] == "review" and type(data["contents"]) is str,
          "只支持本地研究数据核验。")
    from server import parse
    try:
        raw = data["contents"].encode("utf8")
        check(0 < len(raw) <= 800000, "请选择不超过 800 KB 的核验包。")
        bundle = parse(raw.removeprefix(b"\xef\xbb\xbf"))
        result = evaluate(bundle)
    except (KeyError, AttributeError, TypeError, OverflowError, RecursionError, UnicodeError):
        raise ValueError("核验包格式不正确。") from None
    return dict(ok=True, review=result)


def model_id(path):
    """Read a model or template locally without binding any measurements to it."""
    from server import parse
    with path.open("rb") as f:
        raw = f.read(800001)
    check(0 < len(raw) <= 800000, "请选择不超过 800 KB 的文件。")
    obj = parse(raw.removeprefix(b"\xef\xbb\xbf"))
    return check_model(obj.get("model", obj))


if __name__ == "__main__":
    from argparse import ArgumentParser
    from pathlib import Path
    options = ArgumentParser(description="计算匿名光子机头模型的版本指纹，保留原文件。")
    options.add_argument("--model-id", type=Path, required=True, help="只读模型或核验包 JSON 文件")
    args = options.parse_args()
    try:
        print(model_id(args.model_id))
    except (OSError, ValueError, OverflowError, RecursionError):
        options.error("无法读取模型，请检查文件、类型和机头几何设置。")
