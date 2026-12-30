"""Re-verify the fixed-sample study and write a new, independent report."""
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

import numpy as np

import accuracy_run as run
from accuracy_stats import compare, overall
import anatomy
import geometry
import measure
import paired
import records
import settings as st

LABEL = {"gtv": "GTV 平均", "core": "核心区合并", "midpoint": "近邻中点合并",
         "inner": "内壳合并", "outer": "外壳合并"}
SCENE = {"native": "原生各向异性 CT", "water": "均匀水箱", "layers": "多材料分层"}
ARM = {"cpu": "Geant4", "standard": "标准 GPU", "woodcock": "Woodcock"}
STATE = {"pass": "通过", "fail": "超限", "inconclusive": "证据不足",
         "unavailable": "不可判定", "diagnostic": "观察项"}
PAIRS = (("cpu", "standard"), ("cpu", "woodcock"), ("standard", "woodcock"))


def capture(folder, result, arm, scene):
    stat, device = result["statistics"], result["devices"][arm]
    readings = {"gtv": stat["gtv"][arm]["mean"]}
    series = {"gtv": stat["gtv"][arm]["blocks"]}
    for key, group in zip(("core", "inner", "outer", "midpoint"), stat["regions"], strict=True):
        readings[key] = group[arm]["mean"]
        if key in run.LIMITS:
            series[key] = group[arm]["blocks"]
    for key, values in series.items():
        st.check(len(values) * 50 == device["packets"] and stat["block_packets"] == 50 and
                 np.isfinite(values).all() and min(values) >= 0 and
                 np.isclose(np.mean(values), readings[key], rtol=1.e-12, atol=0),
                 "逐批剂量未能还原完整运行均值。")
    for loc in result["locations"]:
        readings[loc["label"]] = loc[arm]["dose"]
    if scene == "layers":
        # One voxel thick on each side of each planar face. The sampled
        # material is constant within each slab, so mean dose is mass weighted.
        dose = np.memmap(folder / (arm + ".f32"), dtype="<f4", mode="r", shape=(120,)*3)
        for edge in run.EDGES:
            boundary = int((edge + 150) / 2.5)
            for k, sign in ((boundary - 1, "左"), (boundary, "右")):
                readings[f"界面 {edge:g} mm {sign}"] = float(dose[k, 44:76, 44:76].mean(dtype="f8"))
    log = (folder / arm / "run.log").read_text(encoding="utf8", errors="replace")
    tail = measure.line_values(log, "mode=")
    return dict(values=readings, blocks=series, photons=device["photons"], source_hash=device["source_hash"],
                device=device["device"], beam_and_copy_s=float(tail["beam_and_copy_s"]),
                dose_sha256=device["dose_sha256"], material_mev=device["material_mev"],
                total_mev=device["total_mev"], input_kev=device["input_kev"],
                charged_boundary=device.get("charged_boundary"),
                geometry_caution=device.get("geometry_caution"),
                warnings=sorted(set(s.split("warning: ", 1)[1] for s in log.splitlines()
                                    if "warning: " in s)))


def load_seed(root, scene, seed, plan, versions):
    cases = root / "cases"
    case = cases / ("ct" + scene)
    record = dict(seed=seed, jobs={}, arms={})
    expected_packets = None
    for method in ("standard", "woodcock"):
        entry = st.read(root / f"{scene}-{seed}-{method}.json")
        st.check(re.fullmatch(st.RUN_ID, entry["job"]), "任务编号无效。")
        folder = root / "results" / entry["job"]
        st.check(not folder.is_symlink() and st.sha(folder / records.RECEIPT) == entry["receipt"],
                 "任务校验记录已改变。")
        result = records.verify(folder, cases)
        cfg = run.config(cases, case.name, method, seed, plan)
        st.check(result["config"] == cfg and result["devices"]["gpu"]["flight"]["mode"] == method,
                 "配对条件或实际追踪方法不同。")
        version = st.read(folder / "version.json")
        st.check(all(version.get(k) == v for k, v in versions.items()) and
                 version["case_digest"] == st.sha(case / "case.json") and
                 version["geometry_sha256"] == geometry.sha256(geometry.from_case(case)),
                 "病例、网格或软件版本与试验记录不一致。")
        record["jobs"][method] = entry
        for arm, device in result["devices"].items():
            packets = paired.read_packets(folder / arm, device)
            if expected_packets is None:
                expected_packets = packets
            st.check(packets == expected_packets and len(packets) == plan["packets"] and
                     device["photons"] == st.photons_per_packet(cfg["points"]) * plan["packets"],
                     "初级光子数或逐包样本不同。")
            key = "cpu" if arm == "cpu" else method
            st.check(key not in record["arms"], "不能重复使用同一计算端。")
            record["arms"][key] = capture(folder, result, arm, scene)
    st.check(set(record["arms"]) == set(ARM), "缺少配对计算端。")
    return record


def assess(rows, plan):
    st.check([row["seed"] for row in rows] == plan["seeds"], "种子与预先登记的样本不一致。")
    hashes = set()
    keys = list(rows[0]["arms"]["cpu"]["values"])
    st.check(set(plan["limits_pct"]) <= set(keys), "主指标不完整。")
    for row in rows:
        arms = row["arms"]
        st.check(set(arms) == set(ARM) and all(set(v["values"]) == set(keys) for v in arms.values()),
                 "各端统计区域不同。")
        same = {v["source_hash"] for v in arms.values()}
        st.check(len(same) == 1 and not (hashes & same), "入射光子未配对或不同种子重复采样。")
        hashes.update(same)
    output = {}
    for ref, trial in PAIRS:
        metrics = {}
        for key in keys:
            x, y = ([row["arms"][a]["values"][key] for row in rows] for a in (ref, trial))
            limit = plan["limits_pct"].get(key) if ref == "cpu" else None
            metrics[key] = compare(x, y, floor=plan["reference_floor"], limit=limit)
        state = overall(metrics[k]["status"] for k in plan["limits_pct"]) if ref == "cpu" else "diagnostic"
        output[trial + "_vs_" + ref] = dict(reference=ref, trial=trial, status=state, metrics=metrics)
    return output


def check_regions(case):
    """Only apply the additive region estimator on disjoint fixture samples."""
    grid, region, g = measure.geometry(None, case)
    info = anatomy.verify(case)
    used = {i: set() for i in range(4)}
    slots = measure.slots(info["points"], grid, region, g)
    for meta, ids in slots:
        indices = set(np.ravel_multi_index(ids, grid.shape).tolist())
        seen = used[meta["kind"]]
        st.check(not (seen & indices), "同类区域存在重叠，当前基准要求按并集重新计量。")
        seen.update(indices)
    return dict(shape=g["shape"], spacing_mm=g["spacing_mm"], case_sha256=st.sha(case / "case.json"),
                material_counts=np.bincount(grid.ravel(), minlength=5).tolist(),
                gtv_voxels=int(region.sum()), sites=[m for m, _ in slots])


def replay(before, root, row):
    a = list((before / "results").iterdir())
    st.check(len(a) == 1, "修复前目录应只包含一份对照任务。")
    old = a[0]
    new = root / "results" / row["jobs"]["standard"]["job"]
    results = [records.verify(j, j.parent.parent / "cases") for j in (old, new)]
    st.check(results[0]["config"] == results[1]["config"] and
             st.read(old / "version.json")["case_digest"] == st.read(new / "version.json")["case_digest"],
             "前后任务配置或病例不同。")
    out = dict(before=old.name, after=new.name, arms={})
    for arm in ("cpu", "gpu"):
        packets = [paired.read_packets(j / arm, r["devices"][arm]) for j, r in zip((old, new), results)]
        st.check(packets[0] == packets[1], "前后光子样本不同。")
        paths = [j / (arm + ".f32") for j in (old, new)]
        x, y = [np.fromfile(p, "<f4") for p in paths]
        out["arms"][arm] = dict(voxels=len(x), changed=int(np.count_nonzero(x != y)),
                                max_abs=float(np.max(abs(y-x))), hashes=[st.sha(p) for p in paths])
    return out


def fmt(value):
    return "—" if value is None else f"{value:+.3f}%"


def interval(m):
    bounds = m["ci95_pct"]
    return " 至 ".join(map(fmt, bounds)) if bounds else m["reason"]


def markdown(report):
    plan = report["protocol"]
    lines = ["# 晶格剂量精度对照", "",
             f"**本组判定　{STATE[report['status']]}**　每个体模使用 {len(plan['seeds'])} 组独立种子，"
             f"每组 {plan['packets']} 包，每端每组 {report['photons']:,} 个初级光子。"
             "三端逐包核对，标准 GPU 和 Woodcock 共用同一次 Geant4 参考。", "",
             "以每个种子的配对均值为一个独立样本。对均值之比采用双侧 95% Fieller 区间，"
             "计入 Geant4 的不确定度。区间完全位于容差内才通过，完全位于一侧外才超限，"
             "跨界或参考量不足时不能判为通过。所有主指标均通过才通过该组。", "",
             "原始剂量单位为 μGy/百万入射光子。近邻中点与沿连线搜索的剂量最低点分别定义，"
             "本次只测前者。这是固定样本科研回归，不能据此判定每个体素或临床精度。", ""]
    if report.get("replay"):
        lines += ["## 同种子修复前后回放", ""]
        for arm, item in report["replay"]["arms"].items():
            lines.append(f"- {arm.upper()} 的 {item['voxels']:,} 个体素中有 {item['changed']:,} 个数值改变，"
                         f"最大绝对差 {item['max_abs']:.5g}，"
                         f"文件摘要{'一致' if len(set(item['hashes'])) == 1 else '不同'}。")
        lines.append("")
    for scene, data in report["scenes"].items():
        g = data["geometry"]
        dims, spacing = (" × ".join(f"{v:g}" for v in g[key]) for key in ("shape", "spacing_mm"))
        lines += [f"## {SCENE[scene]}", "", f"{dims} 体素，间距 {spacing} mm，GTV 含 {g['gtv_voxels']:,} 个体素。", "",
                  "| 试验端 / 参考端 | 区域 | 相对差 | 95% 区间 | 容差 | 判定 |",
                  "|---|---|---:|---:|---:|---|"]
        for pair in data["comparisons"].values():
            name = ARM[pair["trial"]] + " / " + ARM[pair["reference"]]
            for key in run.LIMITS:
                m = pair["metrics"][key]
                tol = f"±{m['limit_pct']:g}%" if m["limit_pct"] is not None else "—"
                lines.append(f"| {name} | {LABEL[key]} | {fmt(m['pct'])} | {interval(m)} | {tol} | {STATE[m['status']]} |")
        lines += ["", "下列局部极值按相对差绝对值筛选，只作排查。", ""]
        for arm in ("standard", "woodcock"):
            metrics = data["comparisons"][arm + "_vs_cpu"]["metrics"]
            for kind in ("核心 ", "近邻中点 ", "界面 "):
                selected = [k for k, m in metrics.items() if k.startswith(kind) and m["ci95_pct"] is not None]
                if selected:
                    worst = max(selected, key=lambda k: abs(metrics[k]["pct"]))
                    m = metrics[worst]
                    lines.append(f"- {ARM[arm]} 的{worst}相对差 {fmt(m['pct'])}，95% 区间 {interval(m)}。")
        lines.append("")
        if scene == "layers":
            lines += ["界面沿 x 轴排列。每侧取紧邻界面的一个体素厚度，y 和 z 均取 ±40 mm。"
                      "各层自左至右为水、空气、肺、水、软组织、骨、水。", ""]
        if any(v["geometry_caution"] for r in data["rows"] for v in r["arms"].values()):
            lines += ["GPU 日志含 ORANGE 安全距离警告。各材料沉积、带电粒子边界计数和剩余能量已保留，"
                      "这些诊断量本身不能确定偏差成因。", ""]
    lines += ["## 复核材料", "", "逐球、球壳、中点与界面结果见 [metrics.csv](metrics.csv)。"
              "逐种子数值、入射摘要、输运和复制耗时、原始任务编号见 [baseline.json](baseline.json)。"
              "传输与计算合计耗时仅供复查，本表未进行等精度加速比较。", ""]
    return "\n".join(lines)


def analyse(root, before=None):
    plan = st.read(root / "protocol.json")
    st.check(plan == run.protocol(plan["scenes"], plan["seeds"], plan["packets"], plan["threads"]),
             "登记方案与当前分析程序不匹配。")
    sources = st.read(root / "sources.json")
    st.check(sources["tests"] == {p.name: st.sha(p) for p in
                                 (Path(run.__file__), Path(run.demo.__file__))},
             "生成体模或运行试验的脚本已改变，请使用登记的版本。")
    report = dict(protocol=plan, sources=sources, scenes={})
    states = []
    for scene in plan["scenes"]:
        g = check_regions(root / "cases" / ("ct" + scene))
        rows = [load_seed(root, scene, seed, plan, sources["versions"]) for seed in plan["seeds"]]
        comparisons = assess(rows, plan)
        if before and scene == "native":
            report["replay"] = replay(before, root, rows[0])
        report["scenes"][scene] = dict(geometry=g, comparisons=comparisons, rows=rows)
        states.extend(item["status"] for item in comparisons.values() if item["reference"] == "cpu")
        report["photons"] = rows[0]["arms"]["cpu"]["photons"]
    report["status"] = overall(states)
    return report


def save(report, out):
    out.mkdir(parents=True, exist_ok=False)
    st.write(out / "baseline.json", report)
    st.write(out / "summary.md", markdown(report).encode("utf8"))
    with (out / "metrics.csv").open("x", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["体模", "试验端", "参考端", "区域", "种子数", "参考剂量", "试验剂量",
                         "绝对差", "差值标准误", "相对差%", "95%下限%", "95%上限%", "容差%", "判定"])
        for scene, data in report["scenes"].items():
            for pair in data["comparisons"].values():
                for key, m in pair["metrics"].items():
                    writer.writerow([SCENE[scene], ARM[pair["trial"]], ARM[pair["reference"]],
                                     LABEL.get(key, key), m["n"], m["reference"], m["trial"], m["delta"],
                                     m["se"], m["pct"], *(m["ci95_pct"] or [None, None]), m["limit_pct"],
                                     STATE[m["status"]]])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--before", type=Path, help="可选的单次同配置原生 CT 对照")
    p.add_argument("--output", type=Path, required=True, help="新的报告目录")
    args = p.parse_args()
    if args.output.exists():
        p.error("报告目录已存在，不覆盖。")
    report = analyse(args.input, args.before)
    save(report, args.output)
    print(STATE[report["status"]], args.output / "summary.md")


if __name__ == "__main__":
    main()
