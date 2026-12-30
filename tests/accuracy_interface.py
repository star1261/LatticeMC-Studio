"""Prospectively check one interface contrast in a disjoint synthetic cohort.

This follow-up tests a direction selected in a previous run. It cannot
change the original regional decision. Use "register" in a fresh location
for a replay, "run" against exactly that design, then "report".
"""
from __future__ import annotations

import argparse
from pathlib import Path

import accuracy_report as report
from accuracy_report import ARM, run, st, records
from accuracy_stats import compare


SEEDS = (52335869, 729884452, 77994053, 733941277, 481564971, 604342692, 73330376, 253215976, 255672113, 143370284, 807057001, 60413705)
KEY = "界面 -35 mm 右"


def design(baseline):
    history = st.read(baseline)
    plan = run.protocol(["layers"], SEEDS, 500, 8)
    old = history["protocol"]
    st.check(not set(SEEDS).intersection(old["seeds"] + list(run.SEEDS)) and
             old["spectrum"] == plan["spectrum"] and old["packets"] == 500 and
             old["threads"] == 8 and not old["adaptive"], "既有试验参数不匹配或有重复种子。")
    src = st.sha(Path(run.__file__))
    st.check(history["sources"]["tests"][Path(run.__file__).name] == src,
             "合成试验脚本和筛查阶段不同。")
    return dict(schema=1, protocol=plan, primary=KEY, trial="standard", reference="cpu",
                field="layers", slab_x_mm=[-35, -32.5], xy_note="y,z in [-40,40) mm",
                units="microgray-per-million-primaries", prespecified_direction="positive",
                ci="95% paired independent seed Fieller ratio interval, two-sided",
                positive_rule="lower endpoint > 0", opposite_rule="upper endpoint < 0",
                otherwise="inconclusive for direction",
                scope="One fresh independent local contrast. No equivalence limit, no change to prior "
                      "acceptance. All other comparisons exploratory.",
                case_sha256=history["scenes"]["layers"]["geometry"]["case_sha256"],
                run_source=src, previous=st.sha(baseline))


def interpretation(interval):
    if interval is not None:
        if interval[0] > 0:
            return "新样本支持同向正差异"
        if interval[1] < 0:
            return "新样本出现反向负差异"
    return "新样本不足以确认差异方向"


def verify_inputs(baseline, plan_file):
    expected = design(baseline)
    st.check(st.read(plan_file) == expected, "复查登记内容改变。")
    return expected, st.read(baseline)


def analyse(baseline, plan_file, study):
    d, old = verify_inputs(baseline, plan_file)
    st.check(st.read(study / "protocol.json") == d["protocol"] and
             st.sha(study / "cases" / "ctlayers" / "case.json") == d["case_sha256"],
             "新样本体模或计算协议与登记不符。")
    current = report.analyse(study)
    st.check(old["sources"] == current["sources"], "软件版本或合成体模脚本不同。")
    rows = current["scenes"]["layers"]["rows"]
    previous = old["scenes"]["layers"]
    def hashes(data):
        return {x["arms"]["cpu"]["source_hash"] for x in data}
    st.check(not hashes(rows).intersection(hashes(previous["rows"])), "筛查与独立复查出现相同光子输入。")
    values = {arm: [x["arms"][arm]["values"][KEY] for x in rows] for arm in ARM}
    result = compare(values["cpu"], values["standard"], floor=d["protocol"]["reference_floor"])
    st.check(result == current["scenes"]["layers"]["comparisons"]["standard_vs_cpu"]["metrics"][KEY],
             "界面独立复算与综合报告不一致。")
    summary = dict(design_sha256=st.sha(plan_file), selected=KEY,
                   previous=previous["comparisons"]["standard_vs_cpu"]["metrics"][KEY],
                   current=result, outcome=interpretation(result["ci95_pct"]),
                   higher=sum(a > b for a, b in zip(values["standard"], values["cpu"])),
                   lower=sum(a < b for a, b in zip(values["standard"], values["cpu"])),
                   samples=values, seeds=list(SEEDS), photons=current["photons"]*len(rows))
    return current, summary


def markdown(row):
    lines = ["# 空气与低密度肺交界处的独立复查", "", "**"+row["outcome"]+"**", "",
             "固定比较标准 GPU 与 Geant4。取 X ∈ [−35, −32.5) mm，Y、Z 均为 [−40, 40) mm 的低密度肺侧薄层。"
             "该位置在上轮筛查后选定，本轮用全新的配对种子检验方向。", "",
             "| 样本 | 种子数 | 相对差 | 配对 95% 区间 |", "|---|---:|---:|---:|"]
    for name, key in (("上轮筛查", "previous"), ("独立复查", "current")):
        m = row[key]
        lines.append(f"| {name} | {m['n']} | {report.fmt(m['pct'])} | {report.interval(m)} |")
    lines += ["", f"新样本每端 {row['photons']:,} 个光子，标准 GPU 偏高 {row['higher']} 组、"
              f"偏低 {row['lower']} 组。两轮数据分开报告。", "",
              "双侧区间下限大于零才支持同向差异。区间含零时，现有样本不能确认方向，也不能证明不存在差异。"
              "此处没有预设等效容差。其他界面和 Woodcock 结果仅作排查，均不改变原来三个区域的判定。", "",
              "每组剂量的单位为 μGy / 百万初级光子。", "",
              "| 种子 | Geant4 | 标准 GPU | Woodcock |", "|---|---:|---:|---:|"]
    for i, seed in enumerate(row["seeds"]):
        vals = " | ".join(f"{row['samples'][a][i]:.8f}" for a in ("cpu", "standard", "woodcock"))
        lines.append(f"| {seed} | {vals} |")
    lines += ["", "预先登记的设计文件 SHA-256 为 `"+row["design_sha256"]+"`。", ""]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["register", "run", "report"])
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--design", type=Path, required=True)
    parser.add_argument("--study", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.action == "register":
        st.check(not args.study.exists(), "应在运行前锁定新试验目录。")
        st.write(args.design, design(args.baseline))
        print("SHA-256", st.sha(args.design))
    elif args.action == "run":
        d, old = verify_inputs(args.baseline, args.design)
        st.check(records.provenance() == old["sources"]["versions"], "程序已改变，请切回登记的版本。")
        run.run(args.study.resolve(), d["protocol"])
    else:
        if not args.output or args.output.exists():
            parser.error("请用 --output 指定全新的复核报告目录。")
        current, summary = analyse(args.baseline, args.design, args.study)
        report.save(current, args.output)
        st.write(args.output / "interface.json", summary)
        st.write(args.output / "interface.md", markdown(summary).encode("utf8"))
        print(summary["outcome"], report.fmt(summary["current"]["pct"]), report.interval(summary["current"]))


if __name__ == "__main__":
    main()
