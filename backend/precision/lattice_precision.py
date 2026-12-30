"""Research-only offline regional precision review. No transport or job control."""
from __future__ import annotations

import argparse
import csv
import io
import json
from pathlib import Path
import platform
from statistics import median
import zipfile

import numpy as np

import lattice_precision_input as data
import lattice_precision_stats as stats
from settings import check

DEFAULT = Path(__file__).with_name("lattice_precision_protocol.json")
KEYS = ("id","metric","role","direction","owner")
END = ("value","lo","hi","position_mm","positive","mode","error","goal","status","reason")
TIME = ("status","first_met","final_streak","start","start_photons","confirmed","confirmed_photons")
DELTA = ("value","lo","hi","mode","limit","status","reason")
MATERIAL = ("空气","水等效","肺等效","软组织等效","皮质骨等效")
REASONS = dict(no_organ_masks="缺少器官轮廓", no_separate_masks="仅有靶区并集",
               incomplete_region="区域覆盖不完整或质量缺失", no_native_material="缺少同网格材料证据",
               no_neighbours="没有靶内近邻", no_blocks="未保存逐批体素", missing_voxels="部分体素未保存",
               no_complete_segment="预算不足一个完整段", coarse="网格过粗", touching="球体相切或交叠",
               no_sample="球面间无有效采样点", outside="连线超出计分范围", homogeneous="单一材料")


def _fields(obj, keys):
    return [obj.get(k) for k in keys]


def _csv(rows):
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerows(rows)
    return buffer.getvalue().encode("utf-8-sig")


def _endpoint_rows(report):
    yield [*KEYS,"arm", *END, *("stability_"+k for k in TIME),
           *("joint_"+k for k in TIME), *("agreement_"+k for k in DELTA)]
    for row in report["rows"]:
        for arm in report["arms"]:
            state = row["arms"][arm]
            agreement = row.get("agreement",{}) if arm=="gpu" else {}
            yield [*_fields(row,KEYS),arm,*_fields(state["endpoint"],END),
                   *_fields(state["stability"],TIME), *_fields(row.get("joint",{}),TIME),
                   *_fields(agreement,DELTA)]


def _trajectory_rows(report, tracks):
    yield [*KEYS, "arm","segments","effective","photons",*END]
    for cp, checkpoint in zip(report["budget"]["checks"],tracks,strict=True):
        for j,row in enumerate(report["rows"]):
            for arm in report["arms"]:
                yield [*_fields(row,KEYS), arm, cp["segments"],cp["effective"],cp["photons"],
                       *_fields(checkpoint[arm][j],END)]


def _num(value):
    return "—" if value is None else f"{value:.5g}"


def _groups(rows):
    for metric,name in (("target","靶区"),("organ","器官"),("interface","材料界面"),
                        ("core","核心"),("midpoint","中点球"),("inner","内壳"),("outer","外壳")):
        group = [r for r in rows if r["metric"] == metric and r["role"] != "group"]
        if group:
            yield name,group
    for label,metric in (("两侧峰","peaks"),("双峰均值","peak"),("谷值","valley"),("PVDR","pvdr")):
        entries = [r for r in rows if (r["metric"] in ("peak_a","peak_b")
                                        if metric=="peaks" else r["metric"] == metric)]
        for axis in sorted({r["direction"] for r in entries}):
            yield axis+" "+label,[r for r in entries if r["direction"]==axis]


def _stable_summary(rows, arm):
    states = [r["arms"][arm] for r in rows]
    seen = sum(x["endpoint"]["status"]=="met" for x in states)
    stable = sum(x["stability"]["status"]=="stable" for x in states)
    insufficient = sum(x["endpoint"]["status"]=="insufficient" for x in states)
    return f"{seen} / {stable} / {insufficient}"


def _time(state):
    if state["status"] == "stable":
        return f'{state["start"]} → {state["confirmed"]}'
    return {"insufficient":"证据不足","unstable":"尚未稳定","wide":"区间过宽"}[state["status"]]


def _interval(item):
    if "lo" not in item:
        return "证据不足"
    suffix = "%" if item["mode"]=="pct" else " μGy/10⁶"
    return f'{_num(item["value"])} [{_num(item["lo"])}, {_num(item["hi"])}]{suffix}'


def _local_precision(rows, arms):
    lines = ["", "## 局部波动与确认段", "",
             "误差为 95% 区间距点估计较远的一端，表中只汇总可计算相对误差的连线。"
             "确认段按已持续稳定的连线计算。双端要求同时满足两端条件，单端只看该端。"
             "没有稳定项时不估算所需光子数。", ""]
    heads = ["方向与计量项"]+[("Geant4" if a=="cpu" else "GPU")+" 中位 / 最大误差及球对" for a in arms]
    heads.append("稳定项确认段中位数 [范围]")
    lines += ["| "+" | ".join(heads)+" |", "|"+"---|"*len(heads)]
    for label,group in _groups(rows):
        if group[0]["metric"] not in ("peak","valley","pvdr"):
            continue
        cells = [label]
        for arm in arms:
            eligible = [(r["arms"][arm]["endpoint"].get("error"),r["id"].split(":")[1])
                        for r in group if r["arms"][arm]["endpoint"].get("mode")=="pct"]
            if eligible:
                worst, name = max(eligible)
                cells.append(f"{median(x for x,_ in eligible):.2f}% / {worst:.2f}%（{name}）")
            else:
                cells.append("—")
        statuses = [r["joint"] if len(arms)==2 else r["arms"][arms[0]]["stability"] for r in group]
        times = [state["confirmed"] for state in statuses if state["status"]=="stable"]
        cells.append(f"{median(times):g} [{min(times)}, {max(times)}]" if times else "—")
        lines.append("| "+" | ".join(cells)+" |")
    return lines


def overview(report,p):
    plan, rows, arms = report["budget"],report["rows"],report["arms"]
    pair = len(arms) == 2
    names = {"cpu":"Geant4","gpu":"GPU"}
    arm_columns = [names[a] for a in arms]
    headers = ["计量项","数量",*arm_columns]+(["共同稳定","配对限内 / 限外 / 未定"] if pair else [])
    result = ["# 合成晶格局部精度复核", "",
        f'预设 `{p["study"]}`，每端 {plan["used_photons"]:,} 入射光子，'
        f'{plan["used_segments"]} 个完整种子段，共 {len(plan["checks"])} 个检查点。'
        '回顾性探索，不能用于临床放行或在线停机。', ""]
    if plan["capped"]:
        result.extend(["受预设预算限制，超过上限的完整段未纳入。",""])
    if report["adaptive"]:
        result.extend(["原任务采用自适应停止，只展示点估计。",""])
    if not pair:
        result.extend(["单端数据只评估抽样精度，没有同源 Geant4 差值。",""])
    result.extend(["各端同一单元格依次为终点精度达标数、持续稳定数、证据不足数。"
                   "稳定项包含在达标项中。合并区域与单个位置分开，汇总表只数单个球和球对。","",
                   "| "+" | ".join(headers)+" |","|"+"---|"*len(headers)])
    for name, group in _groups(rows):
        cells = [name,str(len(group)),*[_stable_summary(group,a) for a in arms]]
        if pair:
            joint = sum(r["joint"]["status"]=="stable" for r in group)
            within,beyond = [sum(r["agreement"]["status"]==k for r in group) for k in ("within","beyond")]
            cells.extend([str(joint),f"{within} / {beyond} / {len(group)-within-beyond}"])
        result.append("| "+" | ".join(cells)+" |")
    if any(r["role"]=="line" for r in rows):
        result.extend(_local_precision(rows,arms))
    headers = ["质量加权区域",*[x+" 剂量 / 起点 → 确认段" for x in arm_columns]]
    if pair:
        headers += ["GPU 对参考差 [95% 区间]"]
    result.extend(["","## 靶区、核心、器官和界面","",
        "界面按左侧材料统计，括号内为与之相邻的材料。剂量单位为 μGy / 百万入射光子。","",
        "| "+" | ".join(headers)+" |","|"+"---|"*len(headers)])
    for row in rows:
        if row["metric"]=="interface":
            name = MATERIAL[row["material"]]+"（"+MATERIAL[row["next_to"]] + "）"
        elif row["id"] in ("core:group:all","midpoint:group:all","target:all"):
            name = {"core":"合并核心","midpoint":"合并中点球","target":"靶区并集"}[row["metric"]]
        elif row["metric"] in ("organ","target"):
            name = row["id"]
        else:
            continue
        cells = [name]
        for arm in arms:
            item = row["arms"][arm]
            cells.append(_num(item["endpoint"]["value"])+" / "+_time(item["stability"]))
        if pair:
            cells.append(_interval(row["agreement"]))
        result.append("| "+" | ".join(cells)+" |")
    used = sum(not report["adaptive"] and cp["effective"]>=p["min_effective_segments"]
               for cp in plan["checks"])
    result.extend(["","## 检查点与限制","",
         f'{used} 个检查点符合重抽样条件。符合时每点整段重抽样 {p["draws"]:,} 次，重新选峰和谷。'
         f'最低有效段数 {p["min_effective_segments"]}，'
         f'正信号段数至少 {p["min_positive_segments"]}。连续 {p["stable_checks"]} 个点达到精度且相邻漂移受控，'
         '并保持到终点，才计为稳定。前缀重叠，不能充当独立实验。'
         '配对判断仅在固定终点进行，95% 区间为逐项区间，没有校正多重比较。', ""])
    for entry in report["missing"]:
        result.append(f'- `{entry["id"]}`　'+REASONS.get(entry["reason"],entry["reason"]))
    result.extend(["","[预设](protocol.json) · [逐项结果](endpoints.csv) · "
                   "[历史检查点](checkpoints.csv) · [机器可读结果](report.json) · [复核清单](receipt.json)",""])
    return "\n".join(result).encode("utf-8")


def _files(evidence, protocol):
    info, arrays = data.load(evidence)
    p = json.loads(protocol)
    report, tracks = stats.evaluate(info,arrays,p)
    files = {"protocol.json":protocol, "report.json":data.encode(report),
             "endpoints.csv":_csv(_endpoint_rows(report)),
             "checkpoints.csv":_csv(_trajectory_rows(report,tracks)),
             "overview.md":overview(report,p)}
    manifest = dict(schema="lattice-precision-receipt-1",
                    inputs_sha256=data.digest((Path(evidence)/"inputs.json").read_bytes()),
                    samples_sha256=info["samples_sha256"],
                    files={k:data.digest(raw) for k,raw in files.items()},
                    sources={name:data.digest(Path(__file__).with_name(name).read_bytes())
                             for name in ("lattice_precision.py","lattice_precision_stats.py",
                                          "lattice_precision_input.py","lattice_analysis_stats.py")},
                    python=platform.python_version(),numpy=np.__version__)
    files["receipt.json"] = data.encode(manifest)
    return files


def _destination(output, sources):
    out = Path(output).resolve()
    check(not out.exists(), "输出必须为新目录。")
    for path in sources:
        if path is not None:
            check(not out.is_relative_to(Path(path).resolve()),"输出须位于输入和历史记录目录外。")
    return out


def review(evidence, output, protocol=DEFAULT):
    out = _destination(output,[evidence])
    files = _files(evidence,Path(protocol).read_bytes())
    out.mkdir(parents=True)
    for name,raw in files.items():
        with (out/name).open("xb") as f:
            f.write(raw)
    return out/"overview.md"


def verify(evidence, output, protocol=DEFAULT):
    folder = Path(output)
    expected = Path(protocol).read_bytes()
    check((folder/"protocol.json").read_bytes() == expected, "报告使用的预设不同。")
    files = _files(evidence,expected)
    for name,raw in files.items():
        check((folder/name).read_bytes()==raw, "结果、环境或复核依据已改变。"+name)
    return "预设、输入、检查点、逐项结果和复核清单均可重现。"


def main(argv=None):
    parser = argparse.ArgumentParser(description="只读分析指定 33 球合成归档，不启动模拟。")
    group = parser.add_subparsers(dest="cmd", required=True)
    extract = group.add_parser("extract",help="单次读取历史体素数据，保存合成降维证据")
    extract.add_argument("job",type=Path)
    extract.add_argument("--reference",type=Path)
    extract.add_argument("--phantom",required=True,type=Path)
    extract.add_argument("--output",required=True,type=Path)
    for action in ("review","verify"):
        review_parser = group.add_parser(action,help="用小型证据计算新报告" if action=="review" else "按原预设重算并比对报告")
        review_parser.add_argument("evidence",type=Path)
        review_parser.add_argument("report",type=Path)
        review_parser.add_argument("--protocol",type=Path,default=DEFAULT)
    args = parser.parse_args(argv)
    try:
        if args.cmd=="extract":
            dest = _destination(args.output,[args.job,args.reference,args.phantom])
            data.save(dest,*data.extract(args.job,args.phantom,args.reference))
            print(dest/"inputs.json")
        elif args.cmd=="review":
            print(review(args.evidence,args.report,args.protocol))
        else:
            print(verify(args.evidence,args.report,args.protocol))
    except (ValueError,TypeError,KeyError,OSError,zipfile.BadZipFile) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
