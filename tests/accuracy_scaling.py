"""Compare fixed, independently seeded cohorts and nested prefixes of the second run."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

from accuracy_report import LABEL, SCENE, ARM, STATE, analyse, run, st
from accuracy_stats import compare
import accuracy_noise as noise


def prefix(rows, arm, key, packets, floor):
    """Use all independent seeds once. Prefixes overlap and are never pooled."""
    st.check(packets >= 100 and packets % 50 == 0, "样本前缀必须完整包含至少两批。")
    n = packets // 50
    def values(which):
        blocks = [row["arms"][which]["blocks"][key] for row in rows]
        st.check(all(len(v) >= n for v in blocks), "缺少完整配对批次。")
        return [math.fsum(v[:n]) / n for v in blocks]
    return compare(values("cpu"), values(arm), floor=floor)


def ratio(a, b):
    return None if a is None or not b else a/b


def summarize(pilot, study):
    p, q = (r["protocol"] for r in (pilot, study))
    st.check(all(p[k] == q[k] for k in ("spectrum", "adaptive", "method", "limits_pct",
                                        "confidence", "reference_floor", "scenes", "arms")) and
             not set(p["seeds"]).intersection(q["seeds"]) and p["packets"] < q["packets"] and
             pilot["photons"] * q["packets"] == study["photons"] * p["packets"],
             "两次试验需互不重叠且使用相同统计定义和光子分配。")
    for name, sha in pilot["sources"]["versions"]["components"].items():
        if name.startswith(("src/", "physics/", "resources/", "rect/")) or name in (
                "CMakeLists.txt", "settings.py", "measure.py", "paired.py", "geometry.py", "anatomy.py"):
            st.check(study["sources"]["versions"]["components"].get(name) == sha,
                     "物理、计分或分析输入不同，不能归为样本量变化。")
    n1, n2 = (r["photons"] * len(r["protocol"]["seeds"]) for r in (pilot, study))
    output = dict(first=n1, final=n2, expected=math.sqrt(n1/n2), within=math.sqrt(p["packets"]/q["packets"]),
                  status=study["status"], pilot=p, study=q, scenes={}, rows=[])
    levels = sorted({p["packets"], max(p["packets"], q["packets"]//100*50), q["packets"]})
    for scene in q["scenes"]:
        old, new = (r["scenes"][scene] for r in (pilot, study))
        st.check(old["geometry"] == new["geometry"], "体模或统计体素发生改变。")
        rows = new["rows"]
        st.check(not {v["arms"]["cpu"]["source_hash"] for v in old["rows"]}.intersection(
            v["arms"]["cpu"]["source_hash"] for v in rows), "两次试验复用了初级样本。")
        output["scenes"][scene] = dict(label=SCENE[scene], shape=new["geometry"]["shape"],
                                        spacing=new["geometry"]["spacing_mm"])
        for arm in ("standard", "woodcock"):
            for key in run.LIMITS:
                first, final = (item["comparisons"][arm+"_vs_cpu"]["metrics"][key] for item in (old, new))
                trend = [dict(packets=n, **prefix(rows, arm, key, n, q["reference_floor"])) for n in levels]
                for field in ("reference", "trial", "pct_se", "pct"):
                    a, b = trend[-1][field], final[field]
                    st.check(a == b or (None not in (a, b) and np.isclose(a, b, rtol=1.e-10, atol=1.e-12)),
                             "逐批还原的均值或标准误不一致。")
                output["rows"].append(dict(scene=scene, arm=ARM[arm], key=key, region=LABEL[key],
                    first=first, final=final, status=STATE[final["status"]], trend=trend,
                    se_ratio=ratio(final["pct_se"], first["pct_se"]),
                    prefix_ratio=ratio(final["pct_se"], trend[0]["pct_se"])))
    return output


def save(data, out):
    out.mkdir(parents=True, exist_ok=False)
    st.write(out / "scaling.json", data)
    if "diagnostics" in data:
        noise.save(data["diagnostics"], out)
    template = Path(__file__).with_name("accuracy_scaling.html").read_text(encoding="utf8")
    payload = json.dumps(data, ensure_ascii=False, allow_nan=False).replace("<", "\\u003c")
    st.write(out / "index.html", template.replace("/*DATA*/null", payload).encode("utf8"))
    with (out / "uncertainty.csv").open("x", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["体模", "试验端", "主指标", "组别", "独立种子数", "每种子包数", "相对差%",
                         "相对差标准误(百分点)", "95%下限%", "95%上限%", "判定"])
        for row in data["rows"]:
            for name, packets, values in [("首轮", data["pilot"]["packets"], row["first"]),
                *(("复核前缀", v["packets"], v) for v in row["trend"][:-1]),
                ("独立复核", data["study"]["packets"], row["final"])]:
                writer.writerow([SCENE[row["scene"]], row["arm"], row["region"], name, values["n"],
                    packets, values["pct"], values["pct_se"], *(values["ci95_pct"] or [None, None]),
                    STATE[values["status"]]])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pilot", type=Path, required=True)
    p.add_argument("--study", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    if args.output.exists():
        p.error("输出目录已存在，无法覆盖。")
    studies = (analyse(args.pilot), analyse(args.study))
    data = summarize(*studies)
    data["diagnostics"] = noise.evaluate((args.pilot, args.study), studies)
    save(data, args.output)
    for field in ("se_ratio", "prefix_ratio"):
        values = [row[field] for row in data["rows"] if row[field] is not None]
        print(field, len(values), "median", float(np.median(values)) if values else None)


if __name__ == "__main__":
    main()
