"""Recompute every covered site in an integration_queue archive without writing to it."""
from __future__ import annotations

import argparse
from collections import Counter
import math
from pathlib import Path

from review_online import fixture
import review_data
import server
from settings import check


def cross_check(root):
    view = review_data.Review(fixture(root), server.signature)
    entries = view.process(dict(op="list"))["studies"]
    counts = Counter()
    relative = absolute = 0.
    for entry in entries:
        study = view.study(entry["id"])
        picks = [dict(id=entry["id"], arm=arm) for arm in study.dose]
        for row in study.record["locations"]:
            if row["role"] != "site" or row["state"] != "full":
                continue
            region = dict(kind="sphere", center_mm=(study.center+row["center"]).tolist(),
                          radius_mm=row["rmax_mm"])
            if row["rmin_mm"]:
                region.update(kind="shell", inner_mm=row["rmin_mm"])
            data = view.process(dict(op="region", region=region, picks=picks))
            for result, arm in zip(data["items"], study.dose, strict=True):
                check(result["cells"] == row["cells"] and abs(row["grams"]-result["grams"]) < 1.e-9,
                      "新增区域没有重现原始统计体素或质量。")
                expected, values = row["stats"][arm], result["values"]
                check(math.isclose(expected["mean"], values["mean"], rel_tol=1.e-7, abs_tol=1.e-43),
                      "从浮点剂量网格重新积分得到的均值不一致。")
                diff = abs(values["mean"]-expected["mean"])
                relative = max(relative, diff/max(expected["mean"], 1.e-30))
                mode = study.record["storage"]
                counts[mode] += 1
                if mode == "compact":
                    check(result["reason"] == "compact" and values["se"] is None, "精简模式错误估算了标准误。")
                else:
                    check(result["complete_blocks"] and math.isclose(values["se"], expected["se"],
                          rel_tol=1.e-10, abs_tol=1.e-44), "原始逐批标准误未能重现。")
                    absolute = max(absolute, abs(values["se"]-expected["se"]))
        view.unchanged(study)
    check(all(counts[k] > 0 for k in ("standard", "compact", "full")), "未覆盖三种保存模式。")
    print("PASS", len(entries), "jobs,", sum(counts.values()), "means", dict(counts),
          "max relative mean difference", relative, "max absolute SE difference", absolute)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    cross_check(parser.parse_args().root.resolve())
