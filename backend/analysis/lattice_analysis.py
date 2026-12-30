"""Read-only, offline lattice analysis of completed Studio scoring archives."""
from __future__ import annotations

import argparse
import csv
import io
import json
from pathlib import Path
import zipfile

from lattice_analysis_archive import Archive
from lattice_analysis_stats import evaluate
from settings import check

ASSETS = Path(__file__).resolve().parent / "ui" / "reports"


def analyze(job, *, reference=None, draws=3000, seed=20261226):
    """Analyze one CPU/GPU task, a dual-engine run or a matched GPU/CPU pair."""
    candidate = Archive(job)
    refs = [candidate]
    if reference is not None:
        check(candidate.arm == "gpu" and candidate.cfg["engine"] == "gpu",
              "只有单端 GPU 任务可以另指定 CPU 参考。")
        refs.append(Archive(reference, "cpu"))
    elif candidate.cfg["engine"] == "pair":
        refs.append(Archive(job, "cpu"))
    return evaluate(refs, draws, seed)


def profile_csv(result):
    """One row per physical line and engine. No names or patient identifiers."""
    out = io.StringIO(newline="")
    w = csv.writer(out, lineterminator="\n")
    keys = ("owner", "a", "b", "direction", "length_mm", "step_mm", "samples", "mid_radius_mm")
    metrics = ("status", "peak_mean", "valley", "pvdr", "valley_mm", "valley_offset_mm",
               "mid", "mid_sphere", "dip_width_mm", "uncertainty")
    w.writerow((*keys, "engine", *metrics, "pvdr_p025", "pvdr_p975", "valley_repeat",
                "valley_offset_p025_mm", "valley_offset_p975_mm", "gpu_vs_cpu_pct",
                "gpu_vs_cpu_p025_pct", "gpu_vs_cpu_p975_pct", "dose_units"))
    for p in result["pairs"]:
        for engine, row in p["arms"].items():
            limits = row["intervals"] or {}
            diff = (p.get("difference") or {}) if engine == "gpu" else {}
            w.writerow((*(p[k] for k in keys), engine, *(row.get(k) for k in metrics),
                        *(limits.get("pvdr") or (None, None)), limits.get("valley_repeat"),
                        *(limits.get("valley_offset_mm") or (None, None)), diff.get("pct"),
                        *(diff.get("interval_pct") or (None, None)), result["doses"]))
    return out.getvalue()


def _script(data):
    return (json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
            .replace("&", "\\u0026").replace("<", "\\u003c").replace(">", "\\u003e"))


def _page(payload, start, connect=""):
    template = (ASSETS / "lattice-analysis.html").read_text(encoding="utf-8")
    return (template.replace("@@STYLE@@", (ASSETS / "lattice-analysis.css").read_text(encoding="utf-8"))
            .replace("@@SCRIPT@@", (ASSETS / "lattice-analysis.js").read_text(encoding="utf-8"))
            .replace("@@START@@", start).replace("@@CONNECT@@", connect)
            .replace("@@DATA@@", payload)).encode("utf-8")


def html(result):
    """Return a local self-contained report. There are no external assets or requests."""
    payload = _script(dict(result=result, csv=profile_csv(result)))
    return _page(payload, """
try {
  displayLattice(JSON.parse(document.getElementById("payload").textContent));
} catch {
  document.querySelector("main").hidden = true;
  document.getElementById("load").hidden = false;
  document.getElementById("loadTitle").textContent = "报告数据不完整";
  document.getElementById("loadMessage").textContent = "请重新生成分析报告，或查看配套 CSV 和 JSON 文件。";
}
""")


def web_shell():
    """Only the workbench shell can issue a POST. The offline page has no loader."""
    return _page("null", (ASSETS / "lattice-loader.js").read_text(encoding="utf-8"),
                 "connect-src 'self'; ")


def _new_output(directory, sources):
    folder = Path(directory).resolve()
    check(not folder.exists(), "输出目录应为新目录，不会覆盖已有报告。")
    for root in sources:
        check(not folder.is_relative_to(Path(root).resolve()), "输出目录应位于原始归档之外。")
    return folder


def export(result, directory):
    """Create a new research bundle. Never replace a pre-existing output."""
    out = _new_output(directory, ())
    files = {
        "lattice.json": (json.dumps(result, ensure_ascii=False, indent=2,
                                     allow_nan=False)+"\n").encode("utf-8"),
        "pairs.csv": profile_csv(result).encode("utf-8-sig"),
        "index.html": html(result),
    }
    out.mkdir(parents=True)
    for name, data in files.items():
        with (out / name).open("xb") as f:
            f.write(data)
    return out / "index.html"


def main(argv=None):
    parser = argparse.ArgumentParser(description="仅用已完成的独立剂量计分归档复核晶格峰谷，不启动模拟。")
    parser.add_argument("job", type=Path, help="已完成的 GPU、CPU 或双端任务目录")
    parser.add_argument("--reference", type=Path, help="与单端 GPU 同输入、同种子的 CPU 参考目录")
    parser.add_argument("--output", type=Path, required=True, help="归档之外的新建报告目录")
    parser.add_argument("--draws", type=int, default=3000, help="种子重抽样次数，0 只分析最终剂量")
    parser.add_argument("--seed", type=int, default=20261226, help="重抽样随机种子，不修改模拟种子")
    args = parser.parse_args(argv)
    try:
        out = _new_output(args.output, [p for p in (args.job, args.reference) if p])
        data = analyze(args.job, reference=args.reference, draws=args.draws, seed=args.seed)
        print(export(data, out))
    except (OSError, ValueError, KeyError, TypeError, zipfile.BadZipFile) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

