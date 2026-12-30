"""Opt-in multi-target transport, report verification and restart checks.

All images and contour files are generated here. The output directory must
not already exist. This tests consistency of the scoring paths, not accuracy
of a particular transport physics model.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
import anatomy
import longjob
import measure
import records
import settings as st
import structures
import synthetic_rois
import workbench

TRIALS = ("local", "singletons", "shared", "resume", "adaptive")


def resumed(job, cases, cfg):
    """Pause after an immutable checkpoint and restore before publishing."""
    def checkpoint(status):
        if status["segments"] == 1 and not (job/"pause.request").exists():
            st.write(job/"pause.request", b"pause\n")

    quiet = lambda *args: None
    try:
        longjob.execute(job, cases, cfg, workbench.launch, quiet, checkpoint)
    except longjob.Paused:
        head = longjob.restore_live(job, cfg)
        st.check(head["segments"] == 1 and head["packets"] == st.segment_plan(cfg)[0],
                 "首个检查点无效。")
    else:
        raise ValueError("未能在首段暂停。")
    (job/"pause.request").unlink()
    longjob.execute(job, cases, cfg, workbench.launch, quiet, quiet)


def verify(job, case, cfg, result, name):
    st.check(result["matched"] and result["statistics"]["paired"], "两端入射样本不一致。")
    meta = anatomy.verify(case)
    group = meta["structures"]
    grid, union, g = measure.geometry(cfg, case)
    rows = result["structures"]
    targets = result["statistics"]["targets"]
    st.check(len(rows) == 5 and len(targets) == 2, "多轮廓记录不完整。")
    pairs = [(r["a"], r["b"]) for r in result["locations"] if r["kind"] == 3]
    expected = {"shared":[(1,3)], "singletons":[]}.get(name, [(1,2),(3,4)])
    st.check(pairs == expected, "跨靶区近邻或缺失中点。")
    for t in targets:
        stats = t["statistics"]
        st.check(bool(stats["regions"][3]) == bool(t["midpoints"]) and
                 bool(stats["core_mid_ratio"]) == bool(t["midpoints"]),
                 "靶区未定义的比值应留空。")
    if name == "shared":
        middle = next(r for r in result["locations"] if r["kind"] == 3)
        core = next(r for r in result["locations"] if r["kind"] == 0 and r["a"] == 2)
        for arm in st.modes(cfg):
            measure.close(middle[arm]["mev"], core[arm]["mev"], "重叠中点和核心的各自读数不一致。")
    for i, entry in enumerate(group["items"]):
        mask = structures.read_mask(case, g, entry)
        mass = float(measure.MASS[grid[mask]].sum() * g["voxel_volume_mm3"]*.001)
        native = rows[i]["native"]
        measure.close(native["grams"], mass, "原生轮廓质量积分失败。")
        for arm, device in result["devices"].items():
            energy = np.memmap(job/arm/"energy.f64", dtype="<f8", mode="r", shape=tuple(g["shape"]))
            amount = float(energy[mask].sum())
            dose = amount * st.DOSE_FACTOR*.001 / (device["photons"] * mass)
            stats = native["arms"][arm]
            measure.close(stats["mean"], dose, "原生剂量图与沉积能量积分不同。", rtol=1.e-7)
            st.check(np.all(np.diff(stats["dvh"]) <= 0), "体积剂量曲线不单调。")
            if name == "local" and i == 2:
                # The crop ends on the right face of x=0. All selected native
                # cells are inside whole dose cells and subcells.
                captured = mask.copy()
                captured[31:] = False
                local_mass = float(measure.MASS[grid[captured]].sum()*g["voxel_volume_mm3"]*.001)
                measure.close(rows[i]["independent"]["grams"], local_mass,
                              "局部器官质量与 CT 积分不一致。")
                local_dose = float(energy[captured].sum()) * st.DOSE_FACTOR*.001 / (device["photons"] * local_mass)
                measure.close(rows[i]["independent"]["arms"][arm]["mean"], local_dose,
                              "局部器官能量积分不同。", rtol=1.e-7)
    if name == "local":
        st.check([r["independent"]["state"] for r in rows] ==
                 ["full", "unscored", "partial", "unscored", "unscored"], "覆盖率状态错误。")
        st.check(all(v is None for v in rows[-1]["independent"]["arms"].values()), "未计分不应有剂量。")
    if st.is_long(cfg):
        saved = result["long_run"]
        st.check(saved["segments"] >= 2 and saved["packets"] == cfg["packets"] and
                 saved["seed_list"] == [st.segment_config(cfg, i)["seed"]
                                        for i in range(saved["segments"])], "重启后分段数据错误。")
    return dict(job=job.name, receipt=st.sha(job/records.RECEIPT), edges=pairs,
                photons=result["devices"]["cpu"]["photons"],
                coverage=[r.get("independent",r["native"])["fraction"] for r in rows],
                long_run=result.get("long_run"))


def run(root, trials, threads):
    st.check(len(set(trials))==len(trials), "同一验证任务不得重复。")
    root.mkdir(parents=True, exist_ok=False)
    cases, results = root/"cases", root/"results"
    results.mkdir()
    versions = records.provenance()
    st.write(root/"protocol.json", dict(trials=trials, versions=versions, threads=threads))
    for name in trials:
        start = time.monotonic()
        key = "ct"+(name if name in ("singletons","shared") else "ordinary")
        case = cases/key
        if not case.exists():
            source = synthetic_rois.create(root/key, sparse=name=="singletons", cross=name=="shared")
            anatomy.extract(destination=case, **source)
        cfg = dict(st.example(cases, key), packets=100, threads=threads, save_grid=True, engine="pair")
        if name == "local":
            cfg["dose_grid"] = dict(spacing_mm=[3.,4.,5.],
                                    bounds_rel_mm=[[-81.,3.],[-180.,180.],[-195.,195.]])
        if name == "singletons":
            cfg["flight"] = "woodcock"
        if name in ("resume","adaptive"):
            cfg.update(long_run=True, adaptive=name=="adaptive", packets=700 if name=="adaptive" else 200)
        st.check(records.provenance()==versions, "验证期间源码出现改变。")
        job = records.request(results, cases, cfg)
        print(name, job.name, flush=True)
        if st.is_long(cfg):
            resumed(job, cases, cfg)
        else:
            workbench.launch(job, lambda *args: None)
            records.finalize(job, cases, measure.evaluate(job, cases, cfg), compact=True)
        result = records.verify(job, cases)
        summary = verify(job, case, cfg, result, name)
        st.check(records.provenance()==versions, "验证期间源码出现改变。")
        summary["seconds"] = time.monotonic()-start
        st.write(root/(name+".json"), summary)
        print("PASS", name, summary, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--trials", nargs="+", choices=TRIALS, default=list(TRIALS))
    parser.add_argument("--threads", type=int, choices=range(1,17), default=8)
    args = parser.parse_args()
    run(args.output.resolve(), args.trials, args.threads)
