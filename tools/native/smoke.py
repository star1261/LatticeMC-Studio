"""A deliberately small functional check. No clinical inputs or accuracy claims."""
from __future__ import annotations

import math
import os
from pathlib import Path
import sys
import time

import numpy as np

SOURCE = Path.cwd()
sys.path[:0] = [str(SOURCE), str(SOURCE / "tests")]
import accuracy_run
import integration_density
import measure
import paired
import records
import settings as st
import workbench


def inspect(job, case, cfg, result, scenario):
    st.check(result["matched"] and result["statistics"]["paired"], "未匹配两端初级光子。")
    gpu, cpu = (result["devices"][key] for key in ("gpu", "cpu"))
    expected = "studio-rect-2" if scenario == "water" else "studio-rect-3"
    st.check(gpu["ct_navigation"] == expected, "未使用待测 CT 导航库。")
    st.check(gpu["steps"] > 0 and gpu["iterations"] > 0 and gpu["device"] and
             cpu["device"].startswith("Geant4") and cpu["steps"] is None,
             "未同时取得 Geant4 CPU 和 CUDA 设备的输运记录。")
    st.check(paired.read_packets(job / "cpu", cpu) == paired.read_packets(job / "gpu", gpu)
             and st.sha(job / "cpu/incident.csv") == st.sha(job / "gpu/incident.csv"),
             "两端的入射光子记录不同。")
    shape = st.read(case / "case.json")["geometry"]["shape"]
    summary = dict(job=job.name, shape=shape, navigation=expected, source=gpu["source_hash"],
                   photons=gpu["photons"], gtv_difference_pct=result["change_pct"],
                   dose_unit="µGy / 10^6 incident photons", gpu_steps=gpu["steps"],
                   gpu_iterations=gpu["iterations"], arms={})
    for arm in ("cpu", "gpu"):
        data = result["devices"][arm]
        grid = np.fromfile(job / (arm + ".f32"), dtype="<f4")
        st.check(grid.size == math.prod(shape) and np.all(np.isfinite(grid)) and
                 np.all(grid >= 0) and np.any(grid > 0), "无有效三维剂量 " + arm)
        mean, energy = data["gtv"]["mean"], data["total_mev"]
        st.check(math.isfinite(mean) and mean > 0 and math.isfinite(energy) and energy > 0
                 and data["photons"] == cfg["packets"] * st.photons_per_packet(cfg["points"]),
                 "入射光子数或能量统计异常 " + arm)
        summary["arms"][arm] = dict(device=data["device"], gtv_mean=mean, deposited_mev=energy,
                                   positive_voxels=int(np.count_nonzero(grid)))
    if scenario == "water":
        # This synthetic CT has unit density throughout. At 2.5 mm pitch the
        # mass of each voxel is 0.015625 g. Check every dose independently.
        for arm in ("cpu", "gpu"):
            deposited = np.fromfile(job / arm / "energy.f64", dtype="<f8")
            expected_dose = deposited * st.DOSE_FACTOR / summary["photons"] / (2.5 ** 3)
            measured = np.fromfile(job / (arm + ".f32"), dtype="<f4")
            measure.close(measured, expected_dose, "水箱能量与剂量不一致。", rtol=7.e-8, atol=1.e-15)
    else:
        checks = integration_density.verify(job, case, cfg, result, "woodcock")
        summary["media"] = checks["media"]
    st.check((job / "report.html").stat().st_size > 0, "缺少可读的剂量报告。")
    return summary


def run(root):
    st.check(root.is_dir() and not any(root.iterdir()) and not root.is_symlink(),
             "合成测试只能使用新建的空数据目录。")
    cases, results = root / "cases", root / "results"
    results.mkdir()
    versions = records.provenance()
    rows = {}
    for scenario in ("water", "density"):
        start = time.monotonic()
        if scenario == "water":
            case = cases / accuracy_run.prepare(root, "water")
        else:
            case = integration_density.prepare(root, "woodcock")
        cfg = dict(st.example(cases, case.name), engine="pair", packets=100, threads=min(8, os.cpu_count() or 1),
                   seed=171003529, adaptive=False, save_grid=True)
        if scenario == "density":
            cfg["flight"] = "woodcock"
        cfg = st.validated(cfg, cases)
        job = records.request(results, cases, cfg)
        print(scenario, job, flush=True)
        workbench.launch(job, lambda n, message: print(f"{n}% {message}", flush=True))
        records.finalize(job, cases, measure.evaluate(job, cases, cfg), compact=False)
        row = inspect(job, case, cfg, records.verify(job, cases), scenario)
        st.check(records.provenance() == versions, "计算期间源码发生变化。")
        row["seconds"] = round(time.monotonic() - start, 3)
        rows[scenario] = row
        print("通过", scenario, row, flush=True)
    st.write(root / "smoke.json", {"functional_only": True, "scenarios": rows})


if __name__ == "__main__":
    run(Path(os.environ["LATTICE_DATA"]))
