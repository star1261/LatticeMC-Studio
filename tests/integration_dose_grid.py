"""Local end-to-end dose grid checks. Outputs must be a new directory.

Run against a pinned Studio tree on Windows with the Geant4/CUDA runtime.
Only synthetic fixtures are accepted. Every comparison uses the same steps
in the same run. This checks tally arithmetic, not transport accuracy.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys
import time

import numpy as np
import pydicom

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
import accuracy_run as benchmark
import anatomy
import geometry as geo
import measure
import records
import settings as st
import synthetic_ct
import workbench

TRIALS = {
    "water": ("water", {"spacing_mm": "native"}),
    "matched": ("native", {"spacing_mm": "native"}),
    "offset": ("native", {"spacing_mm": [5.5, 9.25, 3.1]}),
    "fine": ("native", {"spacing_mm": [.1]*3, "bounds_rel_mm": [[-3, 3], [-4, 4], [-5, 5]]}),
    "layers": ("layers", {"spacing_mm": [1.3, 2., 3.7],
                          "bounds_rel_mm": [[-40, 40], [-30, 30], [-25, 25]]}),
    "native01": ("native01", None),
    "legacy": ("legacy", None),
}


def fine_ct(root):
    """A 51.2 by 25.6 by 25.6 mm synthetic CT, 0.1 mm in all directions."""
    folder = root / "fine-fixture"
    folder.mkdir()
    image = folder / "reference"
    dimensions = [512, 256, 256]
    axes = [np.round((np.arange(n)-(n-1)/2)*.1, 2) for n in dimensions]

    def render(x, y, z, virtual):
        row = np.where(x < -22., -980, np.where(x > 22., 920, -90))
        return np.broadcast_to(row+1024, (len(y), len(x))).astype("<u2"), 1, -1024

    ids = synthetic_ct.write_images(image, False, grid=axes, spacing=(.1,)*3, render=render,
                                    series="fine")
    # Use the standard synthetic reference chain. Replace the example
    # rectangle with a smaller one inside this field of view before import.
    synthetic_ct.write_structure(image, ids, levels=axes[2], series_key="fine")
    rt = pydicom.dcmread(image / "structure.dcm")
    contours = []
    for record in rt.ROIContourSequence[0].ContourSequence:
        z = axes[2][record.ContourNumber-1]
        if abs(z) > 10.:
            continue
        xyz = synthetic_ct.CENTER + np.array([[-20, -10, z], [20, -10, z],
                                             [20, 10, z], [-20, 10, z]])
        record.ContourData = [f"{v:.3f}" for v in xyz.ravel()]
        contours.append(record)
    rt.ROIContourSequence[0].ContourSequence = contours
    rt.save_as(image / "structure.dcm", enforce_file_format=True)
    points = folder / "points.fcsv"
    with points.open("x", encoding="utf8", newline="") as file:
        file.write("# CoordinateSystem = LPS\n")
        file.write("# columns = id,x,y,z,ow,ox,oy,oz,vis,sel,lock,label,desc,associatedNodeID\n")
        writer = csv.writer(file)
        for i, x in enumerate((-13., 13.)):
            writer.writerow([f"p{i}", *(synthetic_ct.CENTER + [x,0.,0.]), 1,0,0,0,1,1,0,f"P{i}","",""])
    key = "ctfine"
    case = root / "cases" / key
    anatomy.extract(image, image, points, case)
    g = anatomy.verify(case)["geometry"]
    st.check(g["shape"] == dimensions and g["spacing_mm"] == [.1]*3 and
             g["material"]["shape"] == g["dose"]["shape"] == dimensions and
             g["material"]["spacing_mm"] == g["dose"]["spacing_mm"] == [.1]*3 and
             np.allclose(g["center_mm"], synthetic_ct.CENTER, atol=1.e-10, rtol=0),
             "精细 CT 导入时网格发生变化。")
    return key


def aligned_slices(g, spec):
    cells = []
    for (lo, hi), half, pitch in zip(spec["bounds_rel_mm"], g["half_mm"], g["spacing_mm"]):
        first, last = (lo+half)/pitch, (hi+half)/pitch
        st.check(abs(first-round(first)) < 1.e-10 and abs(last-round(last)) < 1.e-10,
                 "验证框必须与原始材料网格边界对齐。")
        cells.append(slice(round(first), round(last)))
    return tuple(cells)


def compare(job, case, result, name):
    g = geo.from_case(case)
    if name == "native01":
        for arm in st.modes(result["config"]):
            st.check((job / (arm+".f32")).stat().st_size == 4*512*256*256 and
                     (job / arm / "energy.f64").stat().st_size == 8*512*256*256 and
                     st.sha(job / arm / "ct-material.u8") == st.sha(case / "ct-material.u8"),
                     "精细 CT 计分或材料数组被改变。")
        return dict(geometry=geo.sha256(g), center_mm=g["center_mm"], spacing_mm=g["spacing_mm"],
                    shape=g["shape"], cells=geo.count(g), photons=result["devices"]["cpu"]["photons"])
    if name == "legacy":
        st.check(g["kind"] == geo.KIND_LEGACY and g["legacy_pitch_mm"] == 1 and
                 np.allclose(g["center_mm"], synthetic_ct.CENTER, atol=1.e-7, rtol=0),
                 "旧版 1 mm 几何中心错误。")
        return dict(geometry=geo.sha256(g), center_mm=g["center_mm"])
    report = result["independent_grid"]
    spec = report["grid"]
    if name == "fine":
        st.check(spec["shape"] == [60, 80, 100] and spec["spacing_mm"] == [.1]*3,
                 "0.1 mm 网格尺寸错误。")
    box = aligned_slices(g, spec)
    labels = np.fromfile(case / "ct-material.u8", dtype="u1").reshape(g["shape"])
    expected = float(np.sum(measure.MASS[labels[box]]))*g["voxel_volume_mm3"]*.001
    st.check(np.isclose(report["grams"], expected, atol=1.e-10, rtol=1.e-11),
             "与原始材料体素直接求和的质量不同。")
    summary = dict(shape=spec["shape"], spacing_mm=spec["spacing_mm"], grams=expected,
                   coverage=report["coverage"], arms={})
    for arm in st.modes(result["config"]):
        folder = job / arm
        native = np.memmap(folder / "energy.f64", dtype="<f8", mode="r", shape=tuple(g["shape"]))
        measured = np.memmap(folder / "dose-grid-energy.f64", dtype="<f8", mode="r",
                             shape=tuple(spec["shape"]))
        reference = float(np.sum(native[box]))
        value = float(np.sum(measured))
        st.check(reference > 0 and np.isclose(reference, value, rtol=1.e-8, atol=1.e-10),
                 f"{arm} 局部网格能量与同一步的原生网格不一致 {reference} / {value}")
        if spec["native"]:
            st.check(np.allclose(native, measured, atol=1.e-10, rtol=1.e-8),
                     f"{arm} 相同分辨率能量逐体素不一致。")
        summary["arms"][arm] = dict(reference_mev=reference, independent_mev=value,
                                    relative_error=value/reference - 1.)
    return summary


def run(root, names, threads):
    st.check(len(names) == len(set(names)), "请勿重复指定同一任务。")
    root.mkdir(parents=True, exist_ok=False)
    results, cases = root / "results", root / "cases"
    results.mkdir()
    versions = records.provenance()
    st.write(root / "protocol.json", dict(names=names, trials=TRIALS, versions=versions,
                                          threads=threads, packets=100, seed=benchmark.SEEDS[0]))
    prepared = {}
    for name in names:
        scene, spec = TRIALS[name]
        if scene not in prepared:
            if scene == "native01":
                key = fine_ct(root)
            elif scene == "legacy":
                folder, key = root / "one-mm-fixture", "ctlegacy"
                synthetic_ct.create(folder)
                image = folder / "reference"
                anatomy.extract(image, image, folder / "lattice.fcsv", cases / key, pitch=1)
                anatomy.verify(cases / key)
            else:
                key = benchmark.prepare(root, scene)
            prepared[scene] = key
        key = prepared[scene]
        cfg = dict(st.example(cases, key), packets=100, engine="pair", seed=benchmark.SEEDS[0],
                   threads=threads, adaptive=False, save_grid=True)
        if spec:
            cfg["dose_grid"] = spec
        if name == "layers":
            cfg["flight"] = "woodcock"
        st.check(records.provenance() == versions, "程序在试验中途发生改变。")
        start = time.monotonic()
        job = records.request(results, cases, cfg)
        print(name, job.name, flush=True)
        workbench.launch(job, lambda n, t: None)
        result = measure.evaluate(job, cases, cfg)
        records.finalize(job, cases, result, compact=True)
        result = records.verify(job, cases)
        report = compare(job, cases / key, result, name)
        st.check(records.provenance() == versions and result["matched"], "程序或两端入射样本发生变化。")
        report.update(job=job.name, receipt=st.sha(job / records.RECEIPT),
                      seconds=time.monotonic()-start)
        st.write(root / (name+".json"), report)
        print("PASS", name, report, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--trials", nargs="+", choices=tuple(TRIALS), default=list(TRIALS))
    parser.add_argument("--threads", type=int, default=8, choices=range(1, 17))
    options = parser.parse_args()
    run(options.output.resolve(), options.trials, options.threads)
