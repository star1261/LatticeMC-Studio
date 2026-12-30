"""Fixed-sample, synthetic end-to-end baseline. Never accepts patient inputs."""
from __future__ import annotations

import argparse
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
import anatomy
import measure
import paired
import records
import settings as st
import synthetic_ct as demo
import workbench

SCENES = ("native", "water", "layers")
SEEDS = (171003529, 305899143, 493857013, 657174833, 872469317)
LIMITS = {"gtv": 1., "core": 2., "midpoint": 3.}
# Analysis floor in microgray per million incident photons, not a clinical criterion.
REFERENCE_FLOOR = 1.e-9
EDGES = (-50., -35., -15., 15., 35., 50.)
HU = (-90, -980, -660, -90, 64, 920, -90)


def protocol(scenes, seeds, packets, threads):
    st.check(scenes and set(scenes) <= set(SCENES) and len(set(scenes)) == len(scenes),
             "试验体模缺失、重复或未知。")
    st.check(len(set(seeds)) == len(seeds) >= 3 and
             all(type(v) is int and 1 <= v <= 10**9 for v in seeds),
             "请提供至少三个互不重复的有效随机种子。")
    st.check(type(packets) is int and 100 <= packets <= st.SEGMENT_LIMIT and packets % 50 == 0,
             "固定样本要求单段运行且包数是 50 的倍数。")
    st.check(type(threads) is int and 1 <= threads <= 16, "CPU 线程数应为 1 到 16。")
    return dict(format="studio-accuracy-1", scenes=list(scenes), seeds=list(seeds),
                packets=packets, threads=threads, confidence=.95, limits_pct=LIMITS,
                reference_floor=REFERENCE_FLOOR, method="paired-seed-fieller",
                spectrum="6mv", adaptive=False, arms=["cpu", "standard", "woodcock"])


class UniformWater(anatomy.Scan):
    """Only the generated water phantom lacks the normal CT dynamic range."""

    @staticmethod
    def check_hu_range(volume):
        st.check(np.all(volume == -90), "合成水箱必须每个体素都是水等效输入。")


def prepare(root, scene):
    """Same seven physical points for all fixtures, two matched 300 mm boxes."""
    key = "ct" + scene
    folder = root / (scene + "-fixture")
    image = folder / "reference"
    points = folder / "lattice.fcsv"
    if scene == "native":
        demo.create(folder)
    else:
        st.check(scene in ("water", "layers"), "未知合成体模。")
        folder.mkdir()
        axis = (np.arange(120) - 59.5) * 2.5

        def render(x, y, z, virtual):
            row = np.full(len(x), -90) if scene == "water" else np.take(
                HU, np.searchsorted(EDGES, x, side="right"))
            return np.broadcast_to(row + 1024, (len(y), len(x))).astype("<u2"), 1, -1024

        ids = demo.write_images(image, False, grid=(axis,) * 3, spacing=(2.5,) * 3,
                                render=render, series=scene)
        demo.write_structure(image, ids, levels=axis, series_key=scene)
        demo.write_points(points)
    case = root / "cases" / key
    if scene == "water":
        anatomy._extract_grid(image, image, points, case, mask=None, virtual=False, pitch=None,
                              roi="GTV", structure=None, scan_cls=UniformWater)
    else:
        anatomy.extract(image, image, points, case)
    checked = anatomy.verify(case)
    st.check(checked["points"] == demo.RELATIVE.tolist(), "合成球心坐标不一致。")
    if scene != "native":
        labels = np.fromfile(case / "ct-material.u8", "u1").reshape(120, 120, 120)
        # Independent check on physical thickness and axis order.
        expected = np.ones(120, dtype="u1")
        if scene == "layers":
            expected[40:46], expected[46:54] = 0, 2
            expected[66:74], expected[74:80] = 3, 4
        st.check(np.all(labels == expected[:, None, None]), "分层材料位置不正确。")
    return key


def config(cases, key, method, seed, plan):
    cfg = dict(st.example(cases, key), seed=seed, packets=plan["packets"],
               threads=plan["threads"], spectrum=plan["spectrum"], adaptive=False,
               engine="pair", save_grid=False)
    if method == "woodcock":
        cfg.update(engine="gpu", flight="woodcock")
    else:
        st.check(method == "standard", "未知追踪模式。")
    return st.validated(cfg, cases)


def run(root, plan):
    root.mkdir(parents=True, exist_ok=False)
    results, cases = root / "results", root / "cases"
    results.mkdir()
    versions = records.provenance()
    st.write(root / "protocol.json", plan)
    st.write(root / "sources.json", dict(versions=versions, tests={
        p.name: st.sha(p) for p in (Path(__file__), HERE / "synthetic_ct.py")}))
    keys = {scene: prepare(root, scene) for scene in plan["scenes"]}
    for scene, key in keys.items():
        for seed in plan["seeds"]:
            reference = None
            for method in ("standard", "woodcock"):
                st.check(records.provenance() == versions, "运行期间程序发生改变，已停止混合版本。")
                cfg = config(cases, key, method, seed, plan)
                start = time.monotonic()
                job = records.request(results, cases, cfg)
                print(scene, seed, method, job.name, flush=True)
                workbench.launch(job, lambda n, t: None)
                launched = time.monotonic()
                result = measure.evaluate(job, cases, cfg)
                records.finalize(job, cases, result, compact=True)
                result = records.verify(job, cases)
                devices = result["devices"]
                packets = paired.read_packets(job / "gpu", devices["gpu"])
                if method == "standard":
                    reference = paired.read_packets(job / "cpu", devices["cpu"])
                st.check(reference == packets and len(packets) == plan["packets"],
                         "三端初级光子逐包核对失败。")
                st.check(records.provenance() == versions, "运行期间程序发生改变。")
                row = dict(job=job.name, receipt=st.sha(job / records.RECEIPT),
                           launch_seconds=launched-start, wall_seconds=time.monotonic()-start)
                st.write(root / f"{scene}-{seed}-{method}.json", row)
                print(f'  {row["wall_seconds"]:.2f} s, source {devices["gpu"]["source_hash"]}', flush=True)
    print("Completed", root, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True, help="必须是全新目录")
    p.add_argument("--scenes", nargs="+", choices=SCENES, default=SCENES)
    p.add_argument("--seeds", type=int, nargs="+", default=SEEDS)
    p.add_argument("--packets", type=int, default=100)
    p.add_argument("--threads", type=int, default=4)
    args = p.parse_args()
    plan = protocol(args.scenes, args.seeds, args.packets, args.threads)
    run(args.output.absolute(), plan)


if __name__ == "__main__":
    main()
