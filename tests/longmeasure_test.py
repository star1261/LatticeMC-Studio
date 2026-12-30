"""Deterministic segment ledgers and tiny synthetic grids. No transport launch."""
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import dosegrid
import geometry
import longjob
import longmeasure as lm
import measure
import paired
import records
import settings as st


class LongTallies(unittest.TestCase):
    def setUp(self):
        holder = tempfile.TemporaryDirectory(prefix="long-tally-")
        self.addCleanup(holder.cleanup)
        self.root = Path(holder.name)
        self.cases = self.root / "cases"
        self.case = self.cases / "ctfixture"
        self.case.mkdir(parents=True)
        self.grid = np.array([1, 3, 1, 1, 1, 1, 1, 2], dtype="u1").reshape((2, 2, 2))
        self.target = self.grid != 2
        # 2x2x2 toy grid with 30 mm spacing: the two test points (+-15, 0, 0)
        # sit on voxel centres and keep the required 12.5 mm boundary margin.
        self.geom = geometry.make_native([2, 2, 2], [30.0, 30.0, 30.0], [0.0, 0.0, 0.0])
        self.cfg = dict(st.BASE, layout="custom", points=[[-15., 0., 0.], [15., 0., 0.]],
                        case_id=self.case.name, phantom="case", packets=250, engine="pair", long_run=True)
        st.write(self.case/"case.json", dict(schema=2, z_mm=.5, points=self.cfg["points"],
                                             geometry=self.geom,
                                             geometry_sha256=geometry.sha256(self.geom)))
        st.write(self.case/"audit.json", dict(grid_mm=3, overlay_voxels=int(self.target.sum()),
                                              material_counts=np.bincount(self.grid.ravel(), minlength=5).tolist()))
        self.samples = []
        for j in range(7):
            ids = np.unravel_index([j], self.grid.shape)
            label = int(self.grid[ids][0])
            meta = dict(kind=j//2, a=j%2+1, b=2 if j==6 else None, center=[0, 0, j],
                        label=str(j), grams=.001 * float(measure.MASS[label]),
                        voxels=1, in_gtv=1., mutual=False)
            self.samples.append((meta, ids))
        overrides = patch.multiple(measure,
                                   checked_case=lambda *_: self.case,
                                   geometry=lambda *_: (self.grid, self.target, self.geom),
                                   slots=lambda *_: self.samples)
        overrides.start()
        self.addCleanup(overrides.stop)

    def segment(self, index, values):
        cfg = st.segment_config(self.cfg, index)
        data = self.root / f"segment-{index}"
        data.mkdir()
        st.write(data/"request.json", cfg)
        n = cfg["packets"]//50
        self.assertEqual(n, len(values))
        result = dict(version=st.VERSION, config=cfg,
                      case=dict(case_digest=st.sha(self.case / "case.json")),
                      locations=[dict(meta) for meta, _ in self.samples], devices={})
        for arm in st.modes(cfg):
            folder = data / arm
            folder.mkdir()
            st.write(folder / "ct-geometry.json", dict(
                schema=1, format="studio-ct-geometry-1",
                case_digest=st.sha(self.case / "case.json"),
                geometry_sha256=geometry.sha256(self.geom), geometry=self.geom))
            st.write(folder/"proof.txt", b"fixed proof")
            h = paired.INITIAL
            packets = []
            for i in range(1, cfg["packets"]+1):
                v = cfg["seed"] + i
                packets.append(dict(packet=i, source_hash=v))
                h = ((h ^ v) * paired.PRIME) & paired.MASK
            measure.save_csv(folder/"packet-hashes.csv", packets)
            energy = np.outer(np.array(values, dtype="f8"), np.arange(1., 9.))
            if arm == "gpu":
                energy *= 2.
            raw = energy.sum(axis=0)
            raw.astype("<f8").tofile(folder / "energy.f64")
            for name, span in [("site-blocks.csv", slice(0, 6)), ("midpoint-blocks.csv", slice(6, 7))]:
                measure.save_csv(folder / name, [dict(cumulative_MeV=x)
                                 for x in energy[:, span].cumsum(axis=0).ravel()])
            for j, row in enumerate(result["locations"]):
                row[arm] = dict(mev=float(raw[j]), rse=float(measure.batch_rse(energy[:, j])))
            gtv = energy[:, :7].sum(axis=1)
            result["devices"][arm] = dict(
                packets=cfg["packets"], blocks=n, photons=cfg["packets"]*9600,
                steps=100, hits=20, iterations=2, total_mev=float(raw.sum()), source_hash=str(h),
                input_kev=cfg["packets"]*9600*1000, interactions=None, device=arm,
                energy_sha256=st.sha(folder/"energy.f64"), met=None,
                material_mev=np.bincount(self.grid.ravel(), weights=raw, minlength=5).tolist(),
                gtv=dict(blocks_mev=gtv.tolist(), mev=float(gtv.sum())))
        if "dose_grid" in cfg:
            request = cfg["dose_grid"]
            spec = dosegrid.describe(self.geom, request)
            for arm in st.modes(cfg):
                folder = data/arm
                st.write(folder/"dose-grid.json", spec)
                energy = np.fromfile(folder/"energy.f64", dtype="<f8").reshape(self.grid.shape)
                inside = energy[:1]
                inside.tofile(folder/"dose-grid-energy.f64")
                (folder/"run.log").write_text(
                    f"dose_grid_cells=4 deposited_MeV={inside.sum()} unscored_MeV={energy[1:].sum()}\n",
                    encoding="utf8")
            density = measure.Density(self.grid, self.case)
            result["independent_grid"] = dosegrid.evaluate(
                data, request, self.geom, density[:], self.target, result["devices"], write=True)
        st.write(data/"measurement.json", result)
        return data, result

    def step(self, index, values, prior=None):
        stage = self.root / f"stage-{index}"
        data, result = self.segment(index, values)
        status = lm.add(stage, self.cases, self.cfg, data, result, prior)
        self.assertEqual(lm.verify_checkpoint(stage, self.cases, self.cfg), status)
        return stage, status

    def finish(self, stage):
        root = self.root / "out"
        root.mkdir()
        st.write(root/"version.json", dict(version=st.VERSION, case_digest=st.sha(self.case/"case.json")))
        st.write(root/"request.json", self.cfg)
        out = lm.finish(root, self.cases, self.cfg, stage)
        self.assertEqual(lm.validate_result(root, self.cases), out)
        return root, out

    def test_unequal_arms_and_segments(self):
        first, _ = self.step(0, [1., 2.])
        second, state = self.step(1, [4., 7., 9.], first)
        root, result = self.finish(second)
        x = np.array([1., 2., 4., 7., 9.])
        self.assertEqual(state["packets"], 250)
        self.assertEqual(state["photons"], 2_400_000)
        self.assertEqual(state["segments"], 2)
        self.assertTrue(result["statistics"]["paired"])
        self.assertAlmostEqual(result["statistics"]["gtv"]["difference"]["pct"], 100.)
        self.assertAlmostEqual(state["worst_rse"], x.std(ddof=1)/np.sqrt(5)/x.mean())
        self.assertAlmostEqual(state["core"], result["summaries"][0]["gpu"])
        self.assertAlmostEqual(state["ratio"], result["statistics"]["core_mid_ratio"]["gpu"]["mean"])
        for arm, scale in (("gpu", 2.), ("cpu", 1.)):
            self.assertIsNone(result["devices"][arm]["met"])
            self.assertAlmostEqual(result["locations"][1][arm]["rse"], state["worst_rse"])
            self.assertAlmostEqual(result["devices"][arm]["gtv"]["rse"], state["region_rse"])
            self.assertEqual(result["devices"][arm]["gtv"]["mev"], 28*scale*x.sum())
            actual = np.fromfile(root / arm / "energy.f64", dtype="<f8")
            self.assertTrue(np.array_equal(actual, x.sum()*scale*np.arange(1, 9)))
            self.assertTrue(np.array_equal(lm.read_increments(root, arm, result)[:, 0], x*scale))
            (root / arm / "energy.f64").unlink()
        self.assertEqual(lm.validate_result(root, self.cases), result)
        with (root / "gpu.f32").open("r+b") as stream:
            stream.write(b"\0"*4)
        with self.assertRaises(ValueError):
            lm.validate_result(root, self.cases)

    def test_new_pair_uses_synchronous_segments_without_altering_history(self):
        results = self.root/"results"
        results.mkdir()
        first = dict(st.BASE, phantom="water", adaptive=True, packets=700)
        for engine, adaptive, segmented in (("pair",True,True), ("pair",False,False),
                                             ("cpu",True,False), ("gpu",True,False)):
            cfg = dict(first, engine=engine, adaptive=adaptive)
            self.assertNotIn("long_run", st.validated(cfg,self.cases))
            path = records.request(results, self.cases, cfg)
            self.assertNotIn("long_run",cfg)
            saved = records.initial(path)["config"]
            self.assertEqual(st.is_long(saved),segmented)
            if segmented:
                self.assertEqual(st.segment_plan(saved),[600,100])
                longjob.inputs(path,self.cases,saved)

    def test_paired_adaptive_native_and_second_grid(self):
        self.cfg.update(adaptive=True, packets=1500, dose_grid=dict(
            spacing_mm="native", bounds_rel_mm=[[-30.,0.],[-30.,30.],[-30.,30.]]))
        first, a = self.step(0,[1.]*12)
        self.assertFalse(a["met"])
        second, b = self.step(1,[1.]*2,first)
        self.assertTrue(b["met"])
        self.assertEqual(b["packets"],700)
        self.assertEqual(lm.verify_checkpoint(first,self.cases,self.cfg),a)
        changed = second/"cpu"/lm.SECONDARY
        previous = changed.read_bytes()
        changed.write_bytes(previous[::-1])
        with self.assertRaises(ValueError):
            lm.verify_checkpoint(second,self.cases,self.cfg)
        changed.write_bytes(previous)
        root, result = self.finish(second)
        extra = result["independent_grid"]
        self.assertEqual(extra["coverage"]["state"],"partial")
        self.assertEqual(result["long_run"]["streak"],2)
        for arm, scale in (("cpu",1.), ("gpu",2.)):
            self.assertEqual(result["devices"][arm]["packets"],700)
            self.assertEqual(extra["arms"][arm]["mev"],140*scale)
            self.assertEqual(extra["arms"][arm]["unscored_mev"],364*scale)
            dose = np.fromfile(root/arm/"dose-grid.f32", dtype="<f4")
            whole = np.fromfile(root/(arm+".f32"), dtype="<f4")[:4]
            self.assertTrue(np.allclose(dose,whole,rtol=1e-6,atol=0))
        with (root/"cpu"/"dose-grid.f32").open("r+b") as f:
            f.write(bytes(4))
        with self.assertRaises(ValueError):
            lm.validate_result(root,self.cases)

    def test_early_stop_and_missing_raw(self):
        self.cfg.update(engine="cpu", adaptive=True, packets=1500, save_grid=True)
        first, info = self.step(0, [1.]*12)
        self.assertFalse(info["met"])
        self.assertEqual(info["streak"], 1)
        second, info = self.step(1, [1.]*2, first)
        self.assertTrue(info["met"])
        self.assertEqual(info["packets"], 700)
        root, result = self.finish(second)
        self.assertTrue(result["devices"]["cpu"]["met"])
        self.assertEqual(result["devices"]["cpu"]["blocks"], 14)
        (root/"cpu"/"energy.f64").unlink()
        with self.assertRaises(ValueError):
            lm.validate_result(root, self.cases)

    def test_replay_and_tamper(self):
        self.cfg.update(engine="gpu")
        stage, info = self.step(0, [1., 2.])
        with self.assertRaises(ValueError):
            lm.finish(self.root, self.cases, self.cfg, stage)
        with self.assertRaises(ValueError):
            lm.verify_checkpoint(stage, self.cases, dict(self.cfg, spectrum="mono"))
        data = self.root / "segment-0"
        with self.assertRaises(ValueError):
            lm.add(self.root/"bad", self.cases, self.cfg, data, st.read(data/"measurement.json"), stage)
        self.assertEqual(lm.verify_checkpoint(stage, self.cases, self.cfg), info)
        for filename in ("energy.f64", "scores.f64", "packets.u64", "proof.txt"):
            path = stage / "gpu" / filename
            raw = path.read_bytes()
            path.write_bytes(raw[:-1] + bytes([raw[-1] ^ 1]))
            with self.assertRaises(ValueError):
                lm.verify_checkpoint(stage, self.cases, self.cfg)
            path.write_bytes(raw)

    def test_no_zero_or_single_arm_false_pass(self):
        self.cfg.update(adaptive=True, packets=700)
        batch = np.ones((14, 8))
        plan = [600, 100]
        good, _ = lm._statistics(batch, plan, self.samples, 9600)
        for col in [0, 6, 7]:
            bad_scores = batch.copy()
            bad_scores[:, col] = 0.
            bad, _ = lm._statistics(bad_scores, plan, self.samples, 9600)
            status = lm._status(self.cfg, plan, {"cpu": bad, "gpu": good})
            self.assertFalse(status["met"])
            self.assertIsNone(status["region_rse" if col == 7 else "worst_rse"])

    def test_large_counter(self):
        self.cfg.update(packets=1_100_000)
        plan = st.segment_plan(self.cfg)
        batch = np.ones((sum(plan)//50, 8))
        rows, err = lm._statistics(batch, plan, self.samples, 9600)
        state = lm._status(self.cfg, plan, {"cpu": rows, "gpu": rows})
        self.assertEqual(state["photons"], 10_560_000_000)
        self.assertEqual(state["blocks"], 22000)
        self.assertTrue(np.all(err == 0.))


class NativeGeometryMeasure(unittest.TestCase):
    """Anisotropic native grids: sampling, mass, V and records interfaces."""

    def setUp(self):
        holder = tempfile.TemporaryDirectory(prefix="native-measure-")
        self.addCleanup(holder.cleanup)
        self.root = Path(holder.name)
        self.cases = self.root / "cases"
        self.cases.mkdir()
        self.case = self.cases / "ctfixture"
        self.case.mkdir()
        self.points = [[0., -15., 0.], [0., 15., 0.]]
        # 11^3 voxels of 6 x 8 x 10 mm: V = 480 mm^3, half = (33, 44, 55).
        self.g = geometry.make_native([11, 11, 11], [6., 8., 10.], [0., 0., 0.])
        self.preview = dict(axis="xy", index=5, z_mm=0.0, width=900, height=900,
                            mm_per_pixel=[0.05, 0.05],
                            bounds_rel_mm=[[-33., 33.], [-44., 44.]])
        st.write(self.case / "case.json", dict(
            schema=2, points=self.points, geometry=self.g,
            geometry_sha256=geometry.sha256(self.g), ct=[11, 11, 11],
            z_mm=0.0, z_index=5, gtv_ml=1.0, preview=self.preview))
        st.write(self.case / "audit.json", dict(schema=2, virtual=False,
                                                reference_mask_checked=True,
                                                geometry=self.g))
        self.labels = np.full(geometry.shape(self.g), 3, dtype="u1")
        self.region = np.ones(geometry.shape(self.g), dtype=bool)

    def test_native_slots_anisotropic_mass(self):
        samples = measure.slots(self.points, self.labels, self.region, self.g)
        self.assertEqual([m["kind"] for m, _ in samples], [0, 0, 1, 1, 2, 2, 3])
        self.assertEqual([m["voxels"] for m, _ in samples], [1, 1, 6, 6, 12, 12, 1])
        self.assertEqual([m["label"] for m, _ in samples],
                         ["核心 1", "核心 2", "内壳 1", "内壳 2", "外壳 1", "外壳 2", "近邻中点 1–2"])
        for meta, _ in samples:
            self.assertAlmostEqual(meta["grams"], meta["voxels"] * 1.03 * 480 * 1.e-3, places=12)
            self.assertEqual(meta["in_gtv"], 1.0)
        midpoint = samples[6][0]
        self.assertEqual(midpoint["center"], [0.0, 0.0, 0.0])
        self.assertTrue(midpoint["mutual"])
        self.assertEqual(midpoint["composition"], [0, 0, 0, 1, 0])

    def test_native_empty_sphere_rejected(self):
        g = geometry.make_native([15, 15, 15], [6., 8., 10.], [0., 0., 0.])
        labels = np.full(geometry.shape(g), 3, dtype="u1")
        region = np.ones(geometry.shape(g), dtype=bool)
        # Relative (15, 20, 15) is 7.07 mm from the nearest voxel centre, so
        # its 5 mm core sphere contains no voxel.  Both points are inside the
        # boundary margin and are 29.15 mm apart.
        with self.assertRaisesRegex(ValueError, "取样球没有可用体素"):
            measure.slots([[0., -15., 0.], [15., 20., 15.]], labels, region, g)

    def test_energy_from_dose_uses_voxel_volume(self):
        g = geometry.make_native([3, 3, 3], [2., 3., 4.], [0., 0., 0.])
        labels = np.ones(geometry.shape(g), dtype="u1")
        dose = (np.arange(27, dtype="f8").reshape(3, 3, 3) + 1.) / 10.
        region = np.ones((3, 3, 3), dtype=bool)
        ix, iy, iz = np.indices((3, 3, 3))
        samples = [({"grams": 1.}, (ix.ravel()[k:k + 1], iy.ravel()[k:k + 1], iz.ravel()[k:k + 1]))
                   for k in range(27)]
        fac = 2.0
        components, integral, energy = measure.energy_from_dose(
            dose, labels, region, samples, fac, g)
        expected = dose * 1.0 * 24.0 / fac  # V=24 mm^3, water density 1
        self.assertAlmostEqual(float(components[1]), float(expected.sum()), places=9)
        self.assertEqual(components[[0, 2, 3, 4]].tolist(), [0., 0., 0., 0.])
        self.assertAlmostEqual(integral, float(expected.sum()), places=9)
        self.assertTrue(np.allclose(energy, expected.ravel(), rtol=1.e-12, atol=0.))

    def test_geometry_reads_native_case_arrays(self):
        g = geometry.make_native([3, 3, 3], [2., 3., 4.], [0., 0., 0.])
        case = self.root / "small"
        case.mkdir()
        labels = np.array([0, 1, 2, 3, 4, 3, 2, 1] + [0] * 19, dtype="u1")
        region = np.zeros(27, dtype=bool)
        region[[3, 4, 5]] = True
        with (case / "ct-material.u8").open("wb") as stream:
            stream.write(labels.tobytes())
        with (case / "gtv.bits").open("wb") as stream:
            stream.write(np.packbits(region, bitorder="little").tobytes())
        st.write(case / "case.json", dict(schema=2, points=self.points, geometry=g,
                                          geometry_sha256=geometry.sha256(g)))
        grid, mask, read = measure.geometry({"phantom": "case"}, case)
        self.assertTrue(np.array_equal(grid, labels.reshape(3, 3, 3)))
        self.assertTrue(np.array_equal(mask, region.reshape(3, 3, 3)))
        self.assertEqual(read, g)
        # Non-CT synthetic phantoms keep the 300 mm / 1 mm cube.
        grid, mask, read = measure.geometry({"phantom": "layers"}, None)
        self.assertEqual(grid.shape, (300, 300, 300))
        self.assertIsNone(mask)
        self.assertEqual(read["shape"], [300, 300, 300])
        self.assertEqual(read["voxel_volume_mm3"], 1.0)

    def test_case_entry_preview_geometry_and_history_fallback(self):
        info = dict(geometry=self.g, preview=self.preview, z_index=5, z_mm=0.0,
                    ct=[11, 11, 11], gtv_ml=1.0, grid_mm=None,
                    points=self.points, virtual=False, reference_mask_checked=True)
        with patch.object(records.anatomy, "verify", return_value=info):
            entry = records.case_entry(self.cases, "ctfixture")
        self.assertEqual(entry["preview"], self.preview)
        self.assertEqual(entry["preview_path"], "cases/ctfixture/preview.png")
        self.assertEqual(entry["geometry"], self.g)
        self.assertEqual(entry["z_index"], 5)
        self.assertIsNone(entry["grid_mm"])
        self.assertEqual(entry["ct"], [11, 11, 11])
        self.assertEqual(entry["points"], self.points)
        self.assertEqual(entry["digest"], st.sha(self.case / "case.json"))

        # Old 0.11 result without version.json: read_history falls back to
        # measurement.json["version"].
        old = self.cases / "ctold"
        old.mkdir()
        st.write(old / "case.json", dict(schema=1, points=self.points, grid_mm=3))
        cfg = dict(st.BASE, phantom="case", case_id="ctold", layout="custom", points=self.points)
        results = self.root / "results"
        results.mkdir()
        key = "20261221-120000-12345678"
        job = dict(id=key, version="0.11.0-ct", config=cfg, state="complete",
                   started="2026-12-21 12:00:00", report="", phase="模拟完成",
                   detail="done", progress=100)
        folder = results / key
        folder.mkdir()
        st.write(folder / "request.json", cfg)
        st.write(folder / "job.json", job)
        st.write(folder / "report.html", b"<html></html>")
        st.write(folder / "measurement.json", dict(version="0.11.0-ct"))
        st.write(folder / records.RECEIPT, dict(schema=1, id=key, files={
            "request.json": st.sha(folder / "request.json")}))
        entries = records.read_history(results, self.cases)
        self.assertEqual(len(entries), 1)
        self.assertEqual(entries[0]["state"], "complete")
        self.assertEqual(entries[0]["version"], "0.11.0-ct")

    def test_longjob_space_is_dynamic(self):
        cfg = dict(st.BASE, phantom="case", case_id="ctfixture", layout="custom",
                   points=self.points, engine="pair", long_run=True)
        voxels = 11 ** 3
        expected = 2 * (4 * voxels * 8 + voxels * 4 + 64_000_000) + 500_000_000
        with patch.object(longjob.shutil, "disk_usage",
                          return_value=SimpleNamespace(free=expected)):
            longjob.space(self.root, cfg, self.cases)
        with patch.object(longjob.shutil, "disk_usage",
                          return_value=SimpleNamespace(free=expected - 1)):
            with self.assertRaises(ValueError):
                longjob.space(self.root, cfg, self.cases)
        self.assertLess(expected, 2 * 1_200_000_000 + 500_000_000)

    def test_ct_geometry_arm_record(self):
        arm = self.root / "arm"
        arm.mkdir()
        record = dict(schema=1, format="studio-ct-geometry-1",
                      case_digest=st.sha(self.case / "case.json"),
                      geometry_sha256=geometry.sha256(self.g), geometry=self.g)
        st.write(arm / "ct-geometry.json", record)
        self.assertEqual(measure.check_ct_geometry(arm, self.g, self.case, required=True), record)
        self.assertIsNone(measure.check_ct_geometry(arm / "missing", self.g, self.case))
        with self.assertRaisesRegex(ValueError, "缺少原生网格几何记录"):
            measure.check_ct_geometry(arm / "missing", self.g, self.case, required=True)
        bad = dict(record, geometry_sha256="0" * 64)
        st.write(arm / "bad.json", bad)
        (arm / "bad.json").replace(arm / "ct-geometry.json")
        with self.assertRaisesRegex(ValueError, "运行几何记录与病例不一致"):
            measure.check_ct_geometry(arm, self.g, self.case)

    def test_generic_log_contract(self):
        raw = self.labels.tobytes()
        st.write(self.case / "ct-material.u8", raw)
        arm = self.root / "logs"
        arm.mkdir()
        st.write(arm / "ct-material.u8", raw)
        meta = dict(material_counts=np.bincount(self.labels.ravel(), minlength=5).tolist())
        cpu = ("ct_cpu_nx=11 ct_cpu_ny=11 ct_cpu_nz=11 ct_cpu_spacing_mm=6,8,10 "
               "ct_cpu_copies=1331 ct_cpu_skip_equal=0 ct_cpu_materials=5\n")
        measure._audit_materials_generic(arm, cpu, "cpu", self.case, self.g, meta)
        phantom = measure._phantom_bytes(self.g, raw)
        self.assertIsNotNone(phantom)
        with (arm / "phantom.json").open("wb") as stream:
            stream.write(phantom)
        media = ["AirInsert", "Water", "LungInsert", "SoftInsert", "BoneInsert"]
        gpu = ("ct_gpu_nx=11 ct_gpu_ny=11 ct_gpu_nz=11 ct_gpu_spacing_mm=6,8,10 "
               "ct_gpu_copies=1331 ct_gpu_materials=5\n"
               "ct_navigator=studio-rect-2 ct_abi=5a100002 g4_box_safety=1\n"
               + "".join(f"ct_medium={k} label={name} cells={count}\n"
                         for k, (name, count) in enumerate(zip(media, meta["material_counts"]))))
        measure._audit_materials_generic(arm, gpu, "gpu", self.case, self.g, meta)
        cache={}
        def verify():
            measure._audit_materials_generic(arm,gpu,"gpu",self.case,self.g,meta,cache)
        with patch.object(measure,"_phantom_bytes",wraps=measure._phantom_bytes) as writer:
            verify()
            verify()
            self.assertEqual((len(cache),writer.call_count),(1,1))
            # A same-sized change in the middle of a reused input must fail.
            path=arm/"phantom.json"
            i=len(phantom)//2
            path.write_bytes(phantom[:i]+bytes([phantom[i]^1])+phantom[i+1:])
            with self.assertRaisesRegex(ValueError,"输运几何"):verify()
            path.write_bytes(phantom)
            changed=bytes([(raw[0]+1)%5])+raw[1:]
            (arm/"ct-material.u8").write_bytes(changed)
            with self.assertRaisesRegex(ValueError,"CT 体素图"):verify()
            (self.case/"ct-material.u8").write_bytes(changed)
            with self.assertRaisesRegex(ValueError,"输运几何"):verify()
            self.assertEqual(writer.call_count,2)
            for root in (self.case,arm):(root/"ct-material.u8").write_bytes(raw)
            verify()
            self.assertEqual(writer.call_count,2)
        with self.assertRaisesRegex(ValueError, "三轴间距"):
            measure._audit_materials_generic(
                arm, gpu.replace("ct_gpu_spacing_mm=6,8,10", "ct_gpu_spacing_mm=6,8,11"),
                "gpu", self.case, self.g, meta)
        tail = dict(mode="pipeline", dims="11,11,11", spacing_mm="6,8,10")
        measure._check_dims("", tail, self.case, self.g)
        with self.assertRaisesRegex(ValueError, "网格尺寸或间距"):
            measure._check_dims("", dict(tail, dims="11,11,12"), self.case, self.g)
        with self.assertRaisesRegex(ValueError, "缺少原生网格"):
            measure._check_dims("", dict(mode="pipeline"), self.case, self.g)

    def test_check_ct_graph_generic(self):
        g = self.g
        voxels = int(self.region.sum())
        bits = np.packbits(self.region.ravel(), bitorder="little").tobytes()
        st.write(self.case / "gtv.bits", bits)
        (self.case / "audit.json").write_bytes(st.canonical(dict(
            schema=2, virtual=False, reference_mask_checked=True, geometry=g,
            overlay_voxels=voxels, overlay_ml=voxels * g["voxel_volume_mm3"] / 1000.,
            material_counts=np.bincount(self.labels.ravel(), minlength=5).tolist())))
        arm = self.root / "graph"
        arm.mkdir()
        st.write(arm / "ct-target.bits", bits)
        st.write(arm / "run.log", ((
            "gtv_engine=2 gtv_blocks=2 gtv_cells=1331 gtv_record_bytes=64\n"
            "ct_dose_engine=2 dose_cells=1331 dose_pitch_mm=1 material_pitch_mm=1 "
            "dose_primaries=1000 dose_map_d2h=5324 energy_map_d2h=0 "
            "gtv_trace_d2h=64 material_totals_d2h=40\n")).encode("ascii"))
        rows = [dict(material=k, density_g_cm3=float(measure.RHO[k]),
                     energy_MeV=float(k + 1)) for k in range(5)]
        measure.save_csv(arm / "ct-dose.csv", rows)
        cfg = dict(save_grid=False, packets=100)
        info = dict(blocks=2, photons=1000)
        total = measure.check_ct_graph(arm, "gpu", cfg, self.case, info, g)
        self.assertEqual(total.tolist(), [1., 2., 3., 4., 5.])
        self.assertEqual(info["device_dose"], dict(
            ct_dose_engine=2, dose_cells=1331, dose_pitch_mm=1, material_pitch_mm=1,
            dose_primaries=1000, dose_map_d2h=5324, energy_map_d2h=0,
            gtv_trace_d2h=64, material_totals_d2h=40))

        path = arm / "run.log"
        current = path.read_text().replace("dose_pitch_mm=1 material_pitch_mm=1",
                                           "dose_spacing_mm=6,8,10 material_spacing_mm=6,8,10")
        path.write_text(current)
        measure.check_ct_graph(arm, "gpu", cfg, self.case, info, g)
        for key in ("dose_spacing_mm", "material_spacing_mm"):
            self.assertEqual(info["device_dose"][key], [6, 8, 10])
            for replacement in (key + "=1,1,1", ""):
                path.write_text(current.replace(key + "=6,8,10", replacement))
                with self.assertRaises(ValueError):
                    measure.check_ct_graph(arm, "gpu", cfg, self.case, info, g)


if __name__ == "__main__":
    unittest.main()
