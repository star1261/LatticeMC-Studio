"""Synthetic multi-target import, dose ROI coverage and independent statistics."""
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest

import numpy as np
import pydicom

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import anatomy
import ct_viewer
import dicom_folder
import dosegrid
import geometry as geo
import import_case
import longmeasure
import measure
import records
import roi_picker
import server
import settings as st
import structures as rois
import synthetic_rois as demo


class Structures(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.case = self.base/"cases"/"ctdemo"

    def create(self, **options):
        inputs = demo.create(self.base/"image", **options)
        anatomy.extract(destination=self.case, **inputs)
        self.info = anatomy.verify(self.case)
        self.group = self.info["structures"]
        self.cfg = st.validated(st.example(self.case.parent, self.case.name), self.case.parent)
        self.grid, self.union, self.g = measure.geometry(self.cfg, self.case)
        self.samples = measure.slots(self.cfg["points"], self.grid, self.union, self.g,
                                     self.cfg.get("point_targets"))

    def test_import_and_global_separation(self):
        self.create()
        owners, pts = self.cfg["point_targets"], self.cfg["points"]
        self.assertEqual(owners, [0, 0, 1, 1])
        self.assertEqual(geo.neighbors(pts, owners), [(0, 1, True), (2, 3, True)])
        self.assertEqual([(s["a"], s["b"]) for s, _ in self.samples if s["kind"] == 3],
                         [(1, 2), (3, 4)])
        self.assertEqual([s["target_index"] for s, _ in self.samples], owners*3+[0, 1])
        self.assertEqual(st.targets_text(owners), b"0\n0\n1\n1\n")
        with self.assertRaisesRegex(ValueError, "归属|所属"):
            st.validated(dict(self.cfg, point_targets=[0, 0, 0, 1]), self.case.parent)
        with self.assertRaisesRegex(ValueError, "间距"):
            geo.validate_points(self.g, [[-5,0,0], [5,0,0]], [0,1])
        with self.assertRaisesRegex(ValueError, "重复"):
            rois.selection("Target", ["target"], [])
        self.assertEqual(rois.names("a ; b； c"), ["a", "b", "c"])

    def test_mask_change(self):
        self.create()
        file = rois.path(self.case, 3)
        data = bytearray(file.read_bytes())
        data[130] ^= 16
        file.write_bytes(data)
        with self.assertRaisesRegex(ValueError, "摘要"):
            anatomy.verify(self.case)

    def test_name_only_edge_organs_reference_and_statistics(self):
        root = self.base/"folder"
        image, rs = demo.at_scan_edges(root)
        original = anatomy.digest_file(rs)
        choice, = dicom_folder.discover(root).choices
        primary, targets, organs = roi_picker.suggest(choice.entries)
        self.assertEqual((primary, targets, organs), ("PTV", ["CTV"], ["Body","Esophagus","BowelBag"]))
        self.assertTrue(choice.entries[4].inner_hint)
        key, created, _ = import_case.prepare(self.base, image=root, selection=choice,
            structure=rs, roi=primary, targets=targets, organs=organs)
        self.assertTrue(created)
        self.assertEqual(original, anatomy.digest_file(rs))
        case = self.base/"cases"/key
        meta = anatomy.verify(case)
        g, group = meta["geometry"], meta["structures"]
        native = dosegrid.describe(g, {"spacing_mm":"native"})
        ptv, ctv, body, esophagus, bowel = [rois.read_mask(case,g,e) for e in group["items"]]
        self.assertTrue(body.all())
        self.assertEqual(np.flatnonzero(esophagus.any(axis=(0,1))).tolist(), list(range(26,39)))
        self.assertEqual(int(esophagus.sum()), 13*5*3)
        self.assertFalse(bowel[30,22,19])
        self.assertTrue(bowel[30,22,20])
        self.assertEqual(int(bowel.sum()), 2*21*13-5*3)
        self.assertEqual(int((ptv|ctv).sum()), 2*9*11*9)
        preview = rois.preview(case,g,native,group)
        self.assertTrue(all(row["state"]=="full" for row in preview))
        self.assertEqual(preview[3]["scan_edges"], ["z_max"])
        self.assertEqual(rois.public(group)[4]["inner_slices"], [20])
        local = dosegrid.describe(g, dict(spacing_mm=[6.,8.,10.],
                                  bounds_rel_mm=[[-183.,183.],[-180.,180.],[-195.,135.]]))
        self.assertAlmostEqual(rois.fraction(g,local,group["items"][3],esophagus)["fraction"], 7/13)
        # Analytic dose map only. Excluded inner pixels must not affect the mean or DVH.
        dose = np.full(bowel.shape, 3., dtype="<f4")
        dose[30,22,19] = 99.
        dose.tofile(self.base/"cpu.f32")
        stats = rois.analyze(self.base,case,group,g,np.ones(bowel.shape),{"cpu":{}})
        self.assertEqual(stats[4]["inner_slices"], [20])
        self.assertAlmostEqual(stats[4]["native"]["arms"]["cpu"]["mean"], 3.)
        self.assertEqual(stats[4]["native"]["arms"]["cpu"]["dvh"][0], 3.)
        for view in (ct_viewer.from_case(case),ct_viewer.from_dicom(image,rs,organs)):
            labels = [entry["name"] for entry in view.info["rois"]]
            self.assertTrue(any(label.upper().startswith("ESOPHAGUS") for label in labels))
            self.assertTrue(any(label.upper()=="BOWELBAG" for label in labels))

    def test_roles_bounds_and_ambiguous_overlap(self):
        image, rs = demo.at_scan_edges(self.base/"folder")
        scan = anatomy.Scan(image)
        with self.assertRaisesRegex(ValueError, "靶区.*原扫描边界"):
            scan.contours("Body")
        with self.assertRaisesRegex(ValueError, "靶区.*原扫描边界"):
            scan.contours("Esophagus",role="GTV")
        with self.assertRaisesRegex(ValueError, "原扫描边界"):
            anatomy.extract(image,image,None,self.case,roi="PTV",targets=["Esophagus"])
        self.assertFalse(self.case.exists())
        body = scan.rois[0].ROIContourSequence[2].ContourSequence[1]
        body.ContourData[0] -= .01
        with self.assertRaisesRegex(ValueError, "超出原扫描边界"):
            scan.contours("Body",role="OAR")
        bag = scan.contours("BowelBag",role="OAR")
        with self.assertRaisesRegex(ValueError,"重叠"):
            anatomy.check_roi(scan,bag)
        iz, inner = bag[0]
        for variant in (inner[::-1], inner+np.array([60.,0.,0.]), bag[1][1].copy()):
            with self.assertRaisesRegex(ValueError,"重叠"):
                anatomy.check_roi(scan,[(iz,variant), *bag[1:]],inner_slices=[])
        mask = anatomy.check_roi(scan,bag,inner_slices=[])
        scan.roi_type = "CLOSEDPLANAR_XOR"
        np.testing.assert_array_equal(mask,anatomy.check_roi(scan,[(iz,inner[::-1]),*bag[1:]],inner_slices=[]))

    def test_ambiguous(self):
        with self.assertRaisesRegex(ValueError, "重叠"):
            self.create(overlap=True)

    def test_explicit_membership_union(self):
        self.create(overlap=True, hint="GTV=GTV-B")
        self.assertEqual(self.cfg["point_targets"], [0,0,1,1])
        first, second = [rois.read_mask(self.case, self.g, row) for row in self.group["items"][:2]]
        self.assertLess(self.union.sum(), first.sum()+second.sum())
        np.testing.assert_array_equal(self.union, first | second)

    def test_local_organ_preview_and_maps(self):
        self.create()
        request = dict(spacing_mm=[4.5, 5., 6.], bounds_rel_mm=[[-80.,6.],[-150.,150.],[-150.,150.]])
        spec = dosegrid.describe(self.g, request)
        app = SimpleNamespace(cases=self.case.parent, case=lambda k: records.case_entry(self.case.parent, k))
        preview = server.grid_preview(app, dict(case_id=self.case.name, engine="pair", dose_grid=request))
        states = [r["state"] for r in preview["structures"]]
        self.assertEqual(states[0], "full")
        self.assertEqual(states[2:], ["partial","unscored","unscored"])
        root = self.base/"run"
        (root/"cpu").mkdir(parents=True)
        np.full(self.g["shape"], 3., "<f4").tofile(root/"cpu.f32")
        np.zeros(spec["shape"], "<f4").tofile(root/"cpu"/"dose-grid.f32")
        result = rois.analyze(root, self.case, self.group, self.g, measure.MASS[self.grid],
                              {"cpu":{}}, {"grid":spec})
        self.assertEqual([r["independent"]["state"] for r in result], states)
        for item in result:
            self.assertAlmostEqual(item["native"]["arms"]["cpu"]["mean"], 3.)
            self.assertEqual(item["native"]["arms"]["cpu"]["d95"], 3.)
            self.assertEqual(item["native"]["state"], "full")
        self.assertEqual(result[2]["independent"]["arms"]["cpu"]["mean"], 0.)
        self.assertIsNone(result[3]["independent"]["arms"]["cpu"])
        self.assertEqual(result[3]["independent"]["grams"], 0.)
        self.assertTrue(0. < result[2]["independent"]["fraction"] < 1.)
        self.assertLess(result[2]["independent"]["grams"], result[2]["native"]["grams"])

    def test_crop_in_reference_volume(self):
        g = geo.make_native([3, 1, 1], [1.]*3, [0.]*3)
        spec = dosegrid.describe(g, {"spacing_mm":"native"})
        mask = np.ones((3, 1, 1), dtype=bool)
        half = rois.fraction(g, spec, dict(voxels=3,original_voxels=6), mask)
        self.assertEqual(half, dict(fraction=.5, ct_fraction=.5, state="partial"))
        outside = rois.fraction(g, spec, dict(voxels=0,original_voxels=6), ~mask)
        self.assertEqual(outside["state"], "unscored")

    def test_dvh_mass_and_volume(self):
        stats = rois.dose_stats([0,2,4,6], [1,1,1,3])
        self.assertEqual(stats["mean"], 4.)
        self.assertEqual(stats["volume_mean"], 3.)
        self.assertEqual([stats[k] for k in ("d2","d50","d95","d98")], [6.,4.,0.,0.])
        weighted = rois.dose_stats([0,2,4,6], [1,1,1,3], [2,2,1,1])
        self.assertEqual(weighted["d50"], 2.)
        self.assertEqual(weighted["volume_mean"], 14./6.)
        self.assertEqual(len(weighted["dvh"]), 101)
        self.assertTrue((np.diff(weighted["dvh"]) <= 0).all())
        with self.assertRaises(ValueError):
            rois.dose_stats([], [])

    def combine(self):
        records = [r for r, _ in self.samples]
        masses = np.array([r["grams"] for r in records])
        blocks = np.array([1., 2., 3.])[:, None]*masses[None, :]
        blocks *= np.array([1. + r["target_index"] for r in records])
        shots = st.photons_per_packet(self.cfg["points"])*150
        values = [dict(dose=float(st.DOSE_FACTOR*.001*b.sum()/(shots*m)), rse=None)
                  for b, m in zip(blocks.T, masses)]
        devices = {"cpu":dict(signals=values, _blocks=blocks, blocks=3, packets=150,
                               photons=shots, gtv=None)}
        return measure.combine(self.cfg,self.case,self.grid,self.union,self.samples,devices,0), blocks

    def test_by_target(self):
        self.create()
        result, _ = self.combine()
        rows = result["statistics"]["targets"]
        self.assertEqual([r["midpoints"] for r in rows], [1,1])
        means = [r["statistics"]["regions"][0]["cpu"]["mean"] for r in rows]
        self.assertAlmostEqual(means[1], 2*means[0])
        for row in rows:
            self.assertAlmostEqual(row["statistics"]["core_mid_ratio"]["cpu"]["mean"], 1.)

    def test_no_cross_target_fallback(self):
        self.create(sparse=True)
        result, blocks = self.combine()
        self.assertEqual(len(self.samples), 6)
        self.assertIsNone(result["statistics"]["regions"][3])
        self.assertIsNone(result["statistics"]["core_mid_ratio"])
        self.assertIsNone(result["summaries"][3]["cpu"])
        self.assertTrue(all(t["statistics"]["regions"][3] is None
                            for t in result["statistics"]["targets"]))
        states, _ = longmeasure._statistics(blocks, [150], self.samples,
                                            st.photons_per_packet(self.cfg["points"]))
        state = longmeasure._status(self.cfg, [150], {"cpu":states})
        self.assertIsNone(state["mid"])
        self.assertIsNone(state["ratio"])
        self.assertIsNotNone(state["regional_rse"])


if __name__ == "__main__":
    unittest.main()
