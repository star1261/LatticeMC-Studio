"""Clinical import, numeric geometry and isolation checks on generated data only."""
from __future__ import annotations

import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock

import numpy as np
import pydicom

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
import dicom_folder
import import_case
import records
import roi_picker
import rt_api
import rt_aperture
import rt_dose
import rt_plan
import rt_store
import settings as st
import synthetic_ct as ct
import synthetic_hospital as example
import workbench


class PlanGeometry(unittest.TestCase):
    def test_geometry_numerics(self):
        node = shutil.which("node")
        if not node:
            self.skipTest("node is not available")
        run = subprocess.run([node, str(HERE/"beam_geometry_test.js")],
                             capture_output=True, text=True, timeout=60)
        self.assertEqual(run.returncode, 0, run.stderr or run.stdout)

    def test_reimport_prefers_verified_geometry_without_dropping_doses(self):
        old = dict(sha="a", source="plan", doses=[dict(source="dose")])
        fresh = dict(old, sha="b", geometry_version=2)
        rows = [("old", dict(plans=[old])), ("fresh", dict(plans=[fresh]))]
        self.assertEqual([k for k, _, _ in rt_store.distinct(rows)], ["fresh"])
        old["doses"] = old["doses"]+[dict(source="another")]
        self.assertEqual([k for k, _, _ in rt_store.distinct(rows)], ["old"])
        fresh["doses"] = [dict(source="other")]
        self.assertEqual([k for k, _, _ in rt_store.distinct(rows)], ["old", "fresh"])

    def test_original_positions_and_mu(self):
        src = example.plan("RP")
        plan = rt_plan.parse(src)
        self.assertEqual(len(plan["beams"]), 2)
        one, two = plan["beams"]
        self.assertEqual(one["travel_deg"], 25)
        self.assertEqual(two["travel_deg"], 0)
        self.assertEqual(two["devices"]["MLCY"]["pairs"], 4)
        self.assertEqual(one["frames"][3]["positions"]["ASYMX"], [-38, 39])
        self.assertEqual(one["frames"][3]["positions"]["MLCX"][-1], 18)
        self.assertEqual([p["gantry_delta"] for p in one["frames"]], [9, 2, 14, 0])
        mu = plan["groups"][0]["metersets"]["1"]
        self.assertEqual([p["step"]*mu for p in one["frames"]], [55, 0, 220, 0])
        self.assertEqual([p["energy"] for p in one["frames"]], [6]*4)
        self.assertEqual(rt_plan.rotation(0, 0, "CC"), -360)
        self.assertEqual(rt_plan.rotation(0, 0, "CW"), 360)
        self.assertEqual(rt_plan.rotation(0, 0, "NONE"), 0)
        self.assertEqual(rt_plan.rotation(2, 358, "CC"), -4)
        self.assertEqual(rt_plan.rotation(170, 160, "CC", reverse=True), 350)

    def test_invalid_plan_is_not_repaired(self):
        for edit in (
                lambda ds: setattr(ds.BeamSequence[0].ControlPointSequence[2], "CumulativeMetersetWeight", 10),
                lambda ds: setattr(ds.BeamSequence[0].ControlPointSequence[3], "ControlPointIndex", 4),
                lambda ds: setattr(ds.BeamSequence[0].ControlPointSequence[0], "GantryRotationDirection", "NONE"),
                lambda ds: setattr(ds.BeamSequence[0].ControlPointSequence[1], "NominalBeamEnergy", 10),
                lambda ds: setattr(ds.BeamSequence[0], "FinalCumulativeMetersetWeight", 98),
                lambda ds: setattr(ds.BeamSequence[0].BeamLimitingDeviceSequence[2], "NumberOfLeafJawPairs", 5),
                lambda ds: setattr(ds.BeamSequence[0].BeamLimitingDeviceSequence[2], "LeafPositionBoundaries", [0]*5),
                lambda ds: setattr(ds.BeamSequence[0], "RadiationType", "ELECTRON"),
                lambda ds: setattr(ds.BeamSequence[0], "BeamNumber", 3),
                lambda ds: setattr(ds.FractionGroupSequence[0].ReferencedBeamSequence[1], "ReferencedBeamNumber", 4),
                lambda ds: setattr(ds.FractionGroupSequence[0].ReferencedBeamSequence[1], "BeamMeterset", -1),
                lambda ds: setattr(ds.BeamSequence[0].ControlPointSequence[0], "CumulativeMetersetWeight", float("nan"))):
            src = example.plan("RP")
            edit(src)
            with self.assertRaises(ValueError):
                rt_plan.parse(src)

    def test_iec_axes_and_guard(self):
        src = example.plan("RP")
        beam = rt_plan.parse(src)["beams"][0]
        for angle, normal in [(0, [0, -1, 0]), (90, [1, 0, 0]), (180, [0, 1, 0]), (270, [-1, 0, 0])]:
            p = dict(beam["frames"][0], gantry=angle)
            f = rt_plan.projection(beam, p)
            np.testing.assert_allclose(f["source"], ct.CENTER+1000*np.array(normal), atol=1e-9)
            np.testing.assert_allclose(np.cross(f["u"], f["v"]), normal, atol=1e-9)
        f = rt_plan.projection(beam, dict(p, gantry=0, collimator=90))
        np.testing.assert_allclose(f["u"], [0, 0, 1], atol=1e-9)
        frame = src.BeamSequence[1].ControlPointSequence[0]
        frame.SurfaceEntryPoint = (ct.CENTER+[100, 0, 0]).tolist()
        frame.SourceToSurfaceDistance = 900.
        b = rt_plan.parse(src)["beams"][1]
        self.assertLess(b["entry_error_mm"], 1.e-8)
        frame.SurfaceEntryPoint = (ct.CENTER+[100, 6, 0]).tolist()
        b = rt_plan.parse(src)["beams"][1]
        self.assertIsNone(rt_plan.projection(b, b["frames"][0]))
        self.assertIsNone(rt_plan.projection(dict(beam, position="HFP"), p))
        self.assertIsNone(rt_plan.projection(dict(beam, tilt=True), p))
        self.assertTrue(rt_plan.parse(src, ct_position="HFP")["beams"][0]["projection_blocked"])

    def test_patient_orientation_and_signed_angles(self):
        # Independent expected source sides for gantry 0 and 90 degrees.
        front, back = [0,-1,0], [0,1,0]
        left, right = [1,0,0], [-1,0,0]
        sides = dict(HFS=(front,left), HFP=(back,right), FFS=(front,right), FFP=(back,left),
                     HFDR=(left,back), HFDL=(right,front), FFDR=(left,front), FFDL=(right,back))
        src = example.plan("RP")
        for pose, expected in sides.items():
            src.PatientSetupSequence[0].PatientPosition = pose
            beam = rt_plan.parse(src, ct_position=pose)["beams"][0]
            p = beam["frames"][0]
            for g, side in zip((0, 90, 180, 270), (*expected, *(-np.array(expected)))):
                f = rt_plan.projection(beam, dict(p, gantry=g))
                np.testing.assert_allclose(f["normal"], side, atol=1e-12)
                np.testing.assert_allclose(f["source"], ct.CENTER+1000*np.asarray(side), atol=1e-9)
            f = rt_plan.projection(beam, dict(p, gantry=31.5, couch=77.7, collimator=-42))
            basis = np.array([f["u"], f["v"], f["normal"]])
            np.testing.assert_allclose(basis @ basis.T, np.eye(3), atol=1e-12)
            self.assertAlmostEqual(np.linalg.det(basis), 1)
            if pose != "HFS":
                for absent in (rt_plan.parse(src), rt_plan.parse(src, ct_position="HFS")):
                    self.assertIsNone(rt_plan.projection(absent["beams"][0], p))
        beam = rt_plan.parse(example.plan("RP"), ct_position="HFS")["beams"][0]
        for a, z in [(90,-1), (270,1)]:
            g = rt_plan.projection(beam, dict(p, gantry=90, couch=a, collimator=90))
            np.testing.assert_allclose(g["normal"], [0,0,z], atol=1e-12)
            np.testing.assert_allclose(g["u"], [-z,0,0], atol=1e-12)
            np.testing.assert_allclose(g["v"], [0,-1,0], atol=1e-12)
        for start, end, direction, reverse, increment in (
            (359, 1, "CW", False, 2), (1, 359, "CC", False, -2),
            (0, 0, "NONE", False, 0), (180, 180, "CW", False, 360),
            (180, 180, "CC", False, -360), (170, 160, "CC", True, 350),
            (0, 90, "CW", True, -270), (0, 90, "CC", True, 90)):
            self.assertEqual(rt_plan.rotation(start, end, direction, reverse=reverse), increment)

    def test_explicit_entry_check_does_not_inherit_previous_point(self):
        src = example.plan("RP")
        points = src.BeamSequence[1].ControlPointSequence
        for k, diff in ((0, [0,0,0]), (2, [1,3,4])):
            points[k].SurfaceEntryPoint = (ct.CENTER+[100,0,0]+np.array(diff)).tolist()
            points[k].SourceToSurfaceDistance = 900.
        beam = rt_plan.parse(src, ct_position="HFS")["beams"][1]
        self.assertEqual([i for i,p in enumerate(beam["frames"]) if "entry_check" in p], [0,2])
        metrics = beam["frames"][2]["entry_check"]
        self.assertAlmostEqual(metrics["error_mm"], np.sqrt(26.))
        self.assertAlmostEqual(metrics["transverse_mm"], 5.)
        self.assertAlmostEqual(metrics["axial_mm"], 1.)
        self.assertIn("控制点 3", "".join(beam["warnings"]))
        self.assertTrue(all(rt_plan.projection(beam, p) is None for p in beam["frames"]))
        self.assertEqual(len(beam["frames"][2]["positions"]["MLCY"]), 8)

    def test_anonymized_organ_fallback(self):
        entries = [roi_picker.Entry(name, i, "ORGAN", 4)
                   for i, name in enumerate(["CTV", "PTV", "Heart", "PTV+5mm", "PTV_ring"])]
        self.assertEqual(roi_picker.suggest(entries), ("PTV", ["CTV"], ["Heart"]))
        entries.append(roi_picker.Entry("Typed", 6, "GTV", 4))
        self.assertEqual(roi_picker.suggest(entries), ("Typed", [], ["Heart"]))


class Exposure(unittest.TestCase):
    def test_analytic_interval_crossing_and_zero_weight(self):
        b = rt_plan.parse(example.plan("RP"))["beams"][0]
        for i, pos in enumerate([-10, 10, -30, -30]):
            b["frames"][i]["positions"]["MLCX"] = [pos]*4 + [35]*4
        # 20% delivery sweeps over x=0 for half of the interval. Then move
        # with no delivery, then 80% with the central pixels continuously open.
        m = rt_aperture.fraction(b, [-31, -10, 0, 5, 20, 35], [-35, 15])
        np.testing.assert_allclose(m[0], 0)
        np.testing.assert_allclose(m[1], [0, .8, .9, .95, 1, 0])
        b["dynamic"] = False
        with self.assertRaises(ValueError):
            rt_aperture.fraction(b, [1], [2])

    def test_perpendicular_leaf_motion_and_moving_jaw(self):
        b = rt_plan.parse(example.plan("RP"))["beams"][1]
        for i, row in enumerate(b["frames"]):
            row["positions"]["MLCY"] = [(-10 if i == 0 else 10)]*4+[15]*4
            row["positions"]["ASYMX"] = [-10, -5 if not i else 5]
        m = rt_aperture.fraction(b, [-11, 0, 1], [0, 5, 11])
        np.testing.assert_allclose(m, [[0, 0, 0], [0, .05, .03], [0, .90, .88]], atol=1.e-12)
        info, values = rt_aperture.opening(b)
        self.assertEqual(info["segments"], 2)
        self.assertTrue(0 < info["maximum"] <= 1)
        self.assertEqual(values.shape, (info["size"],)*2)


class DoseGeometry(unittest.TestCase):
    def test_anisotropic_frame_order_scaling(self):
        ds = example.dose("RD")
        g, a = rt_dose.decode(ds)
        self.assertEqual(g["shape"], [9, 15, 17])
        self.assertEqual(float(a[4, 7, 8]), 2172)
        q = np.array([ct.CENTER, ct.CENTER+[4.5, 6., 5.], ct.CENTER+[73, 0, 0]])
        np.testing.assert_allclose(rt_dose.sample(g, a, q), [21.72, 24.34, np.nan])
        ds.GridFrameOffsetVector = [v+ds.ImagePositionPatient[2] for v in ds.GridFrameOffsetVector]
        g2, _ = rt_dose.decode(ds)
        np.testing.assert_allclose(rt_dose.sample(g2, a, q), [21.72, 24.34, np.nan])
        ds.ImageOrientationPatient = [0, 1, 0, 0, 0, 1]
        with self.assertRaises(ValueError):
            rt_dose.decode(ds)
        ds.GridFrameOffsetVector = [0, -1, -3, -7, -10, -15, -20, -22, -32]
        geom, raw = rt_dose.decode(ds)
        xyz = np.asarray(geom["origin"])+np.array([[-2, 0, 0], [-10, 4.5, 6], [1, 0, 0]])
        np.testing.assert_allclose(rt_dose.sample(geom, raw, xyz), [7.5, 20.12, np.nan])

    def test_invalid_grids_and_units(self):
        for name, value in [("DoseUnits", "OTHER"), ("DoseType", "ERROR"),
                            ("DoseSummationType", "MULTI_PLAN"), ("DoseGridScaling", 0),
                            ("FrameIncrementPointer", 0x3004000e), ("BitsStored", 15),
                            ("PixelSpacing", [-1, 1]), ("NumberOfFrames", 10),
                            ("ImageOrientationPatient", [1, 0, 0, 1, 0, 0]),
                            ("SpatialTransformOfDose", "RIGID"), ("GridFrameOffsetVector", [0]*9)]:
            ds = example.dose("RD")
            setattr(ds, name, value)
            with self.assertRaises(ValueError, msg=name):
                rt_dose.decode(ds)
        ds = example.dose("RD", relative=True)
        ds.BitsAllocated = ds.BitsStored = 32
        ds.HighBit = 31
        ds.PixelData = np.frombuffer(ds.PixelData, dtype="<u2").astype("<u4").tobytes()
        info, raw = rt_dose.decode(ds)
        self.assertEqual(info["unit"], "RELATIVE")
        self.assertEqual(info["dtype"], "<u4")
        np.testing.assert_allclose(rt_dose.sample(info, raw, [ct.CENTER]), [21.72])

    def test_single_plane_and_partial_coverage(self):
        ds = example.dose("RD")
        ds.NumberOfFrames = 1
        ds.PixelData = ds.PixelData[:15*17*2]
        del ds.GridFrameOffsetVector
        del ds.FrameIncrementPointer
        info, raw = rt_dose.decode(ds)
        g = dict(first_center_mm=info["origin"], shape=[2, 1, 2], spacing_mm=[9, 12, 1])
        mask = np.array([15], dtype="u1")
        stats = rt_dose.distribution(g, mask, info, raw, original_voxels=4)
        self.assertFalse(stats["full"])
        self.assertEqual(stats["covered"], 2)
        self.assertAlmostEqual(stats["mean"], .02)
        self.assertIsNone(stats["dxx"])
        self.assertEqual(stats["dvh"][0], 100.)


class LocalHospital(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.folder = example.create(self.base/"source")
        self.data = self.base/"data"

    def prepare(self):
        c, = dicom_folder.discover(self.folder).choices
        a, b, h = roi_picker.suggest(c.entries)
        return import_case.prepare(self.data, image=self.folder, selection=c,
                                   structure=c.structure.path, roi=a, targets=b, organs=h)

    def test_roundtrip_and_integrity(self):
        key, created, n = self.prepare()
        self.assertTrue(created)
        self.assertEqual(self.prepare(), (key, False, n))
        app = workbench.Studio(self.data)
        case = app.cases/key
        self.assertEqual(app.case(key)["hospital"]["doses"], 1)
        query = dict(case_id=key)
        catalog = rt_api.action(app, dict(query, action="catalog"))
        self.assertFalse(catalog["can_recalculate"])
        row, = catalog["plans"]
        detail = row["doses"][0]["reference"]
        self.assertTrue(detail["verified"])
        self.assertEqual(detail["medium"], "UNKNOWN")
        self.assertEqual(detail["groups"], [dict(no=1, fractions=4, beams=[1, 3], segments=[])])
        query.update(bundle=row["bundle"], plan=0)
        plan = rt_api.action(app, dict(query, action="plan"))
        self.assertEqual(plan["beams"][0]["frames"][2]["fraction"], .2)
        opening = rt_api.action(app, dict(query, action="opening", beam=1))
        self.assertEqual(opening["segments"], 2)
        self.assertGreater(opening["area_cm2"], 0)
        query.update(dose=0)
        raw = rt_api.action(app, dict(query, action="dose"))
        self.assertEqual(hashlib.sha256(raw).hexdigest(), row["doses"][0]["sha"])
        self.assertEqual(raw, example.dose("RD").PixelData)
        full = rt_api.action(app, dict(query, action="dvh", roi=0))["stats"]
        self.assertTrue(full["full"])
        self.assertGreater(full["dxx"]["D2"], full["dxx"]["D95"])
        partial = rt_api.action(app, dict(query, action="dvh", roi=3))["stats"]
        self.assertFalse(partial["full"])
        self.assertIsNone(partial["dxx"])
        empty = rt_api.action(app, dict(query, action="dvh", roi=4))["stats"]
        self.assertEqual(empty["covered"], 0)
        self.assertIsNone(empty["mean"])
        self.assertIsNone(empty["dvh"])
        for file in (case/"hospital").rglob("*.json"):
            body = file.read_text(encoding="utf8")
            for secret in ("PRIVATE-PATIENT", "SYNTHETIC", "NOT-A-REAL-LINAC", str(self.folder),
                           ct.uid("frame"), ct.uid("rt-object"), ct.uid("test-rp")):
                self.assertNotIn(secret, body)
        for bad in ({"action":"run"}, {"dose":-1}, {"dose":True}, {"bundle":"../"},
                    {"plan":1}, {"path":"scan.i16"}):
            with self.assertRaises(ValueError):
                rt_api.action(app, dict(query, action="dose") | bad)
        file, = (case/"hospital").rglob("*.bin")
        file.write_bytes(bytes(len(raw)))
        with self.assertRaises(ValueError):
            rt_api.action(app, dict(query, action="dose"))
        self.assertEqual(app.case(key)["digest"], st.sha(case/"case.json"))
        self.assertFalse(list(app.results.iterdir()))

    def test_explicit_chain_and_reimport(self):
        rd, rp = self.folder/"RD", self.folder/"RP"
        reference = pydicom.dcmread(rd)
        plan = pydicom.dcmread(rp)
        rd.unlink()
        rp.unlink()
        key, _, n = self.prepare()
        case = self.data/"cases"/key
        before = {p.name: st.sha(p) for p in case.iterdir() if p.is_file()}
        self.assertNotIn("hospital", records.case_entry(case.parent, key))
        plan.save_as(rp)
        self.assertEqual(self.prepare(), (key, False, n))
        self.assertEqual(records.case_entry(case.parent, key)["hospital"]["doses"], 0)
        reference.save_as(rd)
        self.assertEqual(self.prepare(), (key, False, n))
        self.assertEqual(before, {p.name: st.sha(p) for p in case.iterdir() if p.is_file()})
        self.assertEqual(records.case_entry(case.parent, key)["hospital"]["doses"], 1)
        self.assertEqual(records.case_entry(case.parent, key)["hospital"]["plans"], 1)
        c, = dicom_folder.discover(self.folder).choices
        self.assertEqual(len(c.attachments), 2)
        reference.FrameOfReferenceUID = ct.uid("other-frame")
        reference.save_as(rd)
        with self.assertRaises(ValueError):
            c.verify()
        changed, = dicom_folder.discover(self.folder).choices
        self.assertEqual(len(changed.attachments), 1)
        plan.PatientID = "SOMEBODY-ELSE"
        plan.save_as(rp)
        changed, = dicom_folder.discover(self.folder).choices
        self.assertFalse(changed.attachments)

    def test_archive_case_binding_and_independent_units(self):
        key, _, _ = self.prepare()
        app = workbench.Studio(self.data)
        case = app.cases/key
        entry = app.case(key)
        values = np.arange(12, dtype="<f4").reshape(2, 3, 2)
        receipt = {"files":{"gpu.f32":hashlib.sha256(values.tobytes()).hexdigest()}}
        st.write(self.base/records.RECEIPT, receipt)
        study = SimpleNamespace(root=self.base, case=case, case_sha=entry["digest"], g=entry["geometry"],
                                digest=st.sha(self.base/records.RECEIPT), shape=values.shape,
                                center=ct.CENTER, dose={"gpu":values},
                                record=dict(units="µGy / 10⁶ incident photons",
                                            devices={"gpu":{"dose_max":11., "photons":1000}}),
                                edges=[np.array(a) for a in ([-120,0,120],[-110,-10,10,110],[-120,0,120])])
        review = Mock()
        review.select.return_value = [(study, "gpu")]
        args = dict(case_id=key, id="20000101-000000-00000000", arm="gpu")
        info = rt_api.action(app, dict(args, action="study"), review)
        self.assertEqual(info["maximum"], 11.)
        args.update(digest=study.digest)
        data = rt_api.action(app, dict(args, action="study-volume"), review)
        self.assertEqual(data.tobytes(), values.tobytes())
        stats = rt_api.action(app, dict(args, action="study-dvh", roi=0), review)["stats"]
        self.assertTrue(stats["full"])
        self.assertLessEqual(stats["max"], 5.)
        self.assertEqual(stats["unit"], study.record["units"])
        with self.assertRaises(ValueError):
            rt_api.action(app, dict(args, action="study-volume", digest="wrong"), review)
        study.case_sha = "wrong"
        with self.assertRaises(ValueError):
            rt_api.action(app, dict(args, action="study-volume"), review)

    def test_interrupted_or_unsupported_does_not_disable_ct(self):
        rp = self.folder/"RP"
        ds = pydicom.dcmread(rp)
        ds.BeamSequence[0].NumberOfControlPoints = 100
        ds.save_as(rp)
        key, _, _ = self.prepare()
        entry = records.case_entry(self.data/"cases", key)
        self.assertEqual(entry["hospital"]["plans"], 0)
        self.assertEqual(entry["hospital"]["doses"], 1)
        self.assertEqual(entry["hospital"]["skipped"], 1)
        with self.assertRaises(ValueError):
            rt_api.action(workbench.Studio(self.data), dict(case_id=key, action="catalog", path="x"))
