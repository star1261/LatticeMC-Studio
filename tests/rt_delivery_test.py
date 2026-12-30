"""Generated-only tests for moving apertures, relative fluence and the water gate."""
from __future__ import annotations

from copy import deepcopy
import math
from pathlib import Path
import sys
import tempfile
import threading
import unittest
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
import rt_aperture
import rt_delivery as delivery
import rt_machine as machine
import rt_plan
import rt_water_native as native
import rt_water_report as report
import settings as st
import synthetic_hospital as example
import workbench


def hospital():
    return rt_plan.parse(example.plan("rp"), ct_position="HFS")


def moving(x=(-30, 30), y=(-30, 30), bounds=None, leaves=None):
    plan = machine.example_plan()
    b = plan["beams"][-1]
    b["dynamic"] = True
    if leaves:
        b["devices"]["MLCX"] = dict(pairs=1, bounds=bounds or [-10, 10])
    for i, f in enumerate(b["frames"]):
        for axis, pair in (("X", x), ("Y", y)):
            f["positions"]["ASYM"+axis] = list(pair[i] if isinstance(pair[0], tuple) else pair)
        if leaves:
            f["positions"]["MLCX"] = list(leaves[i])
    return delivery.Delivery(plan, 1, 3, "6mv")


class Apertures(unittest.TestCase):
    def test_fixed_and_dynamic_integral(self):
        # Uniform opening. Triangle with increasing size. Product of an
        # increasing width and decreasing height. Each has an analytic CDF.
        for x, y, area, mean in [
                ((-30, 30), (-30, 30), 3600., .5),
                (((0, 0), (0, 30)), (-30, 30), 900., 2/3),
                (((0, 0), (0, 30)), ((0, 0), (0, 30)), 300., .75),
                (((0, 0), (0, 30)), ((0, 30), (0, 0)), 150., .5)]:
            d = moving(x, y)
            self.assertAlmostEqual(d.summary["mu_mm2"], 50*area)
            seg, t, xy = d.sample(d.stream(5151), 40000)
            self.assertAlmostEqual(t.mean(), mean, delta=.006)
            self.assertTrue((seg == 0).all())
            self.assertTrue((np.abs(xy) <= 30).all())

    def test_open_between_closed_endpoints(self):
        # Leaf pair sweeps from left of (-5,5) to right. A triangle in time,
        # area=10*20*10/40, while endpoint and CP-only samplers see nothing.
        d = moving(x=(-5, 5), leaves=((-25, -15), (15, 25)))
        self.assertAlmostEqual(d.summary["mu_mm2"], 50*50)
        _, t, xy = d.sample(d.stream(51), 8192)
        self.assertTrue(((t > .25) & (t < .75)).all())
        self.assertTrue((np.abs(xy[:, 0]) < 5).all())
        self.assertTrue((np.abs(xy[:, 0]-40*(t-.5)) < 5).all())

    def test_crossings_and_closure(self):
        d = moving(leaves=((10, -10), (-10, 10)))
        self.assertAlmostEqual(d.summary["mu_mm2"]/50, 100.)
        _, t, _ = d.sample(d.stream(51), 8000)
        self.assertTrue((t > .5).all())
        self.assertAlmostEqual(t.mean(), 5/6, delta=.006)
        with self.assertRaisesRegex(ValueError, "开口"):
            moving(leaves=((0, 0), (10, 10)))
        with self.assertRaisesRegex(ValueError, "超出"):
            moving(x=(-300, 100))

    def test_existing_independent_pixel_integral(self):
        for b in hospital()["beams"]:
            d = delivery.Delivery(hospital(), 1, b["no"], "6mv")
            x = np.arange(-39.875, 40, .25)
            a = rt_aperture.fraction(b, x, x)
            self.assertAlmostEqual(d.summary["mu_mm2"]/d.summary["mu"], a.sum()*.25**2, places=8)

    def test_measure_not_cp_count(self):
        d = delivery.Delivery(hospital(), 1, None, "6mv")
        self.assertEqual(d.summary["mu"], 398)
        self.assertEqual([s["mu"] for s in d.summary["segments"]], [55, 0, 220, 24.6, 0, 98.4])
        self.assertEqual(d.summary["no_mu"], 2)
        seg, t, points = d.sample(d.stream(456), 80000)
        counts = np.bincount(seg, minlength=6)
        self.assertEqual(counts[[1, 4]].tolist(), [0, 0])
        for i, s in enumerate(d.summary["segments"]):
            self.assertAlmostEqual(counts[i]/len(seg), s["mu_mm2"]/d.summary["mu_mm2"], delta=.005)
        # Test every photon against moving jaws and leaf banks on both axes.
        beams = hospital()["beams"]
        for i, s in enumerate(d.summary["segments"]):
            use = seg == i
            b = beams[i//3]
            a, z = b["frames"][s["cp"]:s["cp"]+2]
            for name, dev in b["devices"].items():
                v = points[use, 0 if name.endswith("X") else 1]
                start, stop = np.array(a["positions"][name]), np.array(z["positions"][name])
                if "bounds" in dev:
                    across = points[use, 1 if name.endswith("X") else 0]
                    j = np.searchsorted(dev["bounds"], across, side="right")-1
                    self.assertTrue(((j >= 0) & (j < dev["pairs"])).all())
                else:
                    j = 0
                for bank in (0, 1):
                    k = j+bank*dev["pairs"]
                    edge = start[k]+t[use]*(stop[k]-start[k])
                    self.assertTrue((v < edge if bank else v >= edge).all())

    def test_multi_group_and_missing_units(self):
        p = hospital()
        p["groups"].append(dict(no=8, fractions=20, metersets={"3":40, "1":0.}))
        d = delivery.Delivery(p, 8, None, "6mv")
        self.assertEqual([40.], [r["mu"] for r in d.summary["beams"]])
        for args in ((8, 1), (8, 4), (True, 3), (8, False), (2, None)):
            with self.assertRaises(ValueError):
                delivery.select(p, *args)
        p["groups"][0]["metersets"]["3"] = None
        with self.assertRaisesRegex(ValueError, "Meterset"):
            delivery.select(p, 1, None)
        self.assertEqual(delivery.select(p, 1, 1)[0][1], 275.)

    def test_signed_rotation_and_entry(self):
        b = hospital()["beams"][0]
        for pose in rt_plan._POSE:
            b.update(position=pose, ct_position=pose)
            for delta in (-360., -20., 0., 20., 360.):
                frame = dict(b["frames"][0], gantry=350., gantry_delta=delta,
                             collimator=3., collimator_delta=-70., couch=90., couch_delta=40.)
                t = np.array([0., .1, .25, .5, .9, 1.])
                x, y = np.linspace(-33, 32, len(t)), np.linspace(8, 20, len(t))
                g = np.tile(machine.geometry(b, frame), (len(t), 1))
                rays = machine.PhotonHead.rays(g, t, x, y)
                for i, r in enumerate(rays):
                    f = {k: frame[k]+t[i]*frame[k+"_delta"] for k in machine.ANGLES}
                    f["iso"] = [0.]*3
                    basis = rt_plan.projection(b, f)
                    src = np.array(basis["source"])
                    point = x[i]*np.array(basis["u"])+y[i]*np.array(basis["v"])
                    np.testing.assert_allclose(r[3:], (point-src)/np.linalg.norm(point-src), atol=1e-13)
                    np.testing.assert_allclose(r[:3]+np.linalg.norm(point-r[:3])*r[3:], point, atol=1e-10)
                    self.assertAlmostEqual(np.linalg.norm(r[:3]), 270.)
                    self.assertLess(np.dot(r[:3], r[3:]), 0)

    def test_dual_direction_and_full_turn_from_dicom(self):
        for direction, delta in (("CW", 360.), ("CC", -360.), ("NONE", 0.)):
            ds = example.plan("rp")
            seq = ds.BeamSequence[0].ControlPointSequence
            seq[1].GantryAngle = seq[0].GantryAngle
            seq[0].GantryRotationDirection = direction
            d = delivery.Delivery(rt_plan.parse(ds), 1, 1, "6mv")
            self.assertEqual(d.summary["segments"][0]["delta"], delta)

    def test_zero_weight_move_is_allowed_for_static_beam(self):
        p = hospital()
        b = p["beams"][1]
        b["dynamic"] = False
        with self.assertRaisesRegex(ValueError, "静态"):
            delivery.Delivery(p, 1, 3, "6mv")
        for i in (0, 2):
            b["frames"][i+1]["positions"] = b["frames"][i]["positions"]
        d = delivery.Delivery(p, 1, 3, "6mv")
        self.assertEqual(d.summary["no_mu"], 1)

    def test_reject_incompatible_inputs_without_changing_playback(self):
        for mod in ({"projection_blocked":True}, {"mu_unit":False}, {"tilt":True},
                    {"warnings":["附加装置"]}, {"source_hints":{"table_translation":True}},
                    {"source_hints":{"fluence":"fff"}}, {"source_hints":{"fluence":"unsupported"}},
                    {"source_hints":{"extra_devices":True}}, {"sad_mm":200}):
            p = hospital()
            p["beams"][0].update(mod)
            copy = deepcopy(p)
            with self.assertRaises(ValueError):
                delivery.Delivery(p, 1, 1, "6mv")
            self.assertEqual(p, copy)
        for which in ("centre", "energy", "dual"):
            p = hospital()
            b = p["beams"][1]
            if which == "centre":
                b["frames"][1]["iso"] = [0., 400., 0.]
            elif which == "energy":
                b["frames"][1]["energy"] = 10.
            else:
                b["devices"]["MLCX"] = b["devices"]["MLCY"]
            with self.assertRaises(ValueError):
                delivery.Delivery(p, 1, None, "6mv")

    def test_fff_and_translation_hints(self):
        from pydicom.dataset import Dataset
        ds = example.plan("rp")
        b = ds.BeamSequence[0]
        mode = Dataset()
        mode.FluenceMode, mode.FluenceModeID = "NON_STANDARD", "FFF"
        b.PrimaryFluenceModeSequence = [mode]
        p = rt_plan.parse(ds)
        self.assertEqual(p["beams"][0]["source_hints"]["fluence"], "fff")
        with self.assertRaises(ValueError):
            delivery.Delivery(p, 1, 1, "6mv")
        delivery.Delivery(p, 1, 1, "6fff")
        b.ControlPointSequence[0].TableTopLateralPosition = 1
        b.ControlPointSequence[-1].TableTopLateralPosition = 2
        with self.assertRaisesRegex(ValueError, "平移"):
            delivery.Delivery(rt_plan.parse(ds), 1, 1, "6fff")

    def test_stream_replay_and_independent_native_signature(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            path = root/"water.rays"
            d = delivery.Delivery(machine.example_plan(), 1, None, "6mv")
            first = d.write_source(path, 96000, 123)
            with patch.object(delivery, "CHUNK", 1301):
                again = d.write_source(root/"other.rays", 96000, 123)
            self.assertEqual(first, again)
            self.assertNotEqual(d.write_source(root/"changed.rays", 96000, 124), first)
            cfg = dict(format=native.FORMAT, spectrum="6mv", seed=123, engine="both",
                       photons=96000, rays_sha256=first["rays_sha256"])
            signatures, combined, spectrum = report._source(root, cfg)
            self.assertEqual(len(signatures), 10)
            self.assertEqual(sum(r[2] for r in spectrum), 96000)
            self.assertTrue(int(combined))
            with path.open("ab") as f:
                f.write(b"x")
            with self.assertRaisesRegex(ValueError, "入射文件"):
                report._source(root, cfg)


class WaterGate(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)
        self.addCleanup(temp.cleanup)
        self.app = workbench.Studio(Path(temp.name))
        self.api = self.app.linac.action
        self.ref = {"demo":True}
        self.plan = self.api(dict(action="plan", ref=self.ref))
        self.selection = dict(ref=self.ref, plan_sha=self.plan["plan_sha"], group=1, beam=1, spectrum="6mv")
        self.request = dict(action="start", **self.selection, photons=96000, seed=123, engine="cpu")

    def test_no_patient_or_override(self):
        self.assertTrue(all("iso" not in f for b in self.plan["beams"] for f in b["frames"]))
        summary = self.api(dict(action="preview", **self.selection))["delivery"]
        self.assertFalse(summary["head"]["patient"])
        self.assertFalse(summary["head"]["absolute_dose"])
        self.assertFalse(summary["head"]["calibrated"])
        for bad in ({"path":"c:/untrusted"}, {"frames":[]}, {"ct":True}, {"absolute_dose":1},
                    {"ref":{"demo":1}}, {"ref":{"file":"x"}}, {"plan_sha":"0"*64}):
            with self.assertRaises(ValueError):
                self.api({**self.selection, **bad, "action":"preview"})
        cfg = dict(format=native.FORMAT, engine="cpu", photons=96000, seed=123,
                   rays_sha256="0"*64, spectrum="6mv")
        self.assertEqual(native.validate(cfg), ("cpu",))
        for opts in ({"ct":False}, {"seed":False}, {"photons":0}, {"engine":"patient"}, {"absolute":1}):
            with self.assertRaises(ValueError):
                native.validate({**cfg, **opts})
        self.assertEqual(self.app.history, [])

    def test_interlocks_and_cancellation(self):
        with self.assertRaises(ValueError):
            self.api(self.request)
        self.app.environment["state"] = "ready"
        self.app.active = {"id":"in-use"}
        with self.assertRaises(ValueError):
            self.api(self.request)
        self.app.active = None
        seen = threading.Event()
        hold = threading.Event()

        def launch(path, notify, **kwargs):
            self.assertTrue(kwargs["water"])
            self.assertEqual("linac", path.parent.name)
            self.assertTrue((path/"water.rays").is_file())
            seen.set()
            hold.wait(8)
            self.assertTrue((path/"cancel.request").exists())
            raise workbench.Cancelled()

        with patch("workbench.launch", launch):
            first = self.api(self.request)
            try:
                self.assertTrue(seen.wait(8))
                self.assertTrue(first["busy"])
                self.assertFalse(self.app.idle(-1))
                self.assertIsNotNone(self.app.snapshot()["linac"])
                for fn in (self.app.doctor, self.app.select_case, self.app.stop,
                           lambda: self.app.run({}), lambda: self.api(self.request),
                           lambda: self.app.resume("other"), lambda: self.app.experiments.start("x")):
                    with self.assertRaises(ValueError):
                        fn()
                self.api(dict(action="cancel", id=first["task"]["id"]))
            finally:
                hold.set()
                self.app.linac.worker.join(8)
        self.assertFalse(self.app.linac.busy)
        self.assertEqual(self.api({"action":"status"})["task"]["state"], "cancelled")
        self.assertFalse(list(self.app.root.rglob("*.rays")))
        self.assertEqual(self.api(dict(action="history"))["history"], [])
        self.assertFalse(list(self.app.results.iterdir()))

    def test_complete_marker_and_tamper(self):
        root = self.app.root/"linac"/records_id()
        (root/"gpu").mkdir(parents=True)
        path = root/"gpu"/"energy.f64"
        with path.open("wb") as f:
            f.truncate(8*report.N**3)
        self.assertFalse(self.api(dict(action="history"))["history"])
        meta = dict(id=root.name, identity=dict(demo=True),
                    request=dict(format=native.FORMAT, photons=96000, engine="gpu", spectrum="6mv",
                                 rays_sha256="0"*64, seed=42), delivery=dict(group=1, beam=1),
                    results=dict(gpu=dict(grid_sha256=st.sha(path))))
        report.save(root, meta)
        self.assertEqual(report.load(root, verify_grids=True), meta)
        self.assertEqual(len(self.api(dict(action="history"))["history"]), 1)
        with path.open("r+b") as f:
            f.write(b"x")
        with self.assertRaises(ValueError):
            self.api(dict(action="volume", arm="gpu", id=root.name))
        with (root/"report.json").open("ab") as f:
            f.write(b" ")
        with self.assertRaises(ValueError):
            self.api(dict(action="report", id=root.name))


def records_id():
    return "20261224-120000-aaaaffff"


if __name__ == "__main__":
    unittest.main()
