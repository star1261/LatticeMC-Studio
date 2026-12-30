"""Known affine fields give exact centre and half-cell checks on the published XYZ grid."""
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import rt_delivery
import rt_machine
import rt_water_profiles as view
import settings


class Profiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plan = rt_machine.example_plan()
        cls.static = rt_delivery.Delivery(cls.plan, 1, 3, "6mv").summary
        cls.frame = cls.static["fixed_frame"]
        cls.grid = np.arange(120)*2.5-148.75
        x = cls.grid
        cls.values = (1000. + x[:, None, None] + 2*x[None, :, None] + 3*x[None, None, :]).astype("<f8")

    def test_frames(self):
        self.assertEqual(set(self.frame), {"u", "v", "outward", "sad_mm"})
        self.assertEqual(self.frame["outward"], [0., -1., 0.])
        self.assertEqual(self.frame["u"], [1., 0., 0.])
        self.assertEqual(self.frame["v"], [0., 0., 1.])
        for beam in [1, None]:
            self.assertIsNone(rt_delivery.Delivery(self.plan, 1, beam, "6mv").summary["fixed_frame"])
        self.assertIsNotNone(rt_delivery.Delivery(self.plan, 1, 2, "6mv").summary["fixed_frame"])

    def test_exact_depth_and_transverse_physical_positions(self):
        result = view.extract(self.values, self.frame, 100., 500000)
        self.assertEqual(result["mode"], "beam")
        self.assertEqual(result["ssd_mm"], 850.)
        depth, u, v = result["lines"]
        expected = 2*(1000. + 2*self.grid)
        np.testing.assert_allclose(depth["x"], self.grid+150.)
        np.testing.assert_allclose(depth["transmitted"], expected)
        np.testing.assert_allclose(depth["percent"], expected*100./expected.max())
        for item, factor in ((u, 1), (v, 3)):
            self.assertEqual(item["reference"], 1800.)
            a = np.asarray(item["x"])
            self.assertEqual((a[0], a[-1]), (-147.5, 147.5))
            np.testing.assert_allclose(item["transmitted"], 2*(900.+factor*a))
            np.testing.assert_allclose(item["percent"], (900.+factor*a)*100./900.)
        self.assertRaises(ValueError, view.extract, self.values, self.frame, 149.99*2, 1000)

    def test_arc_and_legacy_use_global_axes(self):
        result = view.extract(self.values, None, 50., 1000000)
        self.assertEqual((result["mode"], result["depth_mm"]), ("isocentre", None))
        for i, line in enumerate(result["lines"]):
            self.assertEqual(line["name"], "XYZ"[i])
            self.assertEqual(line["reference"], self.values.max())
            np.testing.assert_allclose(line["x"], self.grid)
            np.testing.assert_allclose(line["transmitted"], 1000.+self.grid*(i+1))

    def test_zero_centre_and_unusable_depth(self):
        field = np.zeros_like(self.values)
        field[70:90] = 1.
        result = view.extract(field, self.frame, 100., 96000)
        self.assertTrue(all(r["percent"] is None for r in result["lines"]))
        self.assertGreater(max(result["lines"][1]["transmitted"]), 0.)
        for invalid in (True, "10", .1, -1, 300, float("nan")):
            self.assertRaises(ValueError, view.extract, field, self.frame, invalid, 96000)
        field[1, 1, 1] = np.nan
        self.assertRaises(ValueError, view.extract, field, self.frame, 100, 96000)

    def test_oblique_and_grid_binding(self):
        root2 = np.sqrt(.5)
        oblique = dict(self.frame, u=[root2, root2, 0.], outward=[root2, -root2, 0.])
        data = view.extract(self.values, oblique, 100., 1000000)
        self.assertAlmostEqual(data["ssd_mm"], 1000.-150./root2)
        line = data["lines"][0]
        np.testing.assert_allclose(line["transmitted"], 850.+root2*np.array(line["x"]))
        self.assertGreater(max(line["x"]), 400.)
        frame = dict(self.frame, u=self.frame["v"])
        self.assertRaises(ValueError, view.extract, self.values, frame, 100, 1000000)
        with tempfile.TemporaryDirectory() as name:
            root = Path(name).resolve()
            (root/"gpu").mkdir()
            p = root/"gpu/energy.f64"
            self.values.tofile(p)
            result = dict(arm="gpu", verified=96000, grid_sha256=settings.sha(p),
                          deposit_mev=float(self.values.sum()))
            meta = dict(request=dict(photons=96000, spectrum="6mv"), results={"gpu": result},
                        delivery=self.static, grid=dict(n=120, pitch_mm=2.5, half_mm=150,
                        order="XYZ, Z-fastest", units="MeV", dtype="<f8", centre="virtual-isocentre"))
            r = view.profiles(root, meta, "gpu", 100.)
            self.assertFalse(r["absolute_patient_dose"])
            self.assertEqual(r["counted"], "transmitted")
            result["verified"] -= 1
            self.assertRaises(ValueError, view.profiles, root, meta, "gpu", 100.)
            result["verified"] += 1
            with p.open("r+b") as fp:
                fp.write(b"\xff")
            self.assertRaises(ValueError, view.profiles, root, meta, "gpu", 100.)


if __name__ == "__main__":
    unittest.main()
