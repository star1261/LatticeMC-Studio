"""Synthetic crop and DVH regressions, including the original RC3 replay contract."""
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import dosegrid
import geometry
import records
import review_regions
import settings as st
import structures
import study_regions


class VolumeBoundaries(unittest.TestCase):
    def setUp(self):
        self.g = geometry.make_native([512, 1, 1], [.7, 1., 1.], [0.]*3)
        self.rho = (1. + np.arange(512) % 3).reshape(512, 1, 1)
        self.mask = np.zeros((512, 1, 1), dtype=bool)

    def spec(self, low=1.4, high=3.5):
        return dosegrid.describe(self.g, dict(spacing_mm="native",
            bounds_rel_mm=[[low, high], [-.5, .5], [-.5, .5]]))

    def region(self, spec, stable=True):
        grams = dosegrid.masses(self.g, spec, self.rho, stable=stable).ravel()
        return study_regions.overlap(self.g, spec, self.mask, self.rho, grams, {}, stable=stable)

    def test_face_contact_has_no_volume_in_preview_or_scoring(self):
        for x in (1.4, np.nextafter(1.4, 0.), np.nextafter(1.4, 2.)):
            for sign in (-1, 1):
                with self.subTest(x=x, sign=sign):
                    self.mask[:] = False
                    self.mask[254:258] = True
                    spec = self.spec(float(x), 35.) if sign == 1 else self.spec(-35., -float(x))
                    self.assertEqual(dosegrid.coverage(self.g, spec, self.mask)["state"], "unscored")
                    r = self.region(spec)
                    self.assertEqual((r.meta["state"], r.ids.size, r.meta["volume_ml"]),
                                     ("unscored", 0, 0.))
                    self.assertFalse(study_regions.intersecting(spec, self.g, self.mask).any())

    def test_real_sliver_and_interior_faces(self):
        self.mask[245:258] = True
        spec = self.spec(1.4-1.e-9)
        r = self.region(spec)
        self.assertEqual(r.meta["state"], "partial")
        self.assertAlmostEqual(r.meta["volume_ml"], 1.e-12, delta=5.e-19)
        self.assertAlmostEqual(r.meta["coverage"], dosegrid.coverage(self.g, spec, self.mask)["fraction"])
        self.mask[:] = False
        self.mask[258:260] = True
        np.testing.assert_array_equal(self.region(self.spec()).ids, [0, 1])
        # Preserve a strictly positive, single-ulp clipped tail.
        tiny = self.spec(-177.8, -177.1)
        self.assertTrue((dosegrid.masses(self.g, tiny, self.rho) > 0).all())

    def test_archive_dispatch_and_rc3_mass_bytes(self):
        self.mask[258:260] = True
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # An in-progress segment has no version file. A recorded RC3 run
            # has a version file but no volume_statistics field.
            self.assertTrue(dosegrid.volume_v2(root))
            st.write(root/"version.json", dict(version=st.VERSION))
            stable = dosegrid.volume_v2(root)
            self.assertFalse(stable)
            r = self.region(self.spec(), stable)
            np.testing.assert_array_equal(r.ids, [0, 1, 2])
            old = dosegrid.masses(self.g, self.spec(), self.rho, stable=stable).ravel()
            np.testing.assert_array_equal(old, [.0007000000000000166, .0014000000000000004,
                                                .002099999999999989])
            (root/"version.json").write_bytes(st.canonical(dict(volume_statistics="unknown")))
            with self.assertRaisesRegex(ValueError, "DVH"):
                dosegrid.volume_v2(root)
            job = records.request(root, root, dict(st.BASE))
            self.assertTrue(dosegrid.volume_v2(job))
            self.assertEqual(st.read(job/"version.json")["volume_statistics"], dosegrid.VOLUME_SCHEMA)


class VolumeQuantiles(unittest.TestCase):
    def test_custom_box_and_native_have_identical_d2(self):
        shape = (100, 50, 20)
        edges = [np.arange(k+1, dtype=float)-k/2 for k in shape]
        a = np.ones(100_000, dtype="<f4")
        a[:2000] = 10.
        mass = np.full(a.size, .001)
        study = SimpleNamespace(axes=[v[:-1]+.5 for v in edges], edges=edges, center=np.zeros(3),
                                grams=mass, dose={"gpu": a}, saved_count=0)
        region = dict(kind="box", center_mm=[0., 0., 0.], size_mm=list(shape))
        custom = review_regions.custom(study, "gpu", region)
        self.assertEqual((custom["state"], custom["values"]["d2"]), ("full", 10.))
        self.assertEqual(custom["values"]["dvh"], structures.dose_stats(a, mass)["dvh"])
        self.assertEqual(structures.dose_stats(a, mass, mass, stable=False)["d2"], 1.)

    def test_weighted_steps_and_real_shortfall(self):
        # Every adjacent pair spans exactly 0.002 mL. A full 1% is 1000 cells.
        values = np.repeat(np.arange(100, 0, -1), 1000)
        volume = np.tile([.0005, .0015], 50_000)
        before = volume.copy()
        mass = np.ones_like(volume)
        result = structures.dose_stats(values, mass, volume)
        self.assertEqual(result["dvh"], [100] + list(range(100, 0, -1)))
        np.testing.assert_array_equal(volume, before)
        volume[0] -= 1.e-8
        self.assertEqual(structures.dose_stats(values, mass, volume)["d2"], 98.)

    def test_odd_and_singleton_weighted_tails(self):
        for n in (1, 2, 3, 7, 17, 99, 128, 257, 1001):
            weights = np.arange(1, n+1)
            expected = np.searchsorted(np.cumsum(weights)*100, weights.sum()*np.arange(101))
            actual = structures.dose_stats(np.arange(n, 0, -1), weights, weights)
            np.testing.assert_array_equal(actual["dvh"], n-expected)


if __name__ == "__main__":
    unittest.main()
