"""Only original, jointly covered ROI centres are compared."""
from pathlib import Path
import sys
import unittest

import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import rt_dose


class CommonCentres(unittest.TestCase):
    def run_pair(self, left, right, count=None, **kw):
        n = len(left)
        g = dict(shape=[n, 1, 1], spacing_mm=[2., 1., 3.], first_center_mm=[4., -2., 3.])
        mask = np.packbits(np.ones(n, dtype=bool), bitorder="little")

        def side(values, unit):
            def sample(xyz):
                index = ((xyz[:, 0]-4.)/2.).astype(int)
                return np.asarray(values)[index]
            return sample, 10., unit
        return rt_dose.paired(g, mask, [side(left, "simulation"), side(right, "GY")],
                              original_voxels=n if count is None else count, **kw)

    def test_equal_counts_different_locations(self):
        x = self.run_pair([1., 0., 4., np.nan], [np.nan, 3., 5., 9.])
        self.assertEqual(x["study"]["covered"], x["hospital"]["covered"])
        shared = x["common"]
        self.assertEqual(shared["covered"], 2)
        self.assertAlmostEqual(shared["ml"], .012)
        self.assertEqual(shared["study"]["mean"], 2.)
        self.assertEqual(shared["hospital"]["mean"], 4.)
        self.assertEqual(shared["study"]["dvh"][1], 50.)
        self.assertIsNone(shared["study"]["dxx"])
        self.assertEqual(shared["study"]["unit"], "simulation")
        self.assertEqual(shared["hospital"]["unit"], "GY")

    def test_disjoint_and_missing_original(self):
        x = self.run_pair([1., np.nan], [np.nan, 1.])
        self.assertEqual(x["common"]["covered"], 0)
        self.assertIsNone(x["common"]["hospital"]["dvh"])
        self.assertIsNone(x["common"]["study"]["mean"])
        x = self.run_pair([1., 2.], [1., 2.], count=3)
        self.assertFalse(x["common"]["study"]["full"])
        self.assertIsNone(x["common"]["hospital"]["dxx"])

    def test_full_and_clipped(self):
        n = 32768*8+9
        a = np.arange(n) % 11
        x = self.run_pair(a, a)
        self.assertEqual(x["common"]["study"], x["study"])
        self.assertEqual(x["common"]["hospital"], x["hospital"])
        self.assertIsNotNone(x["common"]["study"]["dxx"])
        x = self.run_pair(a, a, partial=True)
        self.assertTrue(x["hospital"]["full"])
        self.assertFalse(x["study"]["full"])
        self.assertIsNone(x["common"]["hospital"]["dxx"])
        self.assertIsNone(x["common"]["study"]["dxx"])
        self.assertEqual(x["common"]["covered"], n)


if __name__ == "__main__":
    unittest.main()
