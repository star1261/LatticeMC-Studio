"""Read-only after-the-fact selections on nonuniform dose grids."""
from __future__ import annotations

import json
from pathlib import Path
import struct
import tempfile
from types import SimpleNamespace as NS
import unittest
from unittest import mock
import zlib

import numpy as np

import review_data as rd
import review_planes as rp
import review_regions as rr
import study_job
import study_regions


def example():
    spec = dict(shape=[3, 1, 1], spacing_mm=[2, 4, 5],
                bounds_rel_mm=[[-2.5, 2.5], [-2, 2], [-2.5, 2.5]])
    edges, axes = study_regions.cell_axes(spec)
    return NS(axes=axes, edges=edges, shape=spec["shape"], spec=spec, center=np.array([10., -2., 5.]),
              grams=np.array([1., 2., 3.]), dose={"cpu": np.array([0., 3., 12.]).reshape(3, 1, 1)},
              saved_count=0, saved=None, cfg={}, record={"status": {"blocks": 2}})


BOX = dict(kind="box", center_mm=[10, -2, 5], size_mm=[5, 4, 5])


class RegionTest(unittest.TestCase):
    def test_mass_vs_clipped_cell_volume(self):
        data = rr.custom(example(), "cpu", BOX)
        self.assertEqual(data["state"], "full")
        self.assertEqual(data["cells"], 3)
        self.assertAlmostEqual(data["grams"], 6)
        self.assertAlmostEqual(data["volume_ml"], .1)
        v = data["values"]
        self.assertEqual(v["mean"], 7.)
        self.assertAlmostEqual(v["volume_mean"], 3.6)
        self.assertEqual([v["d2"], v["d50"], v["d95"], v["d98"]], [12., 3., 0., 0.])
        self.assertEqual(v["dvh"][20:22], [12., 3.])
        self.assertEqual(data["reason"], "compact")
        self.assertIsNone(v["se"])

    def test_partial_outside_too_small_and_zero(self):
        s = example()
        box = dict(BOX, center_mm=[8.5, -2, 5])
        partial = rr.custom(s, "cpu", box)
        self.assertEqual((partial["state"], partial["cells"]), ("partial", 2))
        self.assertIsNone(rr.compare([partial, partial]))
        zero = rr.custom(s, "cpu", dict(box, size_mm=[2, 4, 5]))
        self.assertEqual((zero["state"], zero["values"]["mean"]), ("full", 0))
        self.assertEqual(rr.compare([zero, rr.custom(s, "cpu", BOX)])["mean"], 7.)
        for x, expected in [(10, "no_centres"), (13, "unscored")]:
            for kind, args in [("box", dict(size_mm=[.1, .1, .1])), ("sphere", dict(radius_mm=.05))]:
                result = rr.custom(s, "cpu", dict(kind=kind, center_mm=[x, -2, 5], **args))
                self.assertEqual((result["state"], result["values"]), (expected, None))

    def test_shell_excludes_inner_radius_includes_outer_radius(self):
        s = example()
        data = rr.custom(s, "cpu", dict(kind="shell", center_mm=[10, -2, 5], inner_mm=.5, radius_mm=2))
        self.assertEqual((data["state"], data["cells"], data["grams"]), ("full", 2, 4.))

    def test_invalid_region(self):
        for r in [
            dict(BOX, size_mm=[1, -2, 3]), dict(BOX, center_mm=[True, 2, 3]), dict(BOX, xyz=0),
            dict(BOX, center_mm=[float("inf"), 2, 3]), dict(kind="shell", center_mm=[0]*3, inner_mm=2,
            radius_mm=2), dict(kind="sphere", center_mm=[0, 0, 0], radius_mm=0), [], None
        ]:
            with self.subTest(r=r), self.assertRaises(ValueError):
                rr.validate(r)

    def test_subset_no_confidence_from_missing_cells(self):
        s = example()
        s.saved_count = 2
        for ids in [[0, 1], [0, 2]]:
            s.saved = np.array(ids)
            data = rr.custom(s, "cpu", BOX)
            self.assertEqual(data["reason"], "missing_blocks")
            self.assertIsNone(data["values"]["se"])
            self.assertEqual(data["values"]["mean"], 7.)
        s.saved = None
        s.saved_count = 3
        self.assertEqual(rr.custom(s, "cpu", dict(BOX, size_mm=[8, 4, 5]))["reason"], "partial")

    @mock.patch("review_regions.study_measure.factor", return_value=1.)
    def test_full_and_sparse_recompute_from_whole_blocks(self, factor):
        s = example()
        with tempfile.TemporaryDirectory() as tmp:
            s.root = Path(tmp)
            (s.root/"cpu").mkdir()
            file = s.root/"cpu"/study_job.BLOCKS
            s.saved_count = 3
            np.array([[0., 4., 32.], [0., 8., 40.]], dtype="<f8").tofile(file)
            result = rr.custom(s, "cpu", BOX)
            self.assertTrue(result["complete_blocks"])
            self.assertEqual(result["blocks"], 2)
            self.assertAlmostEqual(result["values"]["se"], 1.)
            s.saved_count = 2
            s.saved = np.array([0, 2])
            np.array([[0., 32.], [0., 40.]], dtype="<f8").tofile(file)
            r = dict(kind="sphere", center_mm=[12, -2, 5], radius_mm=.5)
            self.assertAlmostEqual(rr.custom(s, "cpu", r)["values"]["se"], 4/3)
            np.array([[0., 30.], [0., 40.]], dtype="<f8").tofile(file)
            with self.assertRaises(ValueError):
                rr.custom(s, "cpu", r)


class PlaneTest(unittest.TestCase):
    def test_containing_cell_no_extrapolation(self):
        s = example()
        self.assertEqual(rp.point(s, "cpu", [-2.5, 0, 0])["dose"], 0.)
        self.assertEqual(rp.point(s, "cpu", [1.5, 0, 0])["center_mm"], [12, -2, 5])
        self.assertIsNone(rp.point(s, "cpu", [2.5, 0, 0])["dose"])
        p = rp.raster(s, "cpu", rp.PLANES["xy"], [-3, -1, -.5, 1.5, 2.5], [0, 3], 1)
        np.testing.assert_equal(p[0], [np.nan, 0, 3, 12, np.nan])
        self.assertTrue(np.isnan(p[1]).all())

    @mock.patch("review_planes.MAX_WIDTH", 4)
    def test_lps_native_alignment_and_bit_order(self):
        s = example()
        s.native = (2, 2, 2)
        s.g = dict(half_mm=[1]*3, bounds_rel_mm=[[-1, 1]]*3, spacing_mm=[1]*3)
        s.scan = np.arange(8).reshape(s.native)
        s.ct_index = lambda p: (1, 1, 1)
        s.mask = lambda roi: np.array([1 << 7], dtype=np.uint8)
        for axis, expected in [("xy", [[1, 5], [3, 7]]), ("xz", [[3, 7], [2, 6]]),
                               ("yz", [[5, 7], [4, 6]])]:
            req = dict(point_mm=[10.5, -1.5, 5.5], roi=1, axis=axis, zoom=1, view="ct")
            wire = zlib.decompress(rp.encode([(s, "cpu")], req))
            n, = struct.unpack_from("<I", wire)
            meta = json.loads(wire[4:4+n])
            self.assertEqual((meta["hu"], meta["slice"], meta["mask_shape"]), (7., 1, [2, 2]))
            a = np.frombuffer(wire, offset=4+(n+3)//4*4, count=16, dtype="<f4")
            np.testing.assert_equal(a.reshape(4, 4)[::2, ::2], expected)
            self.assertEqual(wire[-4:], bytes([0, 0, 0, 1]))

    def test_refuse_mixed_cases_or_duplicate_result(self):
        a = NS(case="one", case_sha="a", g={}, rois={}, dose={"cpu": None, "gpu": None}, record={"units": "u"})
        b = NS(**vars(a))
        view = rd.Review(None, None)
        studies = {"a": a, "b": b}
        view.study = studies.__getitem__
        picks = [dict(id=k, arm="cpu") for k in studies]
        self.assertEqual(len(view.select(picks)), 2)
        self.assertEqual(len(view.select([picks[0], dict(id="a", arm="gpu")])), 2)
        with self.assertRaises(ValueError):
            view.select(picks[:1]*2)
        for key, val in dict(case="two", case_sha="b", g={"spacing": 1}, record={"units": "other"}).items():
            with self.subTest(key=key), mock.patch.object(b, key, val), self.assertRaises(ValueError):
                view.select(picks)

    def test_changed_file_stamp(self):
        view = rd.Review(None, lambda *_: ("new",))
        view.app = NS(cases="root")
        with self.assertRaises(ValueError):
            view.unchanged(NS(root="path", stamp=("old",), cfg={}))
