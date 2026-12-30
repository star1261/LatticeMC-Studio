"""Synthetic CPU-only tests. Run from Studio with -m unittest discover -s tests -p dose_eval_data_test.py."""
from __future__ import annotations

import json
from pathlib import Path
import tempfile
from threading import Lock
from types import SimpleNamespace
import unittest
from unittest import mock

import numpy as np

import calibration
import paired
import records
import review_data
import settings as st
import structures
import study_job as job
from ui.eval import data


class EvaluationDataTest(unittest.TestCase):
    def archive(self, storage="full", *, calibrated=False, saved=(0, 2, 5, 7, 11), legacy=False):
        # Substitute the simulation/receipt replay only. Study, Review, the
        # file readers, selection, geometry, profiles and statistics are real.
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        parent = Path(tmp.name)
        self.root = root = parent/"20000101-010101-12345678"
        self.case = case = parent/"ctsynthetic"
        case.mkdir()
        root.mkdir()
        st.write(case/"case.json", dict(calibration=calibrated, notes="PRIVATE"))
        st.write(root/records.RECEIPT, dict(id=root.name))
        self.digest = st.sha(root/records.RECEIPT)
        scan = np.arange(-9, 9, dtype="<i2")
        scan.tofile(case/"scan.i16")
        if calibrated:
            (scan.astype("<f4") + .25).tofile(case/calibration.HU_FILE)
        (case/"gtv.bits").write_bytes(bytes([129, 0, 2]))
        structures.path(case, 4).write_bytes(bytes([34, 128, 1]))

        grid = dict(shape=[3, 2, 2], spacing_mm=[2, 2, 2], bounds_rel_mm=[[-2.5, 2.5], [-2, 2], [-2, 2]])
        cfg = dict(st.BASE, engine="pair", phantom="case", case_id=case.name, scoring=dict(grid=grid))
        st.write(root/"request.json", cfg)
        ids = np.arange(12) if storage == "full" else np.array(saved if storage == "standard" else [], dtype="<i4")
        if storage == "standard":
            ids.tofile(root/job.INDEX)
        np.ones(12, dtype="<f8").tofile(root/job.MASS)
        self.samples = {}
        devices = {}
        for arm in st.modes(cfg):
            (root/arm).mkdir()
            v = np.arange(48, dtype="<f8").reshape(4, 12)
            v[:, 0] = 0
            v[:, 1] = [1.e10, 1.e10 + 1, 1.e10 + 2, 1.e10 + 3]
            v[:, 2] = 7
            v[:, 5] = [0, 0, 0, 1] if arm == "gpu" else [2, 3, 4, 5]
            self.samples[arm] = v
            if len(ids):
                v[:, ids].tofile(root/arm/job.BLOCKS)
            dose = v.mean(axis=0).astype("<f4")
            dose.tofile(root/(arm + ".f32"))
            devices[arm] = dict(dose_sha256=st.sha(root/(arm + ".f32")), blocks=4,
                                dose_max=float(dose.max()), photons=4000)
        empty = dict(label="Test ROI", cells=0, grams=0, volume_ml=0, state="unscored")
        sites = [dict(empty, role="target_union", index=0), dict(empty, role="OAR", index=1, owner=4),
                 dict(role="site", kind="core", index=2, a=0, b=None, center=[1, 0, 0],
                      owner=0, rmin_mm=0, rmax_mm=1)]
        self.record = dict(schema=job.SCHEMA, config=cfg, storage=storage, grid=grid,
                           geometry=dict(shape=[3, 3, 2], center_mm=[10, -7, 8]),
                           locations=sites, ratios=[dict(owner=0)], units="test", devices=devices,
                           status=dict(blocks=4), cost=dict(stored_cells=len(ids)),
                           path="PRIVATE", notes="PRIVATE")
        if not legacy:
            self.record["profiles"] = dict(pairs=[dict(a=0, b=1)], radial=[])
        for patch in (mock.patch.object(records, "verify", return_value=self.record),
                      mock.patch.object(st, "validated", return_value=cfg)):
            patch.start()
            self.addCleanup(patch.stop)
        history = [dict(id=root.name, state="complete", config=cfg, notes="PRIVATE", path="PRIVATE")]
        app = SimpleNamespace(cases=parent, completed=lambda key: parent/key, lock=Lock(), history=history)
        self.review = review_data.Review(app, lambda *_: 1)
        self.addCleanup(self.review.cache.clear)
        self.picks = [dict(id=root.name, arm=arm) for arm in ("cpu", "gpu")]

    def binary(self, op, slot=0, **extra):
        request = dict(op=op, picks=[self.picks[slot]], digest=self.digest, **extra)
        value = data.process(self.review, request)
        self.assertIsInstance(value, (bytes, memoryview))
        self.assertEqual(len(value), memoryview(value).nbytes)
        self.assertTrue(memoryview(value).readonly)
        return bytes(value)

    def test_catalog_open_no_extra_reads_and_clipped_axes(self):
        self.archive()
        catalog = data.process(self.review, dict(op="list"))
        self.assertEqual(catalog, review_data.catalog(self.review.app))
        with mock.patch.object(data.study_profiles, "from_archive", side_effect=AssertionError), \
             mock.patch.object(data, "_rse", side_effect=AssertionError):
            result = data.process(self.review, dict(op="open", picks=self.picks))
        self.assertNotIn("PRIVATE", json.dumps([catalog, result], allow_nan=False))
        self.assertEqual(result["geometry"]["shape"], [3, 3, 2])
        self.assertEqual(result["case_digest"], st.sha(self.case/"case.json"))
        self.assertTrue(result["same_grid"])
        self.assertEqual(len(result["presets"]), 2)
        for item, pick in zip(result["studies"], self.picks, strict=True):
            self.assertEqual(item["digest"], self.digest)
            self.assertEqual(item["dose_sha256"], self.record["devices"][pick["arm"]]["dose_sha256"])
            self.assertEqual(item["shape"], [3, 2, 2])
            self.assertEqual(item["spacing_mm"], [2, 2, 2])
            self.assertEqual(item["axes"][0], [-1.5, .5, 2.])
            self.assertEqual(item["edges"][0], [-2.5, -.5, 1.5, 2.5])
            self.assertEqual(item["scan_type"], "<i2")
            for key in ("config", "locations", "ratios", "profiles"):
                self.assertEqual(item["record"][key], self.record[key])

    def test_legacy_profiles_once_and_no_archive_mutation(self):
        self.archive(legacy=True)
        before = {p: st.sha(p) for p in self.root.parent.rglob("*") if p.is_file()}
        with mock.patch.object(data.study_profiles, "from_archive", wraps=data.study_profiles.from_archive) as read:
            result = data.process(self.review, dict(op="open", picks=self.picks))
            self.assertEqual(read.call_count, 1)
            read.reset_mock()
        for item in result["studies"]:
            self.assertEqual(item["record"]["profiles"]["radial"][0]["sites"], [2])
        self.assertNotIn("profiles", self.record)
        self.binary("rse")
        self.assertEqual(before, {p: st.sha(p) for p in self.root.parent.rglob("*") if p.is_file()})

    def test_native_scan_dose_and_little_bit_masks(self):
        self.archive()
        self.assertEqual(self.binary("ct"), (self.case/"scan.i16").read_bytes())
        for slot, pick in enumerate(self.picks):
            self.assertEqual(self.binary("dose", slot), (self.root/(pick["arm"] + ".f32")).read_bytes())
        for roi, expected in enumerate(([0, 7, 17], [1, 5, 15, 16])):
            raw = np.frombuffer(self.binary("mask", roi=roi), "u1")
            bits = np.unpackbits(raw, bitorder="little")
            self.assertEqual(len(raw), 3)
            self.assertEqual(np.flatnonzero(bits).tolist(), expected)

    def test_calibrated_scan_preferred(self):
        self.archive(calibrated=True)
        result = data.process(self.review, dict(op="open", picks=self.picks[:1]))
        self.assertEqual(result["studies"][0]["scan_type"], "<f4")
        self.assertEqual(self.binary("ct"), (self.case/calibration.HU_FILE).read_bytes())

    @mock.patch.object(data, "_TILE_ELEMENTS", 12)
    def test_full_tiles_match_scalar_estimates_per_arm(self):
        self.archive()
        for slot, pick in enumerate(self.picks):
            with mock.patch.object(data.measure, "batch_rse", wraps=data.measure.batch_rse) as reduce:
                v = np.frombuffer(self.binary("rse", slot), "<f4")
                self.assertEqual(reduce.call_count, 4)
                self.assertTrue(all(call.args[0].size <= 12 for call in reduce.call_args_list))
            values = self.samples[pick["arm"]]
            expected = [paired.estimate(x)[0]["rse"] for x in values.T]
            np.testing.assert_allclose(v, np.array(expected, dtype=float)*100, rtol=1.e-6, equal_nan=True)
            self.assertGreater(v[1], 0)
            self.assertEqual(v[2], 0)
        self.assertEqual(v[5], 100)

    def test_sparse_scatter_and_unsupported_cells(self):
        self.archive("standard")
        v = np.frombuffer(self.binary("rse", 1), "<f4")
        self.assertEqual(len(v), 12)
        self.assertEqual(np.flatnonzero(np.isfinite(v)).tolist(), [2, 5, 7, 11])
        self.assertEqual((v[2], v[5]), (0, 100))
        self.assertAlmostEqual(v[11], 100*paired.estimate(self.samples["gpu"][:, 11])[0]["rse"], places=5)

    def test_empty_standard_grid(self):
        self.archive("standard", saved=())
        self.assertTrue(np.isnan(np.frombuffer(self.binary("rse"), "<f4")).all())

    def test_zero_or_invalid_samples_are_never_reported_as_precise(self):
        self.archive()
        samples = self.samples["cpu"]
        samples[0, 1:4] = [-1, np.nan, np.inf]
        samples.tofile(self.root/"cpu"/job.BLOCKS)
        v = np.frombuffer(self.binary("rse"), "<f4")
        self.assertTrue(np.isnan(v[:4]).all())
        self.assertTrue(np.isfinite(v[4:]).all())
        self.record["devices"]["cpu"]["blocks"] = 1
        self.assertTrue(np.isnan(np.frombuffer(self.binary("rse"), "<f4")).all())

    def test_compact_rejected_dose_still_readable(self):
        self.archive("compact")
        with self.assertRaisesRegex(ValueError, "精简"):
            self.binary("rse")
        self.assertEqual(len(self.binary("dose")), 48)

    def test_truncated_blocks_are_rejected_on_demand(self):
        self.archive()
        (self.root/"cpu"/job.BLOCKS).write_bytes(bytes(8))
        with self.assertRaisesRegex(ValueError, "大小"):
            self.binary("rse")

    def test_paired_selection_rechecks_each_archive_once(self):
        self.archive()
        self.review.study(self.root.name)
        self.review.signature = mock.Mock(return_value=1)
        data.process(self.review, dict(op="open", picks=self.picks))
        # Two cache lookups, then just one post-read stamp for the same files.
        self.assertEqual(self.review.signature.call_count, 3)

    def test_request_schema_digest_and_change_guard(self):
        self.archive()
        picks = self.picks[:1]
        for request in [None, {}, dict(op="list", picks=[]), dict(op="open", picks=[]),
                        dict(op="open", picks=picks*2), dict(op="open", picks=picks, path="x"),
                        dict(op="dose", picks=picks), dict(op="rse", picks=self.picks, digest=self.digest),
                        dict(op="mask", picks=picks, digest=self.digest), dict(op="unknown", picks=picks)]:
            with self.subTest(request=request), self.assertRaises(ValueError):
                data.process(self.review, request)
        for roi in (True, -1, 2, 0., "0"):
            with self.subTest(roi=roi), self.assertRaises(ValueError):
                self.binary("mask", roi=roi)
        for op in ("ct", "dose", "mask", "rse"):
            with self.subTest(op=op), self.assertRaisesRegex(ValueError, "归档已变化"):
                data.process(self.review, dict(op=op, picks=picks, digest="0"*64, **({"roi": 0} if op == "mask" else {})))
        self.review.signature = mock.Mock(side_effect=[1, 2])
        with self.assertRaisesRegex(ValueError, "读取期间"):
            self.binary("dose")


if __name__ == "__main__":
    unittest.main()
