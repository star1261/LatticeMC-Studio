"""Synthetic verification of fixed-sample decision logic and input isolation."""
from __future__ import annotations

import copy
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from scipy.stats import t

sys.path.insert(0, str(Path(__file__).resolve().parent))
import accuracy_interface as interface
import accuracy_noise as noise
import accuracy_report as report
import accuracy_run as run
from accuracy_stats import compare, overall, verdict
from accuracy_scaling import prefix, summarize, save
import anatomy
import records
import workbench


class Accuracy(unittest.TestCase):
    def test_fieller_endpoints_invert_the_paired_t_test(self):
        x = np.array([1., 1.11, .95, 1.08, .9])
        y = np.array([1.02, 1.10, .93, 1.08, .91])
        result = compare(x, y, limit=1., floor=1.e-9)
        self.assertEqual(result["status"], "inconclusive")
        for endpoint in result["ci95_pct"]:
            contrast = y - x * (1. + endpoint/100.)
            statistic = abs(contrast.mean()) * np.sqrt(len(x)) / contrast.std(ddof=1)
            self.assertAlmostEqual(statistic, t.ppf(.975, 4), places=10)

    def test_limits_and_aggregate(self):
        self.assertEqual(verdict([-1, 1], 1), "pass")
        self.assertEqual(verdict([-2, -1], 1), "inconclusive")
        self.assertEqual(verdict([-2, -1.1], 1), "fail")
        self.assertEqual(verdict([1.1, 1.9], 1), "fail")
        self.assertEqual(verdict([-.5, 1.1], 1), "inconclusive")
        self.assertEqual(verdict(None, 1), "unavailable")
        self.assertEqual(overall(["pass", "pass"]), "pass")
        self.assertEqual(overall(["pass", "unavailable"]), "inconclusive")
        self.assertEqual(overall(["inconclusive", "fail"]), "fail")
        with self.assertRaises(ValueError):
            overall([])

    def test_low_reference_is_never_accepted(self):
        for x in ([0.] * 5, [1.e-12] * 5, [1., 0., 0., 0., 0.]):
            m = compare(x, x, limit=3., floor=1.e-9)
            self.assertIsNone(m["ci95_pct"])
            self.assertEqual(m["status"], "unavailable")
            self.assertEqual(m["delta"], 0.)
        for y in ([1, 1], [0, np.nan, 0], [-1, 0, 1], [0, np.inf, 0]):
            with self.assertRaises(ValueError):
                compare([1, 1, 1], y, limit=3., floor=1.e-9)

    def test_correlated_noise_and_repeated_sources(self):
        plan = run.protocol(["native"], [1, 2, 3, 4, 5], 100, 4)
        rows = [dict(seed=i, arms={arm: dict(source_hash=str(i), values={
            k: i * (1 if arm == "cpu" else 1.005) for k in run.LIMITS})
                                    for arm in report.ARM}) for i in plan["seeds"]]
        self.assertEqual(report.assess(rows, plan)["standard_vs_cpu"]["status"], "pass")
        for issue in ("missing", "unpaired", "duplicate", "partial"):
            changed = copy.deepcopy(rows)
            if issue == "missing":
                changed.pop()
            elif issue == "unpaired":
                changed[0]["arms"]["cpu"]["source_hash"] = "new"
            elif issue == "duplicate":
                changed[1]["arms"] = changed[0]["arms"]
            else:
                del changed[2]["arms"]["standard"]["values"]["midpoint"]
            with self.subTest(issue=issue), self.assertRaises(ValueError):
                report.assess(changed, plan)

    def test_refuse_existing_output_and_duplicates(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            marker = root / "keep"
            marker.write_text("saved")
            for call in (run.run, lambda p, d: report.save(d, p)):
                with self.assertRaises(FileExistsError):
                    call(root, {})
                self.assertEqual(marker.read_text(), "saved")
        for seeds in ([1, 2], [1, 1, 2], [1, 2, 0], [1, 2, 10**9+1]):
            with self.assertRaises(ValueError):
                run.protocol(["native"], seeds, 100, 4)

    def test_uniform_phantom_cannot_relax_patient_import(self):
        uniform = np.full((4, 4, 4), -90)
        run.UniformWater.check_hu_range(uniform)
        with self.assertRaises(ValueError):
            anatomy.Scan.check_hu_range(uniform)
        uniform[0] = 0
        with self.assertRaises(ValueError):
            run.UniformWater.check_hu_range(uniform)

    def test_nested_prefixes_are_paired_per_seed(self):
        rows = []
        for seed in (1, 2, 3, 4, 5):
            arms = {"cpu": {"blocks": {"core": [1.] * 4}},
                    "standard": {"blocks": {"core": [.99 + seed/100, 1., 1., 1.]}}}
            rows.append({"arms": arms})
        short, full = [prefix(rows, "standard", "core", n, 1.e-9) for n in (100, 200)]
        self.assertEqual(short["n"], 5)
        self.assertAlmostEqual(short["pct"], 1.)
        self.assertAlmostEqual(full["pct"], .5)
        self.assertAlmostEqual(full["pct_se"] / short["pct_se"], .5)
        for packets in (50, 125, 250):
            with self.assertRaises(ValueError):
                prefix(rows, "standard", "core", packets, 1.e-9)

    def test_sample_scaling_requires_independent_cohorts(self):
        def experiment(seeds, n):
            plan = run.protocol(["native"], seeds, n, 4)
            rows = []
            for seed in seeds:
                arms = {}
                for arm in report.ARM:
                    values = {k: 1. if arm == "cpu" else 1.-seed/1000 for k in run.LIMITS}
                    blocks = {k: [v]*(n//50) for k, v in values.items()}
                    arms[arm] = dict(values=values, source_hash=str(seed), blocks=blocks)
                rows.append(dict(seed=seed, arms=arms))
            scene = dict(geometry={"shape": [7, 5, 4], "spacing_mm": [2, 3, 4]},
                         rows=rows, comparisons=report.assess(rows, plan))
            return dict(status="pass", protocol=plan, sources={"versions": {"components": {}}},
                        photons=9744*n, scenes={"native": scene})
        a, b = experiment([1, 2, 3], 100), experiment([4, 5, 6], 500)
        data = summarize(a, b)
        self.assertEqual(len(data["rows"]), 6)
        self.assertEqual([v["packets"] for v in data["rows"][0]["trend"]], [100, 250, 500])
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "test"
            save(data, out)
            self.assertNotIn("/*DATA*/null", (out / "index.html").read_text(encoding="utf8"))
        for wrong in (experiment([3, 4, 5], 500), experiment([4, 5, 6], 100)):
            with self.assertRaises(ValueError):
                summarize(a, wrong)
        b["scenes"]["native"]["geometry"]["shape"][0] = 8
        with self.assertRaises(ValueError):
            summarize(a, b)

    def test_followup_has_one_disjoint_direction_check(self):
        self.assertEqual(len(set(interface.SEEDS)), 12)
        self.assertFalse(set(interface.SEEDS) & set(run.SEEDS))
        self.assertIn("同向", interface.interpretation([.001, .2]))
        self.assertIn("反向", interface.interpretation([-.1, -.01]))
        for interval in (None, [0, .1], [-.1, 0], [-.1, .2]):
            self.assertIn("不足", interface.interpretation(interval))

    def test_spatial_noise_cross_seed_identity(self):
        rng = np.random.default_rng(560)
        shape = (3, 2, 4)
        ref = 9. + rng.random((10, *shape))
        trial = ref + rng.normal(size=ref.shape)
        delta = trial-ref
        stats = noise.moments(zip(ref, trial), shape)
        self.assertTrue(np.allclose(stats["variance"], np.var(delta, axis=0, ddof=1)/10))
        mask = rng.random(shape) > .3
        region = noise.summarize_field(stats, mask, 1.e-9)
        expected = np.mean([np.mean(x[mask]*y[mask]) for i, x in enumerate(delta)
                            for j, y in enumerate(delta) if i != j])
        self.assertAlmostEqual(region["excess_ms"], expected)
        self.assertEqual(region["cells"], int(mask.sum()))
        with self.assertRaises(ValueError):
            noise.moments([(ref[0], trial[0])]*2, shape)
        with self.assertRaises(ValueError):
            noise.moments([(ref[0], -trial[0])]*3, shape)

    def test_spatial_zero_and_negative_estimates(self):
        x = np.ones(2)
        a = noise.moments([(x, x*1.01)]*4, (2,))
        fixed = noise.summarize_field(a, slice(None), 1.e-9)
        self.assertAlmostEqual(fixed["observed_pct"], 1.)
        self.assertEqual(fixed["noise_pct"], 0.)
        b = noise.moments([(x, v*x) for v in (.5, 1., 1.5)], (2,))
        sample = noise.summarize_field(b, slice(None), 1.e-9)
        self.assertLess(sample["excess_ms"], 0.)
        self.assertAlmostEqual(sample["observed_ms"], 0.)
        c = noise.moments([(x*0, x)]*3, (2,))
        zero = noise.summarize_field(c, slice(None), 1.e-9)
        self.assertIsNone(zero["noise_pct"])
        self.assertEqual(zero["observed_ms"], 1.)

    def test_defaults_track_the_active_studio_copy(self):
        with patch.dict(os.environ, LATTICE_RUNTIME="", LATTICE_DATA=""):
            self.assertEqual(workbench.runtime_dir(), workbench.HOME.parents[1] / "LatticeGPURuntime")
            self.assertEqual(records.private_dir(), records.HOME.parents[1] / "LatticeMCPrivate")
        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, LATTICE_RUNTIME=tmp, LATTICE_DATA=tmp):
            self.assertEqual(workbench.runtime_dir(), Path(tmp).resolve())
            self.assertEqual(records.private_dir(), Path(tmp).resolve())


if __name__ == "__main__":
    unittest.main()
