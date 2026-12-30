"""Analytic mass, coverage and coordinate checks on small independent grids."""
from __future__ import annotations

import math
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import dosegrid as dg
import geometry as geo
import settings as st


class DoseGrid(unittest.TestCase):
    def setUp(self):
        self.g = geo.make_native([7, 5, 4], [.1, .25, .4], [31.7, -19.25, 62.3])

    def test_bounded_sphere_indices_match_dense_oracle(self):
        rng = np.random.default_rng(16031)
        for shape, spacing in [([10, 8, 6], [.1, .2, .25]), ([9, 9, 9], [1.]*3),
                               ([11, 9, 7], [1., 1.25, 1.5])]:
            g = geo.make_native(shape, spacing, [-7., 18., -5.])
            half = np.asarray(g["half_mm"])
            mesh = np.indices(shape)
            for center in (np.zeros(3), half, -half, half*9., rng.random(3)*half):
                d = [(-half[a]+(mesh[a]+.5)*spacing[a]-center[a])**2 for a in range(3)]
                dist = d[0]+d[1]+d[2]
                for lo, hi in [(0., .25), (0., 1.), (.5, 1.), (1., 3.)]:
                    mask = (dist <= hi*hi) & ((lo == 0) | (dist > lo*lo))
                    expected = np.nonzero(mask)
                    self.assertEqual(bool(mask.any()), geo._has_sample(g, center, lo, hi))
                    for got, want in zip(geo.ball_indices(g, center, lo, hi), expected):
                        np.testing.assert_array_equal(got, want)

    def test_exact_native(self):
        g = self.g
        s = dg.describe(g, dict(spacing_mm="native"))
        self.assertTrue(s["native"] and s["full"])
        for key in ("shape", "spacing_mm", "first_center_mm", "bounds_rel_mm"):
            self.assertEqual(s[key], g[key])
        self.assertEqual(s, dg.describe(g, dict(spacing_mm=[.1, .25, .4])))
        self.assertEqual(s["center_rel_mm"], [0.]*3)
        self.assertEqual(dg.estimate(g, s)["energy_bytes"], 7*5*4*8)
        native = geo.make_native([20, 18, 16], [.1]*3, [0.]*3)
        self.assertEqual(dg.describe(native, {"spacing_mm": "native"})["spacing_mm"], [.1]*3)

    def test_analytic_mass_and_partial_edge(self):
        g = geo.make_native([2, 1, 1], [1., 1., 1.], [.5]*3)
        spec = dg.describe(g, dict(spacing_mm=[1.5, 1., 1.]))
        rho = np.array([1., 2.]).reshape(2, 1, 1)
        self.assertEqual(spec["shape"], [2, 1, 1])
        self.assertEqual(spec["first_center_mm"], [.75, .5, .5])
        np.testing.assert_allclose(dg.masses(g, spec, rho).ravel(), [.002, .001], atol=1.e-15)
        spec = dg.describe(g, dict(spacing_mm=[.25, .4, .75]))
        m = dg.masses(g, spec, rho)
        self.assertAlmostEqual(m.sum(), .003)
        self.assertAlmostEqual(m[-1, -1, -1], .001*2*.25*.2*.25)

    def test_partial_ct_misalignment(self):
        g = self.g
        rng = np.random.default_rng(47719)
        rho = rng.uniform(.0012, 1.92, g["shape"])
        limits = [[-.288, .301], [-.45, .611], [-.581, .623]]
        spec = dg.describe(g, dict(spacing_mm=[.172, .21, .91], bounds_rel_mm=limits))
        self.assertFalse(spec["full"])
        result = dg.masses(g, spec, rho)
        # Independent direct sum of every rectangular solid intersection.
        ref = np.zeros_like(result)
        for index in np.ndindex(*spec["shape"]):
            for source in np.ndindex(*g["shape"]):
                lengths = []
                for i in range(3):
                    x = g["spacing_mm"][i]
                    p = spec["spacing_mm"][i]
                    a = g["bounds_rel_mm"][i][0] + x*source[i]
                    b = limits[i][0] + p*index[i]
                    lengths.append(max(0., min(a+x, b+p, limits[i][1]) - max(a, b)))
                ref[index] += .001 * math.prod(lengths) * rho[source]
        np.testing.assert_allclose(result, ref, atol=1.e-16, rtol=1.e-12)

    def test_middle_slab_and_unscored(self):
        g = geo.make_native([4, 3, 2], [1.]*3, [0.]*3)
        limits = [[-1.5, 1], [-1.5, 1.5], [-1, 1]]
        spec = dg.describe(g, dict(spacing_mm=[.5, 1, 2], bounds_rel_mm=limits))
        mask = np.zeros(g["shape"], dtype=bool)
        self.assertEqual(dg.coverage(g, spec, mask)["state"], "empty")
        for i, (fraction, state) in enumerate(((.5, "partial"), (1, "full"), (1, "full"), (0, "unscored"))):
            mask.fill(False)
            mask[i] = True
            self.assertEqual(dg.coverage(g, spec, mask), dict(fraction=fraction, state=state))

    def test_preview_checks_identity_and_coverage(self):
        import server
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            case = root / "ctdemo"
            case.mkdir()
            g = self.g
            target = np.ones(g["shape"], dtype=bool)
            path = case / "gtv.bits"
            np.packbits(target.ravel(), bitorder="little").tofile(path)
            st.write(case / "case.json", dict(geometry=g, hashes={"gtv.bits": st.sha(path)}))
            entry = {"digest": st.sha(case / "case.json")}
            app = SimpleNamespace(cases=root, case=lambda _:entry)
            bounds = [b.copy() for b in g["bounds_rel_mm"]]
            bounds[0][0] = 0.
            request = dict(case_id=case.name, engine="pair",
                           dose_grid=dict(spacing_mm="native", bounds_rel_mm=bounds))
            result = server.change(app, "grid-preview", request)
            self.assertTrue(result["ok"])
            self.assertAlmostEqual(result["coverage"]["fraction"], .5)
            self.assertEqual(result["resources"]["cells"], 4*5*4)
            for update in (dict(case_id="../ctdemo"), dict(engine=None), dict(other=1)):
                with self.assertRaises(ValueError):
                    server.change(app, "grid-preview", dict(request, **update))
            path.write_bytes(bytes(path.stat().st_size))
            with self.assertRaisesRegex(ValueError, "靶区掩膜"):
                server.change(app, "grid-preview", request)

    def test_local_energy_ledger_zero_and_unscored(self):
        import display
        g = geo.make_native([4, 2, 2], [1., 1., 1.], [.5]*3)
        request = dict(spacing_mm=[1.5, 1., 1.], bounds_rel_mm=[[-1., 1.], [-1., 1.], [-1., 1.]])
        spec = dg.describe(g, request)
        density = np.ones(g["shape"])
        density[2] = 2.
        for state, region, expected in (("unscored", slice(0, 1), None),
                                        ("partial", slice(0, 2), 0.),
                                        ("full", slice(2, 3), st.DOSE_FACTOR/1.e6)):
            target = np.zeros(g["shape"], dtype=bool)
            target[region] = True
            with self.subTest(state=state), tempfile.TemporaryDirectory() as temp:
                root = Path(temp)
                arm = root / "cpu"
                arm.mkdir()
                st.write(arm / "dose-grid.json", spec)
                (arm / "run.log").write_text("dose_grid_cells=8 deposited_MeV=8 unscored_MeV=1\n")
                energy = np.zeros(spec["shape"], dtype="<f8")
                energy[1] = 2.
                energy.tofile(arm / "dose-grid-energy.f64")
                def calculate(write):
                    return dg.evaluate(root, request, g, density, target,
                                       {"cpu": dict(total_mev=9., photons=10**6)}, write=write)
                result = calculate(True)
                self.assertEqual(result, calculate(False))
                self.assertEqual(result["coverage"]["state"], state)
                self.assertAlmostEqual(result["grams"], .012)
                observed = result["arms"]["cpu"]["target_mean"]
                if expected is not None:
                    self.assertAlmostEqual(observed, expected)
                else:
                    self.assertIsNone(observed)
                frames = display.independent_slices(root, dict(config=dict(engine="cpu"), independent_grid=result))
                self.assertEqual(frames["center"], [0, 1, 1])
                self.assertEqual(set(frames["planes"]), {"xy/cpu","xz/cpu","yz/cpu"})
                with self.assertRaises(FileExistsError):
                    calculate(True)
                energy[1] = 0.
                energy.tofile(arm / "dose-grid-energy.f64")
                with self.assertRaisesRegex(ValueError, "账目不一致"):
                    calculate(False)

    def test_resources_and_safety(self):
        for bad in (None, "0.1", [0]*3, [1, 2], [1, True, 1], [float("inf")]*3, [1.e-15]*3):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                dg.describe(self.g, dict(spacing_mm=bad))
        with self.assertRaises(ValueError):
            dg.describe(self.g, dict(spacing_mm=[1, 2, 3], bounds_rel_mm=[[-10, 10]]*3))
        with self.assertRaises(ValueError):
            dg.describe(geo.make_native([500, 500, 500], [1., 1., 1.], [0.]*3),
                        dict(spacing_mm=[.1]*3))
        for d in (.5, 1., 2.):
            s = dg.describe(self.g, dict(spacing_mm=[d]*3))
            self.assertTrue(s["full"])
            self.assertEqual(s["spacing_mm"], [d]*3)
        with self.assertRaises(ValueError):
            dg.masses(self.g, s, np.zeros(self.g["shape"]))


if __name__ == "__main__":
    unittest.main()
