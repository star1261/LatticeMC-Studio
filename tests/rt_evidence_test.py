"""Deterministic research fixtures only. No reading or fitting of hospital data."""
import copy
import tempfile
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import rt_evidence as evidence


class Evidence(unittest.TestCase):
    def setUp(self):
        self.data = evidence.example()

    def select(self, metric="gy_mu", subset="independent", stage="open"):
        return next(row for row in self.data["samples"] if
                    row["metric"] == metric and row["stage"] == stage and row["subset"] == subset)

    def evaluate(self):
        return evidence.evaluate(self.data)

    def test_model_id_is_local_stable_and_specific(self):
        model = self.data["model"]
        expected = self.evaluate()["model_sha256"]
        model["nominal_mv"] = float(model["nominal_mv"])
        model["geometry"]["leaf_edges_mm"][2] = -0.0
        self.assertEqual(self.evaluate()["model_sha256"], expected)
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)/"sealed.json"
            for obj in (model, self.data):
                raw = json.dumps(obj).encode("utf-8-sig")
                p.write_bytes(raw)
                self.assertEqual(evidence.model_id(p), expected)
                self.assertEqual(p.read_bytes(), raw)
        model["geometry"]["leaf_tip_radius_mm"] += .01
        self.assertNotEqual(evidence.check_model(model), expected)
        self.assertRaises(ValueError, self.evaluate)

    def test_malformed_text_and_reused_scalar(self):
        for raw in ("\ud800", '{"a":2,"a":1}', "x"*800001, "{}"):
            with self.assertRaises(ValueError):
                evidence.request(dict(action="review", contents=raw))
        copy_row = copy.deepcopy(self.select(subset="fit"))
        copy_row["uncertainty"] = .000001
        self.data["samples"].append(copy_row)
        with self.assertRaisesRegex(ValueError, "参考点测量"):
            self.evaluate()

    def test_no_patient_override(self):
        before = copy.deepcopy(self.data)
        result = self.evaluate()
        self.assertEqual(before, self.data)
        self.assertIn("synthetic", result["barriers"])
        self.assertEqual([row["state"] for row in result["stages"]][:4],
                         ["consistent", "consistent", "failed", "missing"])
        failed = result["stages"][2]["failures"]
        self.assertEqual(len(failed), 1)
        self.assertEqual(result["results"][failed[0]]["metric"], "slit")
        self.assertFalse(result["absolute_patient_dose"])
        self.assertFalse(result["machine_enabled"])
        self.assertFalse(result["independent_validation"])
        self.data["origin"] = "measurement"
        for r in self.data["samples"]:
            r["origin"] = "measurement"
        with self.assertRaises(ValueError):
            self.evaluate()

    def test_fit_is_immutable_to_holdout(self):
        original = self.evaluate()["reference"]
        self.assertAlmostEqual(original["photons_per_mu"]/1.e11, 1.)
        self.select(subset="holdout")["measurement"]["y"] = [.04]
        later = self.evaluate()
        self.assertEqual(original, later["reference"])
        self.assertEqual(later["stages"][0]["state"], "failed")
        self.assertEqual(later["stages"][1]["state"], "waiting")
        self.data["samples"].remove(self.select(subset="fit"))
        missing = self.evaluate()
        self.assertIsNone(missing["reference"]["photons_per_mu"])
        self.assertIn("no_reference", {row["state"] for row in missing["results"]})

    def test_disjoint_identifiers_and_raw_profiles(self):
        for f in ["cohort", "measurement_sha256", "prediction_sha256", "measurement"]:
            self.setUp()
            self.select("cross")[f] = self.select("cross", "fit")[f]
            with self.assertRaises(ValueError, msg=f):
                self.evaluate()
        self.setUp()
        self.data["samples"].append(copy.deepcopy(self.data["samples"][0]))
        with self.assertRaises(ValueError):
            self.evaluate()

    def test_reject_free_text_unknown_origin_units_and_unsafe_data(self):
        for field, invalid in [("origin", "RTDOSE"), ("model_sha256", "e"*64),
                               ("prediction_unit", "Gy/transmitted"), ("unit", "cGy/MU"),
                               ("uncertainty", -1), ("measurement_sha256", "/tmp/dose"),
                               ("depth_mm", 30), ("field_mm", [40, 100]), ("cohort", "named")]:
            self.setUp()
            self.select()[field] = invalid
            with self.assertRaises(ValueError, msg=field):
                self.evaluate()
        self.setUp()
        self.select("cross")["prediction"]["y"][0] = float("nan")
        with self.assertRaises(ValueError):
            self.evaluate()
        self.assertRaises(ValueError, evidence.request, dict(action="review", path="C:/plan.json"))
        self.assertRaises(ValueError, evidence.request, dict(action="review", contents='{"a":0,"a":1}'))
        self.assertRaises(ValueError, evidence.request, dict(action="start"))
        self.assertRaises(ValueError, evidence.request, dict(action="review", contents='{"a":NaN}'))

    def test_phase_space_has_one_owner_per_component(self):
        m = self.data["model"]
        m["source"].update(kind="phase_space", plane_mm=650, spot_sigma_mm=None, counted="transmitted")
        with self.assertRaises(ValueError):
            evidence.check_model(m)
        m["components"].update(jaws="in_source", mlc="in_source")
        self.assertEqual(len(evidence.check_model(m)), 64)
        with self.assertRaises(ValueError):
            self.evaluate()  # old predictions are no longer bound to this source
        for field, value in [("counted", "incident"), ("plane_mm", 450), ("spot_sigma_mm", 1)]:
            new = copy.deepcopy(m)
            new["source"][field] = value
            with self.assertRaises(ValueError, msg=field):
                evidence.check_model(new)
        m["mode"] = "fff"
        self.assertRaises(ValueError, evidence.check_model, m)
        m["components"]["filter"] = "absent"
        self.assertTrue(evidence.check_model(m))
        m["geometry"]["leaf_edges_mm"] = [0, 1, 1]
        self.assertRaises(ValueError, evidence.check_model, m)

    def test_no_extrapolation_and_unresolved_measurements(self):
        row = self.select("cross")
        row["prediction"] = dict(x=[-45, 45], y=[75., 75.])
        r = self.evaluate()["results"][self.data["samples"].index(row)]
        self.assertEqual((r["covered"], r["state"]), (3, "incomplete"))
        row["prediction"] = dict(x=[65, 75], y=[1., 1.])
        r = self.evaluate()["results"][self.data["samples"].index(row)]
        self.assertEqual((r["covered"], r["state"], r["errors"]), (0, "incomplete", None))
        row["prediction"] = copy.deepcopy(row["measurement"])
        row["uncertainty"] = 3.
        r = self.evaluate()["results"][self.data["samples"].index(row)]
        self.assertEqual(r["state"], "uncertain")
        self.select("output", stage="small")["detector_correction_sha256"] = None
        self.assertRaises(ValueError, self.evaluate)

    def test_external_curve_only_and_period_separation(self):
        response = evidence.request(dict(action="review", contents=json.dumps(self.data)))
        self.assertEqual(response["review"], self.evaluate())
        self.assertNotIn("bundle", response)
        self.assertTrue(all(len(t) == 3 for item in response["review"]["stages"] for t in item["missing"]))
        stages = response["review"]["stages"]
        self.assertEqual({row[-1] for row in stages[-1]["missing"]}, {"session", "course"})
        row = self.select("slit", stage="dynamic")
        row["prediction"]["x"] = [1., 2., 5.]
        self.assertRaises(ValueError, self.evaluate)


if __name__ == "__main__":
    unittest.main()
