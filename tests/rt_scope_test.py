"""Anonymous RT references. No scanner or machine files are required."""
from copy import deepcopy
import json
from pathlib import Path
import sys
import unittest

sys.path[:0] = [str(Path(__file__).resolve().parents[1]), str(Path(__file__).resolve().parent)]
import synthetic_hospital as sample
import rt_plan
import rt_scope as scope


class Scope(unittest.TestCase):
    def setUp(self):
        self.plan = sample.plan("RP")
        self.dose = sample.dose("RD")
        self.ref = self.dose.ReferencedRTPlanSequence[0]

    def describe(self):
        return scope.describe(self.dose, scope.index(self.plan, rt_plan.parse(self.plan)))

    def group(self, kind="FRACTION", beams=()):
        self.dose.DoseSummationType = kind
        g = sample.item(ReferencedFractionGroupNumber=1)
        if beams:
            g.ReferencedBeamSequence = [sample.item(ReferencedBeamNumber=n) for n in beams]
        self.ref.ReferencedFractionGroupSequence = [g]
        return g

    def test_full_and_session(self):
        self.assertTrue(self.describe()["verified"])
        self.assertEqual(self.describe()["medium"], "UNKNOWN")
        self.assertNotIn(str(self.plan.SOPInstanceUID), json.dumps(self.describe()))
        for kind, period in (("FRACTION", "course"), ("FRACTION_SESSION", "session"),
                             ("BEAM", "course"), ("BEAM_SESSION", "session")):
            self.group(kind, [3] if kind.startswith("BEAM") else [])
            result = self.describe()
            self.assertTrue(result["verified"])
            self.assertEqual(result["period"], period)
            g, = result["groups"]
            self.assertEqual(g["fractions"], 4)
            self.assertEqual(g["beams"], [3] if kind.startswith("BEAM") else [1, 3])

    def test_multiple_groups_and_wrong_beam(self):
        group = deepcopy(self.plan.FractionGroupSequence[0])
        group.FractionGroupNumber = 7
        group.NumberOfBeams = 1
        group.ReferencedBeamSequence = group.ReferencedBeamSequence[:1]
        self.plan.FractionGroupSequence.append(group)
        self.assertEqual([g["no"] for g in self.describe()["groups"]], [1, 7])
        current = self.group("BEAM", [1])
        current.ReferencedFractionGroupNumber = 7
        self.assertFalse(self.describe()["verified"])
        current.ReferencedBeamSequence[0].ReferencedBeamNumber = 3
        self.assertTrue(self.describe()["verified"])
        current.ReferencedFractionGroupNumber = 0
        self.assertFalse(self.describe()["verified"])

    def test_invalid_scope_never_matches(self):
        for name in ["FRACTION", "BEAM", "FRACTION_SESSION", "BEAM_SESSION", "CONTROL_POINT", "BRACHY"]:
            self.dose.DoseSummationType = name
            self.assertFalse(self.describe()["verified"])
        for beams in [[], [0], [1, 1], [1, 2]]:
            self.group("BEAM", beams)
            self.assertFalse(self.describe()["verified"])
        self.group("PLAN", [1])
        self.assertFalse(self.describe()["verified"])
        g = self.group("FRACTION")
        self.ref.ReferencedFractionGroupSequence = [g, deepcopy(g)]
        self.assertFalse(self.describe()["verified"])
        self.group()
        self.ref.ReferencedSOPInstanceUID = "1.2.3.4"
        self.assertFalse(self.describe()["verified"])

    def test_control_point_pairs(self):
        beam = self.group("CONTROL_POINT", [1]).ReferencedBeamSequence[0]
        self.assertFalse(self.describe()["verified"])
        for a, b, ok in [(0, 1, True), (1, 3, False), (0, 0, False), (2, 3, True),
                         (3, 4, False), (1, 0, False), (-1, 0, False)]:
            beam.ReferencedControlPointSequence = [sample.item(
                ReferencedStartControlPointIndex=a, ReferencedStopControlPointIndex=b)]
            data = self.describe()
            self.assertEqual(data["verified"], ok)
            if ok:
                self.assertEqual(data["groups"][0]["segments"], [[1, a, b]])
        self.dose.DoseSummationType = "BEAM"
        self.assertFalse(self.describe()["verified"])

    def test_dose_medium_separate_from_corrections(self):
        self.dose.TissueHeterogeneityCorrection = ["ROI_OVERRIDE", "WATER"]
        self.assertEqual(self.describe()["medium"], "UNKNOWN")
        self.assertEqual(self.describe()["corrections"], ["ROI_OVERRIDE", "WATER"])
        for vr, value, expected in (("CS", "DOSE_TO_MEDIUM", "DOSE_TO_MEDIUM"),
                                    ("UN", b"DOSE_TO_WATER ", "DOSE_TO_WATER"),
                                    ("UN", b"PRIVATE", "INVALID"), ("CS", "NEW", "INVALID")):
            self.dose.add_new(scope.MEDIUM, vr, value)
            self.assertEqual(self.describe()["medium"], expected)
        self.dose.TissueHeterogeneityCorrection = "NO_DATA"
        self.assertEqual(self.describe()["corrections"], ["INVALID"])

    def test_matching_period_plan_medium(self):
        self.dose.add_new(scope.MEDIUM, "CS", "DOSE_TO_MEDIUM")
        ref = self.describe()
        info = dict(reference=ref, scope="PLAN")
        kw = dict(medium="DOSE_TO_MEDIUM", expected=ref, same_plan=True)
        self.assertEqual(scope.match(info, **kw), "matched")
        self.assertEqual(scope.match(info, **dict(kw, same_plan=False)), "plan")
        self.assertEqual(scope.match(info, **dict(kw, medium="DOSE_TO_WATER")), "medium")
        self.assertEqual(scope.match(info, **dict(kw, expected=dict(ref, period="session"))), "delivery")
        self.assertEqual(scope.match({}, **kw), "unverified")
        self.plan.FractionGroupSequence[0].NumberOfFractionsPlanned = None
        ref = self.describe()
        self.assertEqual(scope.match(dict(info, reference=ref), **dict(kw, expected=ref)), "fractions")

    def test_water_only_links_same_selected_beam_and_period(self):
        plan = rt_plan.parse(self.plan)
        self.dose.add_new(scope.MEDIUM, "CS", "DOSE_TO_WATER")
        doses = [dict(reference=self.describe(), scope="PLAN", unit="GY")]
        self.group("BEAM_SESSION", [3])
        doses.extend(dict(reference=self.describe(), scope="BEAM_SESSION", unit=unit)
                     for unit in ("GY", "RELATIVE"))
        doses.append(dict(scope="BEAM_SESSION", unit="GY"))
        for beams, expected in [([3], ["delivery", "matched", "unit", "unverified"]),
                                ([1, 3], ["delivery", "delivery", "delivery", "unverified"]),
                                ([1], ["delivery", "delivery", "delivery", "unverified"])]:
            result = scope.water_preview(plan, dict(group=1, beams=[dict(no=i) for i in beams]), doses)
            self.assertEqual([r["state"] for r in result["doses"]], expected)
            self.assertFalse(result["same_geometry"] or result["absolute_comparison"])
            self.assertEqual(result["expected"]["groups"][0]["beams"], beams)

    def test_old_and_non_external_plans(self):
        self.assertFalse(scope.describe(self.dose, None)["verified"])
        self.plan.FractionGroupSequence[0].NumberOfBrachyApplicationSetups = 1
        self.assertFalse(self.describe()["verified"])


if __name__ == "__main__":
    unittest.main()
