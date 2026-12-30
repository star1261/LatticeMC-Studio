"""Synthetic regression checks for the offline local precision protocol."""
from __future__ import annotations

import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from lattice_analysis_test import PORTIONS, write_fixture
import lattice_analysis_archive as source
import lattice_precision as cli
import lattice_precision_input as inputs
import lattice_precision_stats as stats


def policy(**overrides):
    p = json.loads(cli.DEFAULT.read_bytes())
    p.update(draws=200,min_effective_segments=2,min_positive_segments=2,stride_segments=1)
    p.update(overrides)
    return p


def sample(gpu,cpu=None,parts=None):
    n = len(gpu)
    parts = parts or [1]*n
    arms = ["gpu"] if cpu is None else ["gpu","cpu"]
    meta = dict(schema=inputs.SCHEMA, case_digest=inputs.SYNTHETIC, arms=arms,
                sources={a:dict(photons=sum(parts)*10) for a in arms}, missing=[],
                parts=parts, adaptive=False, scale=1., photons_per_block=10, lines=[],
                regions=[dict(id="target:all",metric="target",grams=1.,role="target_union")])
    data = dict(weights=np.empty((0,8)),lookup=np.empty((0,8),dtype="i4"),mass=np.empty(0))
    for arm,values in zip(arms,(gpu,cpu)):
        data[arm+"_voxels"] = np.empty((n,0))
        data[arm+"_signals"] = (np.asarray(values,dtype=float)*parts)[:,None]
        data[arm+"_final"] = np.empty(0,dtype="f4")
    return meta,data


def evaluate(*args, preset=None, **kwargs):
    info,arrays = sample(*args,**kwargs)
    return stats.evaluate(info,arrays,preset or policy())


class PrecisionTest(unittest.TestCase):
    def test_protocol_protects_fixed_budget(self):
        stats.check_protocol(json.loads(cli.DEFAULT.read_bytes()))
        for fragment in ({"draws":0},{"unknown":7},{"stable_checks":True},
                         {"near_zero_dose":np.nan},{"stride_segments":0},{"study":"../x"}):
            with self.assertRaises(ValueError):
                stats.check_protocol(policy(**fragment))
        p = policy()
        p["regions"]["pvdr"]["precision_abs"] = 0.
        with self.assertRaises(ValueError):
            stats.check_protocol(p)

    def test_weighted_tail_and_effective_segments(self):
        r,h = evaluate([1,2,4,8],parts=[1,2,1,2])
        self.assertAlmostEqual(r["budget"]["checks"][-1]["effective"],3.6)
        self.assertEqual(h[0]["gpu"][0]["reason"],"too_few_segments")
        self.assertAlmostEqual(h[-1]["gpu"][0]["value"],25./6)
        r,h = evaluate([2,2,2,2,2],parts=[1,2,1,2,4])
        self.assertAlmostEqual(h[-1]["gpu"][0]["lo"],2.)
        self.assertAlmostEqual(h[-1]["gpu"][0]["hi"],2.)
        self.assertEqual(r["rows"][0]["arms"]["gpu"]["stability"]["confirmed"],5)

    def test_maximum_budget_no_tail_peeking(self):
        r,h = evaluate([1,1,1,1,9],preset=policy(max_photons=45))
        self.assertEqual(r["budget"]["used_segments"],4)
        self.assertTrue(r["budget"]["capped"])
        self.assertEqual(h[-1]["gpu"][0]["value"],1.)
        self.assertEqual(r["rows"][0]["arms"]["gpu"]["stability"]["confirmed_photons"],40)
        r,h = evaluate([1,1,1,1,9],preset=policy(max_segments=3))
        self.assertEqual(r["budget"]["used_segments"],3)
        self.assertEqual(r["rows"][0]["arms"]["gpu"]["stability"]["status"],"unstable")
        r,h = evaluate([1,1],preset=policy(max_photons=9))
        self.assertEqual(r["missing"][-1]["reason"],"no_complete_segment")
        self.assertFalse(h or r["rows"])

    def test_continuity_is_not_first_passing_look(self):
        checks = [dict(segments=n,photons=n*10) for n in range(2,9)]
        a = [dict(status="met", value=v, mode="pct", goal=1.) for v in [1,1,1,1,2,2,2]]
        b = [dict(status="met", value=1., mode="pct", goal=1.) for _ in checks]
        state = stats.stability(checks,[a,b],3)
        self.assertEqual((state["first_met"],state["start"],state["confirmed"]),(2,6,8))
        b[-2]["status"]="wide"
        self.assertEqual(stats.stability(checks,[a,b],3)["status"],"unstable")
        b[-1]["status"]="wide"
        self.assertEqual(stats.stability(checks,[a,b],3)["status"],"wide")

    def test_paired_agreement_can_be_tight_when_individual_arms_are_noisy(self):
        ref = np.array([1.,2.,5.,9.,2.,3.])
        with patch.object(stats,"compare",wraps=stats.compare) as comparison:
            r,_ = evaluate(ref*1.005,ref)
            self.assertEqual(comparison.call_count,1)
        item = r["rows"][0]
        self.assertEqual(item["joint"]["status"],"wide")
        self.assertEqual(item["agreement"]["status"],"within")
        self.assertAlmostEqual(item["agreement"]["lo"],.5)
        r,_ = evaluate(ref*1.10,ref)
        self.assertEqual(r["rows"][0]["agreement"]["status"],"beyond")
        r,_ = evaluate(ref[::-1],ref)
        self.assertEqual(r["rows"][0]["agreement"]["status"],"inconclusive")

    def test_absolute_error_near_zero(self):
        r,_ = evaluate([1.05e-6]*6,[1e-6]*6)
        item = r["rows"][0]
        self.assertEqual(item["arms"]["gpu"]["endpoint"]["mode"],"abs")
        self.assertEqual(item["agreement"]["mode"],"abs")
        self.assertAlmostEqual(item["agreement"]["value"],5.e-8,places=15)
        self.assertEqual(item["agreement"]["status"],"within")
        r,_ = evaluate([2.e-6]*6,[1e-6]*6)
        self.assertEqual(r["rows"][0]["agreement"]["status"],"beyond")

    def test_single_sparse_and_adaptive_are_not_classified(self):
        r,h = evaluate([1])
        self.assertEqual(h[-1]["gpu"][0]["reason"],"too_few_segments")
        r,h = evaluate([0,0,0,0,1],[2]*5)
        self.assertEqual(r["rows"][0]["agreement"]["status"],"insufficient")
        self.assertEqual(h[-1]["gpu"][0]["reason"],"sparse")
        info,d = sample([1]*5,[1]*5)
        info["adaptive"] = True
        with patch.object(stats.Fields,"sample",side_effect=AssertionError):
            r,h = stats.evaluate(info,d,policy())
        self.assertEqual(h[-1]["gpu"][0]["reason"],"adaptive")
        self.assertNotIn("lo",h[-1]["gpu"][0])
        self.assertEqual(r["rows"][0]["joint"]["status"],"insufficient")

    def test_interfaces_one_cell_deep_no_diagonals_and_no_duplicates(self):
        labels = np.array([[[0],[1]],[[1],[2]]],dtype="u1")
        faces = inputs.interfaces(labels)
        self.assertEqual(set(faces),{(0,1),(1,0),(1,2),(2,1)})
        self.assertEqual(faces[0,1].tolist(),[0])
        self.assertEqual(faces[1,0].tolist(),[1,2])
        self.assertEqual(faces[2,1].tolist(),[3])
        self.assertFalse(inputs.interfaces(np.ones_like(labels)))

    def test_organ_region_uses_anonymous_numeric_owner(self):
        row = inputs._region(dict(role="OAR",owner=8,label="private-name",grams=3.,coverage=1.))
        self.assertEqual((row["id"],row["metric"]),("organ:8","organ"))
        self.assertNotIn("private-name",str(row))
        info,d = sample([1]*5,[1.01]*5)
        info["regions"] = [row]
        report,h = stats.evaluate(info,d,policy())
        self.assertEqual(report["rows"][0]["agreement"]["limit"],3.)


class HistoriesTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.path = Path(scratch.name)

    def fixture(self,name="a",**kwargs):
        return write_fixture(self.path/name,**kwargs)

    def test_real_valley_and_interface_signals(self):
        gpu,cpu = self.fixture(),self.fixture("b",arm="cpu")
        labels = np.array([0,0,0,1,1,1,1,2,2,1,1],dtype="u1").reshape(11,1,1)
        with patch.object(source,"STREAM_VALUES",2):
            info,d = inputs.reduce_archives([source.Archive(gpu),source.Archive(cpu)],labels)
        self.assertNotIn("private-CT",str(info))
        report,h = stats.evaluate(info,d,policy())
        rows = {x["id"]:x for x in report["rows"]}
        def end(key):
            return rows[key]["arms"]["gpu"]["endpoint"]
        self.assertAlmostEqual(end("interface:1>2")["value"],4.5)
        self.assertAlmostEqual(end("interface:2>1")["value"],4.)
        self.assertEqual(end("line:1-2:valley")["position_mm"],6.)
        self.assertEqual(end("line:1-2:valley")["value"],1.)
        self.assertEqual(end("line:1-2:pvdr")["value"],11.)
        self.assertEqual(end("line:1-2:pvdr")["error"],0.)
        self.assertAlmostEqual(end("midpoint:site:1-2")["value"],3.)
        self.assertEqual(rows["line:1-2:peak"]["agreement"]["status"],"within")

    def test_reselect_redetects_a_moving_valley(self):
        info,d = inputs.reduce_archives([source.Archive(self.fixture())])
        # The two independent segments have opposite troughs at 5 and 6 mm.
        raw = d["gpu_voxels"]
        raw[:,[5,6]] = np.array([[2.,1.],[1.,2.]])*2/info["scale"]
        d["gpu_final"][[5,6]] = 1.5
        report,h = stats.evaluate(info,d,policy())
        valley = next(r for r in report["rows"] if r["metric"]=="valley")["arms"]["gpu"]["endpoint"]
        self.assertEqual(valley["value"],1.5)
        self.assertEqual(valley["lo"],1.)
        self.assertEqual(valley["hi"],1.5)
        self.assertEqual(valley["position_mm"],5.)

    def test_near_zero_valley_excludes_ratios(self):
        curve = PORTIONS.copy()
        curve[6]=1.e-6
        info,d = inputs.reduce_archives([source.Archive(self.fixture(curve=curve))])
        report,_ = stats.evaluate(info,d,policy())
        ratio = next(r for r in report["rows"] if r["metric"]=="pvdr")["arms"]["gpu"]["endpoint"]
        self.assertEqual(ratio["reason"],"unstable_denominator")
        self.assertNotIn("lo",ratio)

    def test_partial_coverage_and_missing_voxels(self):
        job = self.fixture(storage="standard",missing=True,partial=True)
        info,d = inputs.reduce_archives([source.Archive(job)])
        reasons = {x["reason"] for x in info["missing"]}
        self.assertTrue({"missing_voxels","incomplete_region","no_organ_masks"} <= reasons)
        self.assertFalse(info["lines"])
        r,_ = stats.evaluate(info,d,policy())
        self.assertTrue(all(x["role"]!="line" for x in r["rows"]))
        job = self.fixture("b",storage="compact")
        info,d = inputs.reduce_archives([source.Archive(job)])
        self.assertIn("no_blocks",{x["reason"] for x in info["missing"]})

    def test_input_allowlist_match_and_no_overwrite(self):
        job = self.fixture()
        (self.path/"case.json").write_bytes(b"{}")
        with self.assertRaisesRegex(ValueError,"合成体模"):
            inputs.extract(job,self.path)
        with self.assertRaisesRegex(ValueError,"配对"):
            inputs.reduce_archives([source.Archive(job),
                                    source.Archive(self.fixture("b",arm="cpu",source_offset=3))])
        with self.assertRaises(ValueError):
            cli._destination(job/"nested",[job])
        with self.assertRaises(ValueError):
            cli._destination(job,[])

    def test_replay_receipt_and_corruption(self):
        info,d = inputs.reduce_archives([source.Archive(self.fixture())])
        path,out = self.path/"reduced",self.path/"results"
        with self.assertRaises(ValueError):
            inputs.save(path,info,d)
        with patch.object(inputs,"SYNTHETIC",info["case_digest"]):
            inputs.save(path,info,d)
            custom = self.path/"short.json"
            custom.write_bytes(inputs.encode(policy()))
            cli.review(path,out,custom)
            self.assertIn("重现",cli.verify(path,out,custom))
            with self.assertRaisesRegex(ValueError,"预设"):
                cli.verify(path,out)
            with self.assertRaisesRegex(ValueError,"新目录"):
                cli.review(path,out,custom)
            (out/"report.json").write_bytes(b"{}")
            with self.assertRaisesRegex(ValueError,"改变"):
                cli.verify(path,out,custom)
            with (path/"samples.npz").open("ab") as f:
                f.write(b"x")
            with self.assertRaisesRegex(ValueError,"摘要"):
                inputs.load(path)


if __name__ == "__main__":
    unittest.main()
