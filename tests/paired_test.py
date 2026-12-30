"""Small deterministic controls. These tests use no imaging data or GPU."""
import math
from pathlib import Path
import statistics
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import paired as p
import settings as st


class Variability(unittest.TestCase):
    def test_absolute(self):
        r = p.summary({"cpu": [1, 3], "gpu": [2, 2]}, True)
        self.assertEqual(r["difference"]["pct"], 0.)
        self.assertAlmostEqual(r["difference"]["se"], 1.)
        self.assertAlmostEqual(r["difference"]["pct_se"], 50.)
        self.assertEqual(r["gpu"]["rse"], 0.)
        self.assertAlmostEqual(r["cpu"]["rse"], .5)

    def test_covariance(self):
        # Perfectly correlated, ratio of two, difference retains uncertainty.
        r = p.summary({"cpu": [1, 4, 7], "gpu": [2, 8, 14]}, True)
        self.assertAlmostEqual(r["difference"]["se"], math.sqrt(3))
        self.assertAlmostEqual(r["difference"]["pct"], 100.)
        self.assertEqual(r["difference"]["pct_se"], 0.)
        self.assertGreater(r["cpu"]["rse"], .1)
        self.assertAlmostEqual(r["cpu"]["rse"], r["gpu"]["rse"])

    def test_ratio(self):
        # The mean of the ratios would equal 3. The ratio of means equals 2.
        stat, _ = p.estimate([5, 3], [1, 3])
        self.assertEqual(stat["mean"], 2.)
        self.assertAlmostEqual(stat["se"], 1.5)
        self.assertAlmostEqual(stat["rse"], .75)
        stat, _ = p.estimate([2, 4, 6], [3, 6, 9])
        self.assertEqual(stat["se"], 0.)

    def test_ratio_of_ratios(self):
        # Independently approximate the influence via derivative wrt mass of
        # each paired observation in the empirical distribution.
        c = np.array([4., 5., 9., 13.])
        d = np.array([2., 1., 4., 3.])
        g = np.array([5., 6., 7., 13.])
        f = np.array([1., 4., 2., 4.])
        r = p.summary({"cpu": c, "gpu": g}, True, {"cpu": d, "gpu": f})
        def ratio(w):
            return 100 * ((w@g)*(w@d)/((w@c)*(w@f))-1.)
        w = np.ones(4)/4
        eps = 1.e-6
        grad = [(ratio(w+eps*x)-ratio(w-eps*x))/(2*eps) for x in np.eye(4)-w]
        self.assertAlmostEqual(r["difference"]["pct_se"], statistics.stdev(grad)/2, places=7)
        self.assertAlmostEqual(r["difference"]["pct"], ratio(w))

    def test_undefined_and_unmatched(self):
        r = p.summary({"cpu": [0, 0], "gpu": [1, 2]}, True)
        self.assertIsNone(r["cpu"]["rse"])
        self.assertIsNone(r["difference"]["pct_se"])
        self.assertIsNone(r["difference"]["pct"])
        self.assertAlmostEqual(r["difference"]["se"], .5)
        self.assertIsNone(p.summary({"gpu":[1, 2]}, False)["difference"])
        s = p.summary({"cpu":[1, 2], "gpu":[4, 3, 2]}, False)
        self.assertIsNone(s["difference"]["se"])
        self.assertIsNone(s["difference"]["pct_se"])
        self.assertEqual(s["difference"]["pct"], 100.)
        with self.assertRaises(ValueError):
            p.summary({"cpu":[1, 2], "gpu":[4, 3, 2]}, True)
        s = p.summary({"cpu":[1, 2], "gpu":[4, 3]}, True, {"cpu":[0, 0], "gpu":[0, 2]})
        self.assertIsNone(s["difference"])
        self.assertIsNone(s["cpu"]["mean"])

    def test_invalid(self):
        for x in [[1., -2.], [1.], [1., math.nan], [1., math.inf], [[1.], [2.]]]:
            with self.assertRaises(ValueError):
                p.estimate(x)
        with self.assertRaises(ValueError):
            p.estimate([1.,2.], [2.,3.,4.])

    def test_mass_and_scale(self):
        items = [dict(grams=mass, kind=k) for k,mass in [(0,1.),(0,3.),(1,2.),(2,1.),(3,2.)]]
        m = np.array([[2.,2.,3.,1.,1.],[5.,3.,1.,3.,3.]])
        entry = dict(packets=100,blocks=2,photons=2000,gtv=dict(grams=4.,blocks_mev=[4.,4.]))
        r, local = p.summarize({"cpu":entry,"gpu":entry},items,{"cpu":m,"gpu":m.copy()},100)
        self.assertAlmostEqual(r["gtv"]["cpu"]["mean"], st.DOSE_FACTOR * 1.e-6)
        self.assertAlmostEqual(r["regions"][0]["gpu"]["mean"], st.DOSE_FACTOR * 1.5e-6)
        self.assertAlmostEqual(r["core_mid_ratio"]["gpu"]["mean"], 1.5)
        self.assertTrue(r["paired"])
        self.assertTrue(all(x["pct_se"] == 0. for x in local))


class OrderedPackets(unittest.TestCase):
    def write_packets(self, folder, vals):
        folder.mkdir(exist_ok=True)
        value = 14695981039346656037
        lines = ["packet,source_hash"]
        for i, h in enumerate(vals, 1):
            lines.append(f"{i},{h}")
            value = ((value ^ h)*1099511628211) % 2**64
        (folder/"packet-hashes.csv").write_text("\n".join(lines)+"\n", encoding="ascii")
        return dict(source_hash=str(value),packets=len(vals),blocks=len(vals)//50,met=None)

    def test_prefix_and_order(self):
        with tempfile.TemporaryDirectory() as temp:
            q = Path(temp)
            a = self.write_packets(q/"cpu", range(1,101))
            b = self.write_packets(q/"gpu", range(1,151))
            self.assertEqual(p.verify_sources(q,dict(cpu=a,gpu=b)),100)
            b = self.write_packets(q/"gpu", range(100,0,-1))
            with self.assertRaises(ValueError):
                p.verify_sources(q,dict(cpu=a,gpu=b))
            with self.assertRaises(ValueError):
                p.read_packets(q/"gpu", a)
            b = self.write_packets(q/"gpu", [0]+list(range(2,101)))
            with self.assertRaises(ValueError):
                p.read_packets(q/"gpu", b)
            lines = (q/"cpu"/"packet-hashes.csv").read_text(encoding="ascii")
            (q/"cpu"/"packet-hashes.csv").write_text(lines.replace("10,10\n","9,10\n"),encoding="ascii")
            with self.assertRaises(ValueError):
                p.read_packets(q/"cpu", a)

    def test_checkpoint(self):
        with tempfile.TemporaryDirectory() as temp:
            q = Path(temp)
            a = self.write_packets(q/"cpu",range(1,601))
            a["met"] = False
            f = q/"cpu"/"precision.csv"
            f.write_text("blocks,source_hash\n12,1\n",encoding="ascii")
            with self.assertRaises(ValueError):
                p.read_packets(q/"cpu", a)
            f.write_text("blocks,source_hash\n12,"+a["source_hash"]+"\n", encoding="ascii")
            self.assertEqual(p.read_packets(q/"cpu", a),list(range(1,601)))


if __name__ == "__main__":
    unittest.main()
