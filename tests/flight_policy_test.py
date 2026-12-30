"""CPU-only checks of the synthetic photon study and its acceptance rules."""
from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from flight_bench import MODES, schedule
from flight_results import differences, material_interfaces, metrics, summarize, verify_schedule


class PhotonTrials(unittest.TestCase):
    plain="gamma_port_steps=25 gamma_port_choices=3 invalid=0\n"
    hit="ct_flight_cache=1 cache_hits=19 cache_refreshes=6\n"
    geometry=("ct_flight_test=walk_check bytes=100\n"
              "same_medium_steps=99 runs=20 interfaces=5 checked=99\n")
    delta="flight_mode=woodcock wood_real=10 wood_exit=7 wood_null=93\n"

    def test_count_both_sides_of_an_interface_once(self):
        labels=np.zeros((3,4,5),dtype="u1")
        self.assertFalse(material_interfaces(labels).any())
        labels[1,2,2]=1
        mask=material_interfaces(labels)
        self.assertEqual(mask.sum(),7)
        self.assertTrue(mask[1,2,2] and mask[1,1,2] and mask[2,2,2] and mask[1,2,1])

    def test_cached_reaction_counts(self):
        self.assertEqual(metrics(self.plain+self.hit,"reuse")["hits"],19)
        for bad in (self.hit*2,self.hit.replace("19","18"),self.hit.replace("=1 ","=2 "),
                    self.hit+"ct_flight_test=packed bytes=10\n"):
            with self.assertRaises(ValueError):metrics(self.plain+bad,"reuse")
        with self.assertRaises(ValueError):metrics(self.plain+self.hit,"baseline")
        with self.assertRaises(ValueError):metrics(self.plain+self.hit,"packed")

    def test_geometry_must_audit_every_crossing(self):
        base=self.plain+self.geometry
        self.assertEqual(metrics(base,"walk_check")["collapsed"],99)
        for bad in (base.replace("checked=99","checked=98"),base.replace("runs=20","runs=4"),
                    base.replace("interfaces=5","interfaces=0"),base+"walk_error=4 count=1\n",
                    base.replace("invalid=0","invalid=1"),base.replace("walk_check","walk")):
            with self.assertRaises(ValueError):metrics(bad,"walk_check")
        with self.assertRaises(ValueError):metrics(base,"baseline")

    def test_woodcock_requires_own_control(self):
        log=self.plain+self.delta
        self.assertEqual(metrics(log,"woodcock")["nulls"],93)
        for mode in ("major","major_check","baseline"):
            with self.assertRaises(ValueError):metrics(log,mode)
        for bad in (log.replace("null=93","null=0"),log.replace("exit=7","exit=17")):
            with self.assertRaises(ValueError):metrics(bad,"woodcock")

    def test_hybrid_audit_requires_both_paths(self):
        text=(self.plain.replace("choices=3","choices=15")+
              self.geometry.replace("walk_check","hybrid_check").replace("runs=20","runs=5")+
              self.delta.replace("woodcock","hybrid")+"hybrid_soft=8 soft_hits=4\n")
        self.assertEqual(metrics(text,"hybrid_check")["checked"],99)
        for token,bad in (("checked=99","checked=0"),("runs=5","runs=9"),
                          ("hybrid_soft=8","hybrid_soft=9"),("soft_hits=4","soft_hits=10"),
                          ("wood_exit=7","wood_exit=8"),("flight_mode=hybrid","flight_mode=woodcock")):
            with self.subTest(token=token),self.assertRaises(ValueError):
                metrics(text.replace(token,bad),"hybrid_check")

    def test_same_binary_ordered_trials(self):
        receipts=[]
        for kind,seed,modes in schedule():
            for i,mode in enumerate(modes,1):
                self.assertIn(mode,MODES)
                if kind=="time": self.assertFalse(mode.endswith("_check") or mode=="verify")
                receipts.append(dict(kind=kind,seed=seed,mode=mode,order=i,binary="same"))
        self.assertEqual(len(receipts),41)
        verify_schedule(receipts)
        with self.assertRaises(ValueError):verify_schedule(receipts[:-1])
        with self.assertRaises(ValueError):verify_schedule(receipts[::-1])
        receipts[-1]["binary"]="other"
        with self.assertRaises(ValueError):verify_schedule(receipts)

    def test_paired_region_difference(self):
        def row(seed,t,dose):
            return dict(seed=seed,transport_s=t,wall_s=t+1,regions={"GTV":dose})
        s=summarize([(row(1,4,10),row(1,2,11)),(row(2,8,10),row(2,4,9))])
        self.assertEqual(s["transport_s"]["wins"],2)
        self.assertAlmostEqual(s["transport_s"]["paired_speedup"],2.)
        self.assertAlmostEqual(s["regional"]["GTV"]["mean_change_pct"],0.)
        self.assertAlmostEqual(s["regional"]["GTV"]["paired_se_pct"],10.)
        changes=differences([({"sites":{"core/5":9}},{"sites":{"core/5":7}}),
                             ({"sites":{"core/5":11}},{"sites":{"core/5":12}})],"sites")
        self.assertEqual(changes["core/5"]["per_seed_change_pct"],[-20.,10.])
        self.assertEqual(changes["core/5"]["mean_change_pct"],-5.)


if __name__=="__main__":
    unittest.main()
