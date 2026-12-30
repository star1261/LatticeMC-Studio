"""Fault injection for the physical transport / independent block contract."""
from copy import deepcopy
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
sys.path.insert(0,str(Path(__file__).resolve().parent))
import measure
from pool_results import tail


class PoolProof(unittest.TestCase):
    def setUp(self):
        self.log="""pool_width=2 blocks=2 slots=65536 history_rng=1 pool_steps=300
bulk_steps=300 generated=200 events=2 cut=0 errored=0
charge_path=4 slots=65536 steps=10 selected=60
mode=pipeline slots=65536 launches=10"""
        self.series=[dict(event="0",iterations="10",scored="10",generated="200",active="300",
                          cumulative_steps="300",cuts="0",failed="0")]
        self.control=[dict(launches="1",waits="1",starts="1",seeded_slots="65536",
                           planned="2",checkpoints_bytes="0")]
        self.owners=[dict(block=str(i),width="2",history="1",slots="65536",first=str(1+4*i),
                          last=str(8+2*i),primaries="100",children="20",born="20",
                          photons="120",electrons="28",positrons="2") for i in (0,1)]

    def test_complete(self):
        self.assertEqual(measure.check_pool(self.log,self.series,self.control,self.owners,200,2),2)

    def test_incomplete_or_changed(self):
        for change in (dict(children="19"),dict(primaries="50"),dict(born="21"),
                       dict(block="0"),dict(first="0"),dict(last="9"),dict(width="1"),
                       dict(history="0"),dict(positrons="3"),dict(electrons="-1"),
                       dict(slots="32768"),dict(photons="119",electrons="29")):
            modified=deepcopy(self.owners)
            modified[-1].update(change)
            with self.subTest(change=change),self.assertRaises(ValueError):
                measure.check_pool(self.log,self.series,self.control,modified,200,2)
        for data in (self.owners[:1],self.owners[::-1],self.owners+self.owners):
            with self.assertRaises(ValueError):
                measure.check_pool(self.log,self.series,self.control,data,200,2)
        for s,c in ((self.series,[]),([],self.control),([dict(self.series[0],failed="1")],self.control),
                    (self.series,[dict(self.control[0],starts="2")]),
                    ([dict(self.series[0],iterations="9")],self.control)):
            with self.assertRaises(ValueError):measure.check_pool(self.log,s,c,self.owners,200,2)
        for log in (self.log*2,self.log.replace("generated=200","generated=199"),
                    self.log.replace("cut=0","cut=1"),self.log.replace("steps=10","steps=8")):
            with self.assertRaises(ValueError):measure.check_pool(log,self.series,self.control,self.owners,200,2)

    def test_duration_not_iteration_fraction(self):
        samples=[dict(event="0",slots="8",active=str(a),step=str(i),ns=str(t),alive="0",queued="0")
                 for i,(a,t) in enumerate(((8,60),(4,30),(1,10)),1)]
        series=[dict(active="13",iterations="3")]
        result=tail(series,samples,8)
        self.assertEqual(result["under_half_fraction"],.1)
        self.assertEqual(result["below_full_fraction"],.4)
        self.assertAlmostEqual(result["slot_fill"],13/24)
        samples[-1]["alive"]="1"
        with self.assertRaises(ValueError):tail(series,samples,8)


if __name__=="__main__":
    unittest.main()
