"""Cross-check normalization and history lineage independently of GUI display units."""
from copy import deepcopy
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import beam_model, research_trace as trace, settings as st


class TraceTests(unittest.TestCase):
    def test_short_tail_and_adaptive_prefix(self):
        cfg=dict(st.BASE,packets=350,scoring={"segment_packets":100,"grid":{"spacing_mm":"native"}},
                 seed=999999999,spectrum="mono")
        result=trace.lattice(cfg,dict(packets=350,photons=350*9744,segments=3))
        h=result["history"]
        self.assertEqual(h["packets_per_segment_rle"],[[100,2],[150,1]])
        self.assertEqual(h["range_per_engine"],[0,350*9744])
        self.assertEqual(result["spectrum"],dict(mono_keV=6000))
        self.assertEqual(result["per_engine"],dict(incident=350*9744,transmitted=None,normalizer=350*9744))
        self.assertIsNone(result["monitor_units"])
        self.assertIsNone(result["component"])
        for i in range(3):
            self.assertEqual(1+(h["first_seed"]-1+h["stride"]*i)%h["seed_modulus"],
                             st.segment_config(cfg,i)["seed"])
        with self.assertRaises(ValueError):trace.history(cfg,250)
        with self.assertRaises(ValueError):
            trace.lattice(cfg,dict(packets=350,photons=350*9744+1,segments=3))
        cfg.update(packets=4100,adaptive=True)
        self.assertEqual(trace.history(cfg,1300)["packets_per_segment_rle"],[[100,13]])

    def test_physical_fluence_is_not_variance_weight(self):
        beam=dict(beam_model.default(),mode="vectors",fluence="custom",directions=[[1,0,0,1],[0,1,0,3]])
        plan=dict(spheres=[dict(weight=i+1) for i in range(7)],beam=beam)
        cfg=dict(st.BASE,scoring={},plan=plan,plan_sha256=trace.digest(plan))
        status=dict(packets=200,photons=9744*200,segments=2)
        r=trace.lattice(cfg,status)
        self.assertEqual(r["physical_fluence"]["balls"],list(range(1,8)))
        self.assertEqual(r["physical_fluence"]["beams"],[1,3])
        self.assertEqual(r["sampling"]["primary_weight"],1)
        beam.update(mode="sweep",directions=[],arcs=[["XZ",0,120,0,0,1]],angular_weights=[[1,0,3]])
        cfg["plan_sha256"]=trace.digest(plan)
        swept=trace.lattice(cfg,status)
        self.assertNotEqual(swept["source_sha256"],r["source_sha256"])
        self.assertEqual(swept["physical_fluence"]["beams"],
                         [dict(arc=0,sector=0,relative=1),dict(arc=0,sector=2,relative=3)])

    def test_water_has_no_invented_incident_denominator(self):
        cfg=dict(photons=10,seed=13,spectrum="6mv",rays_sha256="a"*64)
        d=dict(mu=4,mu_mm2=8,segments=[
            dict(beam=1,cp=0,mu=4,area_mm2=2.,mu_mm2=8.),
            dict(beam=1,cp=1,mu=0,area_mm2=0.,mu_mm2=0.)])
        value=trace.water(cfg,d,[10,0])
        self.assertEqual(value["per_engine"],dict(incident=None,transmitted=10,normalizer=10))
        self.assertEqual(value["quantity"],"deposited-energy-in-water")
        self.assertIsNone(value["absolute_gy_per_mu"])
        for bad in ([10,1],[10],[9,1],[-1,11],[True,9]):
            with self.assertRaises(ValueError):trace.water(cfg,d,bad)
        for k,v in (("mu",2.),("area_mm2",3.),("mu_mm2",7.),("cp",1)):
            changed=deepcopy(d)
            changed["segments"][0][k]=v
            with self.assertRaises(ValueError):trace.water(cfg,changed,[10,0])

if __name__=="__main__":unittest.main()
