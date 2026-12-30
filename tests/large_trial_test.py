"""Synthetic-only controls, evidence requirements and paired statistics."""
import os
from pathlib import Path
import sys
from types import ModuleType
import unittest
from unittest.mock import patch

import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
sys.path.insert(0,str(Path(__file__).resolve().parent))
from large_compare import paired,primary_checks
import settings as st
import workbench
import measure
if os.name=="nt":
    with patch.dict(sys.modules,{"fcntl":ModuleType("fcntl")}):
        import transport
else:
    import transport


class LargeTests(unittest.TestCase):
    def test_desktop_ct_routing_and_isolation(self):
        job=dict(st.BASE,phantom="case",case_id="ctexample",packets=350,save_grid=True,
                 scoring=dict(grid=dict(spacing_mm="native"),storage="standard"))
        self.assertEqual(st.segment_plan(job),[100,100,150])
        for flight,mode,path in (("standard","fast","packed"),("walk","fast-walk","walk"),
                                 ("woodcock","fast-major","major"),("hybrid","fast-hybrid","hybrid"),
                                 ("grouped","fast-grouped","hybrid")):
            for n in (100,150,200,350,48600):
                cfg=dict(job,flight=flight,packets=n)
                driver=workbench.desktop_driver(cfg)
                self.assertEqual(driver.ct_session.driver_mode,"--session-"+mode)
                segment=st.segment_config(cfg,0)
                flags=transport.native_settings(segment,"gpu",pool_trial=mode,capacity=max(st.segment_plan(cfg)))
                self.assertNotIn("LAB_CT_LARGE",flags)
                self.assertEqual(flags["LAB_CT_ACCEL"],mode)
                self.assertEqual(flags["LAB_CT_FLIGHT_TEST"],path)
                self.assertEqual(flags["LAB_SLOTS"],"131072" if n in (150,350) else "98304")
                self.assertEqual(flags["LAB_CHARGE_PATH"],"6")
                self.assertEqual(flags["LAB_CT_POOL"],flags["LAB_CT_HISTORY"])
                self.assertEqual(flags["LAB_CT_HISTORY"],"1")
                self.assertEqual(flags["LAB_CT_QUEUE"],"separate")
                self.assertEqual("LAB_CT_FLIGHT_CACHE" in flags,path=="packed")
                self.assertEqual(flags["LAB_WOODCOCK"],"1" if path in ("major","hybrid") else "0")
                with self.assertRaises(transport.Problem):
                    transport.native_settings(segment,"gpu",pool_trial="fast" if mode!="fast" else "fast-major")
        for cfg in (st.BASE,dict(job,engine="pair"),dict(job,engine="cpu"),
                    dict(job,adaptive=True,packets=700),dict(job,scoring=dict(job["scoring"],segment_packets=200))):
            self.assertIs(workbench.desktop_driver(cfg),workbench.launch)
        with patch.dict(os.environ,LAB_CT_ACCEL="fast",LAB_CT_LARGE="combined"):
            self.assertNotIn("LAB_CT_ACCEL",transport.clean_environment())
            self.assertNotIn("LAB_CT_ACCEL",transport.native_settings(st.segment_config(job,0),"gpu"))

    def test_combinations(self):
        cfg=dict(st.BASE,points=[[0,0,0]]*33,packets=100,case_id="ctsynthetic",phantom="case",
                 scoring_grid=dict(spacing_mm="native"),save_grid=True)
        for mode,path in st.LARGE_TRIALS.items():
            config=dict(cfg,flight="woodcock") if mode=="major" else cfg
            flags=transport.native_settings(config,"gpu",pool_trial=mode)
            self.assertEqual(flags["LAB_CT_LARGE"],mode)
            self.assertEqual(flags["LAB_CT_QUEUE"],"separate")
            self.assertEqual(flags["LAB_CT_FLIGHT_TEST"],path)
            self.assertEqual(flags["LAB_WOODCOCK"],"1" if mode=="major" else "0")
            self.assertEqual("LAB_CT_FLIGHT_CACHE" in flags,path=="packed")
            self.assertEqual("LAB_CT_HISTORY" in flags,mode!="fixed")
            self.assertEqual(flags["LAB_SLOTS"],"65536" if mode=="fixed" else "131072")
            for change in (dict(case_id="ctother"),dict(adaptive=True),dict(engine="cpu"),
                           dict(points=cfg["points"][:7]),dict(packets=150),dict(spectrum="mono"),
                           dict(scoring_grid={}),dict(flight="standard" if mode=="major" else "woodcock")):
                with self.subTest(mode=mode,change=change),self.assertRaises(transport.Problem):
                    transport.native_settings(dict(config,**change),"gpu",pool_trial=mode)
        with patch.dict(os.environ,LAB_CT_LARGE="combined",LAB_CT_QUEUE="separate"):
            self.assertNotIn("LAB_CT_LARGE",transport.clean_environment())
            self.assertNotIn("LAB_CT_LARGE",transport.native_settings(cfg,"gpu"))

    def test_reject_wrong_kernel_or_partial_counts(self):
        text=("ct_large=combined\nct_flight_test=packed bytes=1024\n"
              "ct_queue_policy=separate blocks=32x1,32x1,32x1,32x1,128x128,32x1,32x1,32x1\n"
              "charge_path=6 slots=131072\npool_width=2 history_rng=1\nmode=pipeline slots=131072\n"
              "flight_mode=standard\nct_flight_cache=1 cache_hits=890 cache_refreshes=110\n"
              "gamma_port_steps=1000 gamma_port_choices=2 invalid=0\n")
        self.assertEqual(measure.pool_trial(text,2),"combined")
        release=text.replace("ct_large=combined","ct_accel=fast")
        self.assertEqual(measure.pool_trial(release,2),"fast")
        self.assertEqual(measure.pool_trial(release.replace("131072","98304"),2),"fast")
        self.assertEqual(measure.pool_trial(release.replace("width=2","width=3"),3),"fast")
        walk=release.replace("ct_accel=fast","ct_accel=fast-walk").replace("packed","walk").replace(
            "ct_flight_cache=1 cache_hits=890 cache_refreshes=110","same_medium_steps=0 runs=0 interfaces=0 checked=0")
        self.assertEqual(measure.pool_trial(walk,2),"fast-walk")
        self.assertEqual(measure.photon_flight(dict(flight="walk"),walk)["mode"],"walk")
        with self.assertRaises(ValueError):measure.photon_flight(dict(flight="walk"),release)
        for wrong in (release+"ct_large=combined\n",release.replace("accel","large"),
                      release.replace("fast","combined"),release.replace("131072","65536"),
                      release.replace("fast","fast-major"),release.replace("packed","walk")):
            with self.assertRaises(ValueError):measure.pool_trial(wrong,2)
        for orig,bad in (("890","891"),("separate","compact"),("packed","major"),
                         ("32x1","32x2"),("history_rng=1","history_rng=0"),
                         ("charge_path=6","charge_path=4"),("combined","fixed"),
                         ("131072","65536"),("standard","woodcock")):
            with self.subTest(key=orig),self.assertRaises(ValueError):
                measure.pool_trial(text.replace(orig,bad),2)
        with self.assertRaises(ValueError):measure.pool_trial(text+text,2)

    def test_hybrid_requires_matching_counters_for_each_segment(self):
        cfg=dict(st.BASE,flight="hybrid")
        text=("ct_accel=fast-hybrid\nct_flight_test=hybrid bytes=1024\n"
              "ct_queue_policy=separate blocks=32x1,32x1,32x1,32x1,128x128,32x1,32x1,32x1\n"
              "charge_path=6 slots=98304\npool_width=2 history_rng=1\nmode=pipeline slots=98304\n"
              "flight_mode=hybrid wood_real=21 wood_exit=12 wood_null=40\n"
              "hybrid_soft=30 soft_hits=11\nsame_medium_steps=83 runs=5 interfaces=0 checked=0\n"
              "gamma_port_steps=64 gamma_port_choices=22 invalid=0\n")
        self.assertEqual(measure.pool_trial(text,2),"fast-hybrid")
        self.assertEqual(measure.photon_flight(cfg,text),dict(mode="hybrid",real=21,exits=12,
            nulls=40,soft=30,soft_hits=11,same_steps=83,runs=5,steps=64))
        empty=text.replace("83 runs=5","0 runs=0").replace("30 soft_hits=11","0 soft_hits=0")
        self.assertEqual(measure.photon_flight(cfg,empty)["same_steps"],0)
        for orig,bad in (("83 runs=5","121 runs=5"),("runs=5","runs=0"),("steps=83","steps=4"),
                         ("soft_hits=11","soft_hits=31"),("wood_real=21","wood_real=23"),
                         ("wood_exit=12","wood_exit=15"),("wood_null=40","wood_null=-1"),
                         ("choices=22","choices=65"),("invalid=0","invalid=1"),
                         ("ct_flight_test=hybrid","ct_flight_test=major"),("interfaces=0","interfaces=4"),
                         ("hybrid_soft=30 soft_hits=11\n",""),("checked=0","checked=1"),
                         ("\nct_flight_test","\nct_accel=fast-hybrid\nct_flight_test")):
            with self.subTest(orig=orig),self.assertRaises(ValueError):
                measure.pool_trial(text.replace(orig,bad),2)
        for token in ("ct_accel=fast-hybrid","ct_flight_test=hybrid","bytes=1024"):
            with self.assertRaises(ValueError):
                measure.photon_flight(cfg,text.replace(token,token+" "+token))
        for extra in ("walk_error=7","ct_flight_cache=1","hybrid_soft=30 soft_hits=11"):
            with self.assertRaises(ValueError):
                measure.photon_flight(cfg,text+extra+"\n")
        for choice in ("woodcock","walk","standard"):
            with self.assertRaises(ValueError):
                measure.photon_flight(dict(cfg,flight=choice),text)

    def test_hybrid_is_opt_in_in_saved_requests(self):
        job=dict(st.BASE,phantom="case",case_id="ctexample",packets=350,layout="custom",
                 scoring=dict(grid=dict(spacing_mm="native"),storage="standard"))
        self.assertEqual(st.ct_acceleration(job),"fast")
        chosen=dict(job,flight="hybrid")
        self.assertEqual(st.ct_acceleration(chosen),"fast-hybrid")
        self.assertEqual(st.session_flight("fast-hybrid"),"hybrid")
        self.assertEqual(st.flight(chosen,"cpu"),"geant4")
        for changes in (dict(engine="pair"),dict(engine="cpu"),dict(adaptive=True,packets=700),
                        dict(scoring=dict(job["scoring"],segment_packets=200))):
            self.assertIsNone(st.ct_acceleration(dict(chosen,**changes)))
        for cfg in (dict(chosen,engine="pair"),dict(chosen,engine="cpu"),dict(chosen,adaptive=True),
                    dict(st.BASE,flight="hybrid"),{k:v for k,v in chosen.items() if k!="scoring"}):
            with self.assertRaisesRegex(ValueError,"综合加速"):
                st.validated(cfg,Path("."))

    def test_grouped_schedule_is_an_explicit_compatible_choice(self):
        job=dict(st.BASE,phantom="case",case_id="ctexample",flight="grouped",layout="custom",
                 scoring=dict(grid=dict(spacing_mm="native"),storage="standard"))
        self.assertEqual(st.ct_acceleration(job),"fast-grouped")
        self.assertEqual(st.session_flight("fast-grouped"),"grouped")
        self.assertEqual(st.session_flight("fast-hybrid"),"hybrid")
        for bad in (dict(engine="pair"),dict(engine="cpu"),dict(adaptive=True,packets=700),
                    dict(scoring=dict(job["scoring"],segment_packets=200))):
            self.assertIsNone(st.ct_acceleration(dict(job,**bad)))
        part=st.segment_config(job,0)
        for mode,flight in (("fast-hybrid","grouped"),("fast-grouped","hybrid"),
                            (None,"grouped"),("fast-grouped","woodcock")):
            with self.subTest(mode=mode,flight=flight),self.assertRaises(transport.Problem):
                transport.native_settings(dict(part,flight=flight),"gpu",pool_trial=mode)

    def test_grouped_counters_devices_and_corruption(self):
        cfg=dict(st.BASE,flight="grouped")
        text=("ct_accel=fast-grouped\nct_flight_test=hybrid bytes=1024\n"
              "ct_queue_policy=separate blocks=32x1,32x1,32x1,32x1,128x128,32x1,32x1,32x1\n"
              "charge_path=6 slots=98304 steps=7 selected=75\npool_width=2 history_rng=1\n"
              "mode=pipeline slots=98304\nbulk_steps=142 generated=1 events=2 cut=0 errored=0\n"
              "flight_mode=hybrid wood_real=21 wood_exit=12 wood_null=40\n"
              "hybrid_soft=30 soft_hits=11\nsame_medium_steps=83 runs=5 interfaces=0 checked=0\n"
              "gamma_port_steps=64 gamma_port_choices=22 invalid=0\n"
              "ct_grouped=1 slots=98304 sms=36 low_resident=4 high_resident=3 low_blocks=144 "
              "high_blocks=108 steps=7 low=31 high=36 charged=75 errors=0\n"
              "ct_regrouped=75 bins=16 errors=0\n")
        self.assertEqual(measure.pool_trial(text,2),"fast-grouped")
        data=measure.photon_flight(cfg,text)
        self.assertEqual([data[k] for k in measure.GROUP_LAYOUT],[98304,36,144,108])
        self.assertEqual(data["charged_visits"],75)
        self.assertEqual(measure.queue_version(text),1)
        row=next(s for s in text.splitlines() if s.startswith("ct_queue_policy="))
        new=row.replace("32x1","768x1")+" layout=2"
        revised=text.replace(row,new)
        self.assertEqual(measure.queue_version(revised),2)
        self.assertEqual(measure.pool_trial(revised,2),"fast-grouped")
        self.assertEqual(measure.photon_flight(cfg,revised),data)
        for bad in (new.split(" layout=")[0],new.replace("768x1","32x1",1),row+" layout=2",
                    new.replace("128x128","768x1"),new+" layout=2",new+" extra=true",
                    new.replace("layout=2","layout=3"),new+"\n"+row):
            with self.subTest(row=bad),self.assertRaises(ValueError):
                measure.pool_trial(text.replace(row,bad),2)
        for accel in ("fast-hybrid","fast","fast-major","fast-walk","fast-grouped extra"):
            with self.subTest(accel=accel),self.assertRaises(ValueError):
                measure.queue_version(revised.replace("fast-grouped",accel))
        larger=text.replace("sms=36","sms=160").replace("low_resident=4","low_resident=5")
        larger=larger.replace("low_blocks=144","low_blocks=768").replace("high_blocks=108","high_blocks=480")
        self.assertEqual(measure.pool_trial(larger,2),"fast-grouped")
        empty=text.replace("30 soft_hits=11","0 soft_hits=0").replace("83 runs=5","0 runs=0")
        empty=empty.replace("low=31 high=36","low=0 high=67")
        self.assertEqual(measure.photon_flight(cfg,empty)["low_visits"],0)
        for a,b in (("ct_grouped=1","ct_grouped=0"),("sms=36","sms=0"),("low_blocks=144","low_blocks=145"),
                    ("high_blocks=108","high_blocks=109"),("low_resident=4","low_resident=0"),
                    ("high_resident=3","high_resident=6"),("7 low=","8 low="),("low=31","low=32"),
                    ("low=31 high=36","low=29 high=38"),("low=31 high=36","low=35 high=32"),
                    ("charged=75","charged=74"),("bins=16","bins=15"),("errors=0","errors=1"),
                    ("ct_regrouped=75","ct_regrouped=0"),("selected=75","selected=76"),
                    ("bulk_steps=142","bulk_steps=141"),("fast-grouped","fast-hybrid"),
                    ("ct_regrouped=75 bins=16 errors=0\n",""),("slots=98304 sms","slots=131072 sms")):
            with self.subTest(old=a,new=b),self.assertRaises(ValueError):
                measure.pool_trial(text.replace(a,b),2)
        for mode in ("hybrid","standard","woodcock","walk"):
            with self.assertRaises(ValueError):measure.photon_flight(dict(cfg,flight=mode),text)
        for line in text.splitlines():
            if line.startswith(("ct_grouped=","ct_regrouped=")):
                with self.assertRaises(ValueError):measure.photon_flight(cfg,text+line+"\n")

    def test_strict_block_comparison_rejects_local_error(self):
        from hybrid_compare import compare_grids
        ref=np.ones((2,2,1000))
        z=ref.copy()
        z[1,1,-1]+=1.e-12
        self.assertEqual(compare_grids(ref,z)["checked_voxels"],4000)
        for value in (1.+3.e-12,np.nan,np.inf):
            z[1,1,-1]=value
            with self.assertRaises(ValueError):
                compare_grids(ref,z)

    def test_paired_ratio_accounts_for_shared_source(self):
        x=np.array([1.,3.,9.,11.])
        pct=paired(x,2*x)
        self.assertEqual(pct["change_pct"],100.)
        self.assertEqual(pct["se_pct"],0.)
        self.assertGreater(paired(x,x[::-1])["se_pct"],0.)
        with self.assertRaises(ValueError):paired(x,x[:-1])

    def test_reference_limits_and_weak_denominator(self):
        x=np.array([1.,.98,1.02,.99])
        reference=dict(GTV=x,core=2*x,midpoint=.1*x)
        good=primary_checks(reference,dict(GTV=1.009*x,core=2.03*x,midpoint=.1029*x))
        self.assertEqual(good["status"],"pass")
        self.assertEqual(primary_checks(reference,dict(reference,GTV=1.011*x))["status"],"fail")
        weak=dict(reference,midpoint=x*1.e-10)
        self.assertEqual(primary_checks(weak,weak)["status"],"inconclusive")


if __name__=="__main__":
    unittest.main()
