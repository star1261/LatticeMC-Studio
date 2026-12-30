"""Historical and integral CT log contracts and exhausted-segment boundaries."""
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import measure
import settings as st

class OpticalLog(unittest.TestCase):
    @staticmethod
    def log():
        blocks=",".join("128x128" if i==4 else "768x1" for i in range(8))
        return ("ct_accel=fast-grouped\nct_flight_test=hybrid bytes=1024\n"
                f"ct_queue_policy=separate blocks={blocks} layout=2\n"
                "charge_path=6 slots=98304 steps=7 selected=75\npool_width=2 history_rng=1\n"
                "mode=pipeline slots=98304\nbulk_steps=142 generated=1 events=2 cut=0 errored=0\n"
                "flight_mode=hybrid wood_real=21 wood_exit=12 wood_null=40\n"
                "hybrid_soft=30 soft_hits=11\nsame_medium_steps=0 runs=0 interfaces=0 checked=0\n"
                "gamma_port_steps=64 gamma_port_choices=22 invalid=0\n"
                "ct_grouped=1 slots=98304 sms=36 low_resident=4 high_resident=3 low_blocks=144 "
                "high_blocks=108 steps=7 low=31 high=36 charged=75 errors=0 integral=1\n"
                "ct_regrouped=75 bins=16 errors=0\n"
                "optical_policy=1 native=1 adjacent=128 mixed=8\ninverse_poisson=1\n"
                "optical_integral=1 faces=82 changes=16 paths=5 changed_paths=2 audited=0 full_tiles=1 errors=0\n")

    def test_old_and_new_records(self):
        text=self.log()
        old=text.split("optical_policy=")[0].replace(" integral=1","")
        cfg=dict(st.BASE,flight="grouped")
        now=measure.hybrid_counts(text,grouped=True)
        then=measure.hybrid_counts(old,grouped=True)
        self.assertEqual(measure.photon_flight(cfg,text),dict(now,mode="grouped"))
        self.assertNotIn("optical_faces",then)
        self.assertEqual(measure.pool_trial(old,2),"fast-grouped")
        self.assertEqual(measure.pool_trial(text,2),"fast-grouped")
        self.assertEqual({k:v for k,v in now.items() if k not in then},
            dict(native_solver=1,neighbor_faces=128,different_faces=8,inverse_poisson=1,
                 optical_faces=82,material_changes=16,optical_paths=5,changed_paths=2,full_tiles=1))
        for one,two in ((then,now),(now,then)):
            sums={}
            measure.add_flight_totals(sums,one)
            measure.add_flight_totals(sums,one)
            for k,v in one.items():
                self.assertEqual(sums[k],v if k in measure.FLIGHT_LAYOUT else 2*v)
            with self.assertRaises(ValueError):
                measure.add_flight_totals(sums,two)
        for mode in ("hybrid","standard","walk","woodcock"):
            with self.assertRaises(ValueError):
                measure.photon_flight(dict(cfg,flight=mode),text)

    def test_independent_grid_and_native_sparse_records(self):
        mode=self.log().split("optical_integral=")[0].replace(" integral=1"," integral=0")
        mode=mode.replace("mixed=8","mixed=7").replace("steps=0 runs=0","steps=48 runs=2")
        local=mode.replace("native=1 adjacent=128 mixed=7","native=0 adjacent=0 mixed=0")
        local=local.replace("inverse_poisson=1","inverse_poisson=0")
        for i,text in enumerate((local,mode)):
            evidence=measure.hybrid_counts(text,grouped=True)
            self.assertEqual(evidence["inverse_poisson"],i)
            self.assertNotIn("optical_faces",evidence)
            self.assertEqual(evidence["same_steps"],48)
        for text in (mode.replace("mixed=7","mixed=8"),local.replace("mixed=0","mixed=1"),
                     local.replace("inverse_poisson=0","inverse_poisson=1"),
                     local.replace(" integral=0",""),local.replace("adjacent=0","adjacent=9")):
            with self.assertRaises(ValueError):
                measure.hybrid_counts(text,grouped=True)
        with self.assertRaises(ValueError):
            measure.add_flight_totals(measure.hybrid_counts(mode,grouped=True),
                                      measure.hybrid_counts(local,grouped=True))

    def test_geometry_uses_transported_material_ids(self):
        from tempfile import TemporaryDirectory
        with TemporaryDirectory() as folder:
            case=Path(folder)
            (case/"ct-material.u8").write_bytes(bytes(12))
            (case/measure.calibration.MEDIUM_FILE).write_bytes(bytes([0,0,0,0,0,0,255,255,255,255,255,255]))
            spec=dict(native=True,shape=[2,2,3])
            ids=dict(native_solver=1,neighbor_faces=20,different_faces=6)
            measure.check_optical_geometry(ids,case,dict(calibration={"table":[]}),spec)
            measure.check_optical_geometry(dict(ids,different_faces=0),case,{},spec)
            measure.check_optical_geometry(dict(native_solver=0),case,{},dict(native=False))
            for cfg in (dict(ids,native_solver=0),ids,dict(ids,different_faces=0,neighbor_faces=19)):
                with self.assertRaises(ValueError):
                    measure.check_optical_geometry(cfg,case,{},spec)
            with self.assertRaises(ValueError):
                measure.check_optical_geometry(ids,case,{},dict(spec,shape=[2,2,2]))

    def test_limited_native_policy(self):
        prior=self.log()
        bounded=prior.replace("optical_policy=1","optical_policy=2 max_pitch_um=3000")
        old=measure.hybrid_counts(prior,grouped=True)
        new=measure.hybrid_counts(bounded,grouped=True)
        self.assertEqual(new,dict(old,max_pitch_um=3000))
        for first,last in ((old,new),(new,old)):
            acc={}
            measure.add_flight_totals(acc,first)
            with self.assertRaises(ValueError):
                measure.add_flight_totals(acc,last)
        for damaged in (bounded.replace("3000","3001"),bounded.replace("policy=2","policy=1")):
            with self.assertRaises(ValueError):
                measure.hybrid_counts(damaged,grouped=True)
        off=dict(native_solver=0,max_pitch_um=3000)
        spec=dict(native=True,full=True,spacing_mm=[.1,2.25,3.])
        for i in range(3):
            coarse=dict(spec,spacing_mm=spec["spacing_mm"].copy())
            coarse["spacing_mm"][i]=3.00000001
            measure.check_optical_geometry(off,None,{},coarse)
            with self.assertRaises(ValueError):
                measure.check_optical_geometry(new,None,{},coarse)
        with self.assertRaises(ValueError):
            measure.check_optical_geometry(off,None,{},spec)
        measure.check_optical_geometry(off,None,{},dict(spec,full=False))

    def test_empty_and_saturated(self):
        text=self.log()
        for faces,changes,paths,changed,tiles in ((0,0,0,0,0),(1,0,1,0,0),(1,1,1,1,0),
                                                (48,8,1,1,1),(235,40,5,5,0),(240,40,5,5,5)):
            row=f"faces={faces} changes={changes} paths={paths} changed_paths={changed} audited=0 full_tiles={tiles}"
            log=text.replace("faces=82 changes=16 paths=5 changed_paths=2 audited=0 full_tiles=1",row)
            got=measure.hybrid_counts(log,grouped=True)
            self.assertEqual(got["optical_faces"],faces)
            self.assertEqual(got["material_changes"],changes)

    def test_entry_and_integrity(self):
        text=self.log()
        proof=text.splitlines()[-1]
        for a,b in ((" integral=1",""),(" integral=1"," integral=0"),
                    ("optical_integral=1","optical_integral=2"),(proof,""),(proof,proof+"\n"+proof),
                    ("audited=0","audited=82"),("full_tiles=1 errors=0","full_tiles=1 errors=1"),
                    ("faces=82","faces=51"),("faces=82","faces=237"),("paths=5","paths=0"),
                    ("paths=5","paths=31"),("changes=16","changes=17"),("changes=16","changes=1"),
                    ("changed_paths=2","changed_paths=6"),("full_tiles=1","full_tiles=6"),
                    ("steps=0 runs=0","steps=1 runs=1"),("fast-grouped","fast-hybrid"),
                    ("faces=82","faces=-2"),("mixed=8","mixed=7"),("mixed=8","mixed=129"),
                    ("native=1","native=0"),("inverse_poisson=1","inverse_poisson=0"),
                    ("inverse_poisson=1",""),("optical_policy=1","optical_policy=2")):
            self.assertIn(a,text)
            with self.subTest(a=a,b=b),self.assertRaises(ValueError):
                measure.pool_trial(text.replace(a,b),2)
        with self.assertRaises(ValueError):
            measure.hybrid_counts(text.replace("768x1","32x1").replace(" layout=2",""),grouped=True)
        self.assertFalse(measure.no_grouped_evidence(proof))
        self.assertTrue(measure.no_grouped_evidence("flight_mode=standard\n"))

if __name__=="__main__":
    unittest.main()
