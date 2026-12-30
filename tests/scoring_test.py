"""Small deterministic tests for cropped grids and measured stopping rules."""
from __future__ import annotations

from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import dosegrid
import geometry as geo
import longjob
import scoring
import settings as st
import study_job as jobs
import study_measure as sm
import study_regions as sr


def options(**opts):
    return dict(st.BASE,engine="pair",scoring=dict(grid=dict(spacing_mm="native"),**opts))


class StudyTests(unittest.TestCase):
    def setUp(self):
        self.g=geo.make_native([10,8,6],[.1,.25,.5],[17.,-22.,4.])

    def test_only_scoring_is_internal(self):
        cfg=options()
        cfg["packets"]=150
        self.assertEqual(st.segment_plan(cfg),[150])
        part=st.segment_config(cfg,0)
        self.assertNotIn("scoring",part)
        self.assertEqual(part["scoring_grid"],cfg["scoring"]["grid"])
        with self.assertRaises(ValueError):st.validated(part,Path("."))
        with self.assertRaises(ValueError):scoring.validate(options(segment_packets=50),{"geometry":self.g})
        with self.assertRaises(ValueError):scoring.validate(options(limits={"organs":{"X":.02}}),
                                                            {"geometry":self.g})
        with self.assertRaises(ValueError):scoring.validate(options(margin_mm=-.1),{"geometry":self.g})

    def test_no_orphan_half_block_and_boundaries(self):
        for step in (100,200,8000):
            for n in [100,150,250,300,650,7950,8000,8050,16050,1_100_000]:
                cfg=options(segment_packets=step)
                cfg.update(packets=n)
                sizes=st.segment_plan(cfg)
                self.assertEqual(sum(sizes),n)
                self.assertTrue(all(100<=k<=8000 and k%50==0 for k in sizes))
                if n<1000:
                    self.assertEqual(len(set(st.segment_config(cfg,j)["seed"] for j in range(len(sizes)))),
                                     len(sizes))
            cfg.update(adaptive=True,packets=1300)
            ends=np.cumsum(st.segment_plan(cfg))
            np.testing.assert_array_equal(ends[ends>=600],np.arange(600,1301,100))

    def test_peak_cost_includes_publishing(self):
        for mode,count in [("full",480),("standard",120),("compact",0)]:
            cfg=options(storage=mode)
            cost=scoring.estimate(self.g,cfg,saved_cells=120)
            self.assertEqual(cost["block_bytes"],count*4*8*2)
            self.assertGreater(cost["disk_bytes"],cost["final_map_bytes"]+cost["block_bytes"]*2)
            self.assertEqual(cost["gpu_tally_bytes"],(480+1)*2*8)
            self.assertFalse(cost["upper_bound"])
        self.assertTrue(scoring.estimate(self.g,options())["upper_bound"])

    def test_intersections_are_mass_weighted_and_dvh_uses_volume(self):
        g=geo.make_native([3,1,1],[1.,1.,1.],[1.,2.,3.])
        spec=dosegrid.describe(g,dict(spacing_mm=[1.5,1,1]))
        mask=np.array([True,False,True]).reshape(3,1,1)
        rho=np.array([1.,3.,2.]).reshape(3,1,1)
        grams=dosegrid.masses(g,spec,rho).ravel()
        r=sr.overlap(g,spec,mask,rho,grams,dict(label="region",role="GTV"))
        np.testing.assert_allclose(r.mass(grams),[.001,.002])
        np.testing.assert_allclose(r.volumes,[1.,1.])
        self.assertEqual(r.meta["coverage"],1.)
        self.assertAlmostEqual(r.integral(np.array([2.5,3.5])),3.)
        self.assertAlmostEqual(r.total(grams,np.array([1.,7.])),.015)
        spec=dosegrid.describe(g,dict(spacing_mm=[2.,1.,1.],
                            bounds_rel_mm=[[-1.5,.75],[-.5,.5],[-.5,.5]]))
        centers=sr.cell_axes(spec)[1]
        np.testing.assert_allclose(centers[0],[-.5,.625])
        grams=dosegrid.masses(g,spec,rho).ravel()
        r=sr.overlap(g,spec,mask,rho,grams,dict(label="region",role="GTV"))
        self.assertAlmostEqual(r.meta["coverage"],.625)
        self.assertEqual(r.meta["state"],"partial")

    def test_expansion_and_sphere_ownership(self):
        mask=np.zeros((10,8,6),bool)
        mask[4,4,3]=True
        expanded=sr.enlarged(mask,self.g,.25)
        self.assertEqual(expanded.sum(),7)
        self.assertFalse(expanded[4,4,4])
        self.assertEqual(mask.sum(),1)
        spec=dosegrid.describe(self.g,dict(spacing_mm="native"))
        axes=sr.cell_axes(spec)[1]
        for center,radius,outcome in [([0,0,0],.32,"full"),([0,0,0],.05,"unresolved"),
                                      ([.3,0,0],.33,"partial"),([1,0,0],.2,"unscored")]:
            ids,state=sr.sphere_indices(spec,axes,center,0.,radius)
            self.assertEqual(state,outcome)
            grid=np.meshgrid(*axes,indexing="ij")
            distance=sum((v-u)**2 for v,u in zip(grid,center))
            np.testing.assert_array_equal(ids,np.flatnonzero(distance<=radius**2))
        pair=[sr.Region(dict(title="壳",index=i,state="full"),np.array(ids))
              for i,ids in enumerate(([1,2,3],[2,3,5]))]
        union=sr.combined("outer",pair)
        self.assertEqual(sum(q.integral(np.ones(6)) for q in pair),6.)
        self.assertEqual(union.integral(np.ones(6)),4.)

    def test_statistics_and_stop_both_arms(self):
        cfg=options(segment_packets=600)
        cfg.update(adaptive=True,packets=1000)
        fields=[sr.Region(dict(index=i,state="full",role=role,grams=1.,limit=.05),np.array([i]))
                for i,role in enumerate(("site","GTV","OAR"))]
        ctx=SimpleNamespace(cfg=cfg,regions=fields,group=lambda k:fields[0] if k=="core" else None)
        values={a:np.ones((14,3)) for a in ("cpu","gpu")}
        out=sm.status(ctx,values,2)
        self.assertTrue(out["met"])
        self.assertIsNone(out["mid"])
        self.assertIsNone(out["ratio"])
        self.assertEqual(out["streak"],2)
        for a in values:values[a]=np.ones((16,3))
        with self.assertRaises(ValueError):sm.status(ctx,values,3)
        values["gpu"][-4:,1]=10.
        out=sm.status(ctx,values,3)
        self.assertFalse(out["met"])
        self.assertEqual(out["pending"],[dict(index=1,reason="above",arm="gpu")])
        fields[1].meta["state"]="partial"
        values["cpu"][:,2]=0.
        out=sm.status(ctx,values,3)
        self.assertEqual(sorted(item["reason"] for item in out["pending"]),["partial","partial","zero"])
        self.assertIsNone(out["region_rse"])

    def test_progress_uses_the_real_thresholds_and_streak(self):
        cfg=options(segment_packets=600)
        cfg.update(adaptive=True,packets=900)
        fields=[sr.Region(dict(index=i,state="full",role=role,grams=1.,limit=lim),np.array([i]))
                for i,(role,lim) in enumerate([("site",.035),("GTV",.002),("OAR",.03),("group",None)])]
        ctx=SimpleNamespace(cfg=cfg,regions=fields,group=lambda k:None)
        samples={arm:np.ones((14,len(fields))) for arm in ("cpu","gpu")}
        samples["cpu"][::2,1]=1.04
        status=sm.status(ctx,samples,2)
        self.assertLess(status["region_rse"],.0125)
        status["live_limits"]=jobs.live_limits(ctx)
        self.assertEqual(longjob._decision(status),dict(streak=0,remaining=1,
                         limits=dict(worst_rse=.035,region_rse=None)))
        fields[1].meta["limit"]=.03
        status=sm.status(ctx,samples,2)
        status["live_limits"]=jobs.live_limits(ctx)
        self.assertEqual(longjob._decision(status),dict(streak=2,remaining=0,
                         limits=dict(worst_rse=.035,region_rse=.03)))
        status["pending"].append({})
        with self.assertRaises(ValueError):
            longjob._decision(status)
        self.assertIsNone(longjob._decision({}))

    def test_presets_usable_for_matched_estimates(self):
        cfg=options(segment_packets=600)
        cfg.update(adaptive=True,packets=900)
        fields=[sr.Region(dict(index=i,state="full",role="site",grams=2.,limit=.1),np.array([i]))
                for i in range(2)]
        ctx=SimpleNamespace(cfg=cfg,regions=fields,group=lambda k:fields[0] if k=="core" else fields[1])
        x=np.tile([4.,2.],(14,1))
        x[::2]*=1.02
        sig=dict(cpu=x,gpu=x*1.01)
        info=sm.status(ctx,sig,2)
        self.assertAlmostEqual(info["ratio"],2.)
        self.assertAlmostEqual(info["core"],np.mean(sig["gpu"][:,0])*sm.factor(cfg)/2)
        self.assertAlmostEqual(info["worst_rse"],np.std(x[:,0],ddof=1)/np.sqrt(14)/x[:,0].mean())

    def test_posthoc_needs_all_ids(self):
        ctx=SimpleNamespace(saved=np.array([1,2,4]),saved_count=3)
        np.testing.assert_array_equal(jobs.selected_indices(ctx,[2,4]),[1,2])
        self.assertIsNone(jobs.selected_indices(ctx,[2,3]))
        self.assertIsNone(jobs.selected_indices(ctx,[2,5]))
        ctx.saved=np.empty(0,dtype="i4");ctx.saved_count=0
        self.assertIsNone(jobs.selected_indices(ctx,[0]))
        ctx.saved=None
        np.testing.assert_array_equal(jobs.selected_indices(ctx,[0,3]),[0,3])


if __name__=="__main__":unittest.main()
