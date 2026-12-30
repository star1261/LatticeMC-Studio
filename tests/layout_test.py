"""Known geometry and immutable history tests; no transport or patient data."""
from __future__ import annotations

import copy
import hashlib
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import geometry as geo
import layout_design as design
import layout_model as lm
import layout_store as store
import settings as st
import structures
import study_regions


class LayoutTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.case=Path(tmp.name)/"cases"/"ctlayout"
        self.case.mkdir(parents=True)
        g=geo.make_native([120,80,60],[2.,2.,2.],[1.,2.,3.])
        self.g=g
        rows=[]
        for i in range(2):
            mask=np.zeros(g["shape"],bool)
            mask[i*60:(i+1)*60]=True
            data=np.packbits(mask.ravel(),bitorder="little").tobytes()
            structures.path(self.case,i).write_bytes(data)
            rows.append(dict(index=i,role="GTV",name="GTV-"+str(i),voxels=int(mask.sum()),
                             sha256=hashlib.sha256(data).hexdigest()))
        self.meta=dict(geometry=g,points=[[-45.,0.,0.],[45.,0.,0.]],
                       structures=dict(owners=[0,1],items=rows))
        st.write(self.case/"case.json",self.meta)
        self.ctx=design.Context(self.case)
        self.plan=lm.initial(self.case.name,self.meta,self.ctx.sha)

    def test_known_nearest_counts(self):
        for kind,expected in (("sc",6),("bcc",8),("fcc",12),("hcp",12)):
            with self.subTest(kind=kind):
                p=copy.deepcopy(self.plan)
                p["spheres"]=[]
                p["targets"][0].update(kind=kind,spacing_mm=16.,count=32)
                generated,review=self.ctx.generate(p,0)
                centers=np.asarray([b["center_mm"] for b in generated["spheres"]])
                distances=np.linalg.norm(centers-centers[0],axis=1)
                self.assertEqual(np.count_nonzero(np.isclose(distances,16.)),expected)
                self.assertAlmostEqual(review["min_center_mm"],16.)
                self.assertTrue(review["valid"])
                self.assertEqual(review["targets"][0]["count"],32)
                self.assertFalse(review["targets"][0]["deformed"])

    def test_locked_ball_moved_off_its_original_site(self):
        p=copy.deepcopy(self.plan)
        p["spheres"]=[]
        p["targets"][0].update(kind="sc",spacing_mm=16.,count=2)
        p,_=self.ctx.generate(p,0)
        locked=p["spheres"][0]
        initial=locked["center_mm"]
        locked.update(center_mm=[initial[0],initial[1]+35.,initial[2]],source="manual",locked=True)
        moved,info=self.ctx.generate(p,0)
        self.assertTrue(info["valid"])
        self.assertEqual(moved["spheres"][0],locked)
        self.assertEqual(moved["spheres"][1]["center_mm"],initial)
        self.assertNotEqual(moved["spheres"][1]["uid"],locked["uid"])
        self.assertEqual(moved,self.ctx.generate(moved,0)[0])

    def test_anisotropic_cavity_and_tangency(self):
        g=geo.make_native([15,11,13],[.6,1.3,2.],[0.,0.,0.])
        m=np.ones(g["shape"],bool)
        m[5,5,5]=False
        m[3:5,:3,10:]=False
        m[10:12,6,6:]=False
        t=design.Target(g,m)
        outside=geo.center_of(g,np.argwhere(~m))
        rng=np.random.default_rng(9082)
        for p in rng.uniform(-geo.half(g),geo.half(g),(150,3)):
            if not t.contains(p):continue
            expected=min(float((geo.half(g)-np.abs(p)).min()),float(np.linalg.norm(
                np.maximum(np.abs(outside-p)-.5*geo.spacing(g),0.),axis=1).min()))
            self.assertAlmostEqual(t.clearance(p),expected,places=10)
            self.assertTrue(t.fits(p,expected))
            self.assertFalse(t.fits(p,expected+1.e-6))
        p=self.plan
        p["spheres"][0]["center_mm"]=[-5.,0.,0.]
        self.assertTrue(self.ctx.require(p)["valid"])
        p["targets"][0].update(boundary="inset",inset_mm=.001)
        self.assertEqual(self.ctx.inspect(p)["issues"][0]["code"],"boundary")
        p["targets"][0]["boundary"]="center"
        p["spheres"][0]["center_mm"][0]=-.2
        self.assertTrue(self.ctx.require(p)["valid"])
        p["spheres"][0]["center_mm"][0]=0.
        self.assertEqual(self.ctx.inspect(p)["issues"][0]["code"],"outside")

    def test_mixed_layout_preserves_locks(self):
        original=copy.deepcopy(self.plan)
        original["targets"][0].update(kind="random",count=10,spacing_mm=17.,seed=900)
        a,review=self.ctx.generate(original,0)
        self.assertTrue(review["valid"])
        self.assertEqual(a["spheres"][:2],original["spheres"])
        self.assertTrue(all(b["locked"] for b in a["spheres"][:2]))
        self.assertEqual(a,self.ctx.generate(original,0)[0])
        a["spheres"][3]["locked"]=True
        a["targets"][0].update(kind="fcc",spacing_mode="advanced",pitch_mm=[28.,26.,30.],
                                layer_offset_mm=[2.,5.],gap_mm=1.)
        b,info=self.ctx.generate(a,0)
        self.assertTrue(info["valid"])
        self.assertEqual(info["generation"]["locked"],2)
        self.assertTrue(info["targets"][0]["deformed"])
        self.assertEqual(b["spheres"][:3],[a["spheres"][0],a["spheres"][1],a["spheres"][3]])
        self.assertGreaterEqual(info["min_gap_mm"],1.-1.e-8)
        b["targets"][1].update(kind="sc",count=5,spacing_mm=16.)
        c,info=self.ctx.generate(b,1)
        self.assertEqual(c["spheres"][:len(b["spheres"])],b["spheres"])
        self.assertEqual([r["count"] for r in info["targets"]],[10,5])

    def test_surface_distance_and_no_cross_target_edges(self):
        p=self.plan
        p["spheres"][0]["center_mm"]=[-5.,0.,0.]
        p["spheres"][1]["center_mm"]=[5.,0.,0.]
        self.assertAlmostEqual(self.ctx.require(p)["min_gap_mm"],0.)
        p["targets"][1]["gap_mm"]=.01
        self.assertEqual(self.ctx.inspect(p)["issues"][0]["code"],"distance")
        p["spheres"][0].update(diameter_mm=6.,beam_mm=12.)
        self.assertAlmostEqual(self.ctx.require(p)["min_gap_mm"],2.)
        values=[lm.aperture(p,b) for b in p["spheres"]]
        self.assertEqual(values,[12.,10.])
        p["targets"][1]["diameter_mm"]=8.
        self.assertEqual([lm.aperture(p,b) for b in p["spheres"]],[12.,8.])
        p["beam"].update(linked=False,diameter_mm=9.)
        self.assertEqual([lm.aperture(p,b) for b in p["spheres"]],[12.,9.])
        cfg=lm.configure(dict(st.BASE,scoring=dict(grid=dict(spacing_mm="native"))),p)
        self.assertFalse(any(k[0]=="midpoint" for k in study_regions.site_plan(cfg)))
        p["sampling"]["mode"]="scaled"
        self.assertEqual(lm.shell_ranges(p,p["spheres"][0]),[(0.,3.),(3.,6.),(6.,7.5)])
        p["sampling"].update(mode="custom",ranges_mm=[[1,3],[4,5],[5,6],[6,8]])
        self.assertEqual(lm.shell_ranges(p,p["spheres"][0])[-1],(9.,11.))
        p["sampling"]["ranges_mm"][0]=[1,5]
        with self.assertRaises(ValueError):self.ctx.require(p)

    def test_revision_copy_and_invalid_snapshot(self):
        p=self.plan
        one=store.save(self.ctx,p)
        self.assertEqual(one["revision"],1)
        self.assertEqual(store.save(self.ctx,one),one)
        with self.assertRaises(ValueError):store.save(self.ctx,p)
        current=copy.deepcopy(one)
        current["spheres"].reverse()
        current["name"]="改名后"
        two=store.save(self.ctx,current)
        self.assertEqual(store.load(self.ctx,p["id"],1),one)
        self.assertEqual(store.load(self.ctx,p["id"]),two)
        with self.assertRaises(ValueError):store.save(self.ctx,current)
        copied=store.save(self.ctx,one,copy_as="复制")
        self.assertNotEqual(copied["id"],p["id"])
        self.assertEqual(copied["spheres"],p["spheres"])
        self.assertEqual(len(store.catalog(self.ctx)),3)
        cfg=lm.configure(dict(st.BASE,scoring=dict(grid=dict(spacing_mm="native"))),one)
        saved=st.validated(cfg,self.case.parent)
        part=st.segment_config(saved,0)
        self.assertEqual(part,st.validated(part,self.case.parent,segment=True))
        store.require_snapshot(self.ctx,cfg)
        cfg["plan"]["spheres"][1]["beam_mm"]=3.
        with self.assertRaises(ValueError):st.validated(cfg,self.case.parent)
        with self.assertRaises(ValueError):store.require_snapshot(self.ctx,cfg)
        with self.assertRaises(ValueError):store.load(self.ctx,"../other")
        file=store.location(self.ctx,p["id"])/"v00000001.json"
        file.write_bytes(file.read_bytes().replace(b'"locked": true',b'"locked": false'))
        with self.assertRaises(ValueError):store.catalog(self.ctx)
        with self.assertRaises(ValueError):store.load(self.ctx,p["id"],2)
        with self.assertRaises(ValueError):store.save(self.ctx,two)
        with self.assertRaises(ValueError):store.save(self.ctx,two,copy_as="损坏后复制")

    def test_locked_invalid_pair_and_single_ball(self):
        p=self.plan
        for b in p["spheres"]:b["center_mm"]=[-3. if not b["target"] else 3.,0.,0.]
        p["targets"][0].update(kind="sc",count=7)
        sample,report=self.ctx.generate(p,0)
        self.assertFalse(report["valid"])
        self.assertEqual(sample["spheres"][:2],p["spheres"])
        with self.assertRaises(ValueError):store.save(self.ctx,sample)
        p["spheres"]=p["spheres"][:1]
        p["targets"][0].update(boundary="center")
        cfg=lm.configure(dict(st.BASE,scoring=dict(grid=dict(spacing_mm="native"))),
                         store.save(self.ctx,p))
        st.validated(cfg,self.case.parent)
        self.assertEqual(len(list(study_regions.site_plan(cfg))),3)


if __name__=="__main__":unittest.main()
