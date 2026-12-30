"""Small, in-memory synthetic fields with known fixed and moving minima."""
from base64 import b64decode
from copy import deepcopy
from io import BytesIO
import itertools
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
from PIL import Image

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import beam_research
import beam_research_compare as bc
import beam_research_compare_report as page
import dosegrid
import geometry
import lattice_analysis_archive as aa
import layout_model as lm
import settings as st
import study_regions
import study_job


class DirectionComparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp=tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.root=Path(tmp.name)
        cls.roots=[cls.root/"seed1",cls.root/"seed2"]
        cls.g=geometry.make_native([31]*3,[2.]*3,[-30.]*3)
        cls.grid=dosegrid.describe(cls.g,dict(spacing_mm="native"))
        cls.points=list(map(list,itertools.product((-10.,10.),repeat=3)))
        cls.plan=lm.initial("ctsynthetic",dict(points=cls.points),"a"*64)
        cls.screen=beam_research.screen(cls.plan,cls.g,dict(spacing_mm="native"))
        cls.screen.update(selected=bc.DESIGN,arms=[dict(folder=k,path=v) for k,v in zip(bc.NAMES,bc.DESIGN)])
        for r in cls.roots:
            r.mkdir()
            st.write(r/"screen.json",cls.screen)
        cls.material=np.ones((31,31,31),dtype=np.uint8)
        cls.material[0]=0
        cls.mask=np.zeros_like(cls.material,dtype=bool)
        cls.mask[7:24,7:24,7:24]=True

    def fixture(self,root,entry,screen):
        seed=self.roots.index(root)+1
        p=deepcopy(self.plan)
        path=next(r["path"] for r in screen["paths"] if r["id"]==entry["path"])
        p["beam"]=beam_research.apply(p["beam"],path)
        cfg=lm.configure(dict(st.BASE,seed=seed,flight="grouped",scoring=dict(grid=dict(spacing_mm="native"))),p)
        labels=self.material
        mass=(bc.measure.MASS[labels]*.008).ravel()
        dose=np.ones(labels.shape,dtype="<f4")
        dose[0]=9  # Air must not enter the exterior statistics.
        axes=study_regions.cell_axes(self.grid)[1]
        locations=[]
        by_kind=dict(core=[],midpoint=[])
        for kind,_,a,b,mutual,xyz,lo,hi in study_regions.site_plan(cfg):
            if kind not in by_kind:continue
            ids,_=study_regions.sphere_indices(self.grid,axes,xyz,lo,hi)
            by_kind[kind].append(ids)
            if kind=="core":dose.ravel()[ids]=3
            locations.append(dict(index=len(locations),role="site",kind=kind,owner=0,a=a+1,
                                  b=b+1 if b is not None else None,center=xyz.tolist(),
                                  state="full",rmax_mm=5.,mutual=mutual))
        # Switch the lowest sample between two distinct voxels on an X edge.
        dose[14 if seed==1 else 16,10,10]=.25
        flat=dose.ravel()
        for kind,groups in by_kind.items():
            rows=[s for s in locations if s["kind"]==kind]
            locations.append(dict(role="group",kind=kind,owner=None,state="full"))
            for site,ids in zip([*rows,locations[-1]],[*groups,np.unique(np.concatenate(groups))]):
                site.update(stats=dict(gpu=dict(mean=float(flat[ids].mean(dtype=float)))))
        locations.append(dict(role="target_union",state="full",
                              stats=dict(gpu=dict(mean=float(dose[self.mask].mean(dtype=float))))))
        rec=dict(config=cfg,units=bc.UNITS,version=st.VERSION,grid=deepcopy(self.grid),locations=locations,geometry=self.g)
        return SimpleNamespace(cfg=cfg,root=root,record=rec,case_digest="a"*64,
                hashes={study_job.MASS:"b"*64},paths=aa.lines(rec),mass=mass,dose=flat,
                entries=[dict(seed=seed,photons=2000,incident_kev=3000000)],
                device=dict(photons=2000),provenance=lambda:dict(arm="gpu")),None

    def calculate(self,mutate=None,roots=None):
        def read(root,entry,screen):
            archive,case=self.fixture(root,entry,screen)
            if mutate is not None:mutate(root,entry,archive)
            return archive,case
        with patch.object(bc,"_open",read),patch.object(bc,"_sources",return_value="c"*64), \
             patch.object(bc.measure,"geometry",return_value=(self.material,self.mask,self.g)):
            return bc.compare(roots or self.roots)

    def test_pooled_reselects_valley_and_keeps_fixed_sites(self):
        report,images=self.calculate()
        arm=report["arms"][0]
        self.assertEqual(report["seeds"],[1,2])
        self.assertEqual(report["photons_per_path"],4000)
        self.assertEqual(arm["pooled"]["metrics"]["outside"],1.)
        self.assertAlmostEqual(arm["pooled"]["metrics"]["core"],3.)
        def pair(s):return next(p for p in s["pairs"] if p["direction"]=="X" and p["a"]==1)
        for r in arm["runs"]:
            self.assertEqual(pair(r)["pvdr"],12.)
            self.assertGreater(pair(r)["midpoint"],.9)
        self.assertAlmostEqual(pair(arm["pooled"])["pvdr"],3/.625)
        self.assertEqual(arm["ranges"]["gtv"]["delta"]["low"],0)
        self.assertEqual(len(images),3)
        self.assertEqual(report["planes"][0]["relative_mm"],-10.)
        self.assertEqual(images[0][0][0][10,14],.625)
        self.assertEqual(images[0][0][1][-11,16],.625)
        self.assertEqual(images[0][0][2][-11,10],3.)
        json.dumps(report,allow_nan=False)

    def test_mismatch_and_duplicate_seed_rejected(self):
        for name,change in (
            ("units",lambda a:a.record.update(units="Gy")),
            ("grid",lambda a:a.record["grid"].update(spacing_mm=[2.,2.,3.])),
            ("spectrum",lambda a:a.cfg.update(spectrum="6fff")),
            ("budget",lambda a:a.device.update(photons=1999)),
            ("segment",lambda a:a.entries[0].update(seed=52)),
            ("source",lambda a:a.entries[0].update(incident_kev=33)),
            ("mass",lambda a:a.hashes.update({study_job.MASS:"bad"})),
            ("stats",lambda a:a.record["locations"][0]["stats"]["gpu"].update(mean=0.)),
            ("dose",lambda a:a.dose.fill(np.nan))):
            def mutate(root,entry,archive):
                if entry["folder"]=="candidate1":change(archive)
            with self.subTest(name=name),self.assertRaises(ValueError):self.calculate(mutate)
        with self.assertRaisesRegex(ValueError,"重复"):self.calculate(roots=self.roots[:1]*2)
        with self.assertRaises(ValueError):bc.export(self.roots,self.roots[0]/"new")
        self.assertFalse((self.roots[0]/"new").exists())

    def test_missing_ratio_is_not_zero_or_infinite(self):
        self.assertIsNone(bc._ratio(5.,0.))
        d=bc.distribution([None,3.,4.])
        self.assertEqual((d["missing"],d["median"]),(1,3.5))
        self.assertIsNone(bc._gap({"X":dict(r=d)},"r"))
        with self.assertRaises(ValueError):page.colorize(np.array([[1.,2.]]),1.)

    def test_embedded_planes_share_scale_and_physical_samples(self):
        report,frames=self.calculate()
        html=page.render(report,frames)
        self.assertNotIn("https://",html)
        self.assertNotIn("fetch(",html)
        self.assertIn("靶外非空气",html)
        images=re.findall(r'src="data:image/png;base64,([^"]+)"',html)
        raws=re.findall(r'data-raw="([^"]+)"',html)
        expected=[stack[k] for group in frames for k in range(3) for stack in group]
        self.assertEqual(len(images),27)
        for i,(png,raw,field) in enumerate(zip(images,raws,expected,strict=True)):
            data=np.frombuffer(b64decode(raw),dtype="<f8" if i<9 else "<f4")
            np.testing.assert_array_equal(data,field.ravel())
            rgb=np.asarray(Image.open(BytesIO(b64decode(png))))
            np.testing.assert_array_equal(rgb,page.colorize(field,report["color_max"]))

    @unittest.skipUnless(shutil.which("node"),"Node 未安装，跳过前端指针联动测试")
    def test_offline_controls(self):
        prelude="""
        const assert=require('node:assert/strict'),seedEl={value:'0'},btn=[0,1,2].map(()=>({setAttribute(){}}));
        function map(){
          const buffer=Buffer.alloc(16);[2,3,4,5].forEach((v,i)=>buffer.writeFloatLE(v,i*4));
          const out={};
          return {dataset:{w:2,h:2,size:4,raw:buffer.toString('base64')},style:{setProperty(){}},
            getBoundingClientRect:()=>({left:0,top:0,width:200,height:200}),classList:{add(){},remove(){}},
            parentElement:{querySelector:()=>out},out};
        }
        const grid=[map(),map(),map()];
        const boards=['0-0','0-1','1-1'].map(view=>({dataset:{view},querySelectorAll:()=>grid}));
        const document={querySelector:()=>seedEl,querySelectorAll:id=>id==='.board'?boards:btn};
        """
        checks="""
        btn[1].onclick();assert.deepEqual(boards.map(b=>b.hidden),[true,false,true]);
        seedEl.value='1';seedEl.onchange();assert.deepEqual(boards.map(b=>b.hidden),[true,true,false]);
        grid[0].onpointermove({clientX:150,clientY:10});
        assert.ok(grid.every(m=>m.out.textContent.includes('3.00000')));
        grid[2].onkeydown({key:'ArrowDown',preventDefault(){}});
        assert.ok(grid.every(m=>m.out.textContent.includes('5.00000')));
        """
        subprocess.run([shutil.which("node"),"-"],input=prelude+page.JS+checks,
                       text=True,encoding="utf-8",timeout=15,check=True)


if __name__=="__main__":unittest.main()
