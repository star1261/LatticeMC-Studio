"""No GPU, WSL, browser, patient data or pre-existing studies needed."""
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
import beam_model as bm
import beam_research as br
import beam_research_queue as export
import geometry as geo
import layout_design
import layout_model as lm
import layout_store
import queue_bench
import settings as st
from support import beam_pair


def fixture(points,owners=None):
    p=lm.initial("ctsynthetic",dict(points=points),"0"*64)
    if owners:
        p["targets"]=[lm.target_default(i) for i in range(max(owners)+1)]
        for b,t in zip(p["spheres"],owners,strict=True):b["target"]=t
    return p


class DirectionScreen(unittest.TestCase):
    def test_analytic_rings_tilts_and_weights(self):
        p=fixture([[0,0,0]])
        cov=br.Coverage(p,[[6,8,0],[0,0,8],[0,0,5],[0,0,0]])
        def probe(planes,**opts):
            return cov.probe(br.apply(p["beam"],dict(mode="sweep",arcs=planes,**opts)))
        xy=["XY",0,360,0,0,1]
        yz=["YZ",-25,-360,0,0,1]
        tilted=["XZ",45,360,0,0,1]
        np.testing.assert_allclose(probe([xy]),[1/3,0,1,1])
        np.testing.assert_allclose(probe([tilted],tilts=[[90,90]]),probe([yz]),atol=1.e-12)
        np.testing.assert_allclose(probe([xy,yz[:-1]+[3]]),(probe([xy])+3*probe([yz]))/4)
        with self.assertRaises(ValueError):probe([["XZ",0,90,0,0,1]])
        with self.assertRaises(ValueError):probe([["XY",0,360,-30,30,1]])
        with self.assertRaises(ValueError):br.apply(p["beam"],dict(mode="preset",preset="6fff"))

    def test_aperture_and_spot_weights(self):
        p=fixture([[0,0,0],[0,30,0]])
        p["spheres"][0].update(weight=3.,beam_mm=4.)
        p["beam"].update(fluence="custom")
        cov=br.Coverage(p,[[0,0,0],[0,30,0],[0,3,0],[0,33,0]])
        np.testing.assert_allclose(cov.probe(p["beam"]),[.75,.25,0,.25])

    @unittest.skipUnless(shutil.which("node"),"Node 仅用于与现有前端几何模型交叉核对")
    def test_report_geometry_parity(self):
        p=fixture([[-4,0,1],[8,11,2],[0,-14,-5]])
        p["beam"]["fluence"]="custom"
        for spot,w,d in zip(p["spheres"],[1,2,7],[7,9,12]):
            spot.update(weight=w,beam_mm=d)
        xyz=[[0,0,0],[0,11,5],[-4,0,1],[10,1,-3],[-3,4.1,6.2],[5,3,2]]
        paths={key:path for key,_,path in br.paths()}
        paths.update(
            sectors=dict(mode="sweep",arcs=[["XZ",350,20,0,0,3],["XY",22,-360,-45,45,1]],
                         angular_weights=[[1,2,0,1],[]],tilts=[[30,45],[-10,170]]),
            wrapped=dict(mode="sweep",arcs=[["YZ",10,-340,20,20,1],["XY",30,-360,-60,25,2]]),
            caps=dict(mode="sweep",arcs=[["XZ",0,360,-90,90,3],["XY",15,360,5,65,7]]),
            pole=dict(mode="sweep",arcs=[["YZ",0,-150,90,90,2],["XY",0,230,-90,-90,1]]),
            vectors=dict(mode="vectors",directions=[[1,3,2,1],[-1,0,0,7]]))
        payload=dict(points=[s["center_mm"] for s in p["spheres"]],xyz=xyz,paths=paths,
                     balls=[dict(beam_mm=b["beam_mm"],fluence=b["weight"]) for b in p["spheres"]])
        js="""
        global.window=global;
        for(const name of ['shared/beam-paths','shared/beam-fraction','reports/beam-coverage'])
          require('./ui/'+name+'.js');
        const {points,xyz,paths,balls}=JSON.parse(require('node:fs').readFileSync(0,'utf8'));
        const out={};
        for(const [key,path] of Object.entries(paths)){
          const original=BeamPaths.catalog.find(c=>c[0]===key);
          const beam=BeamPaths.apply({},original?original[2]:path);
          const model=new BeamCoverage({points,plan:{beam}},{balls},{});
          out[key]=xyz.map(q=>model.probe(q,true));
        }
        console.log(JSON.stringify(out));
        """
        result=subprocess.run([shutil.which("node"),"-e",js],cwd=HERE.parent,input=json.dumps(payload),
                              capture_output=True,text=True,check=True,timeout=15)
        expected=json.loads(result.stdout)
        model=br.Coverage(p,xyz)
        for key,path in paths.items():
            with self.subTest(path=key):
                np.testing.assert_allclose(model.probe(br.apply(p["beam"],path),editor=True),expected[key],
                                           rtol=1.e-12,atol=1.e-12)

    def test_live_comparison_and_limits(self):
        p=fixture([[-13,0,0],[13,0,0],[-13,26,0]])
        g=geo.make_native([61]*3,[2.]*3,[-60.]*3)
        grid=dict(spacing_mm="native")
        original=br.screen(p,g,grid)
        result=br.screen(p,g,grid,editor=True)
        self.assertEqual(result["current"],"xz24")
        self.assertEqual(result["selected"],original["selected"])
        self.assertEqual([r["targets"] for r in result["paths"]],[r["targets"] for r in original["paths"]])
        self.assertIsNone(result["note"])
        self.assertNotIn("sites",result)
        # A custom path must not replace the 24-direction reference.
        p["beam"].update(mode="sweep",arcs=[["YZ",80,-200,-20,-20,1]])
        snapshot=deepcopy(p)
        custom=br.screen(p,g,grid,editor=True)
        self.assertEqual(snapshot,p)
        self.assertEqual(custom["current"],"current")
        self.assertEqual(custom["paths"][:-1],result["paths"])
        self.assertEqual(br.apply(p["beam"],custom["paths"][-1]["path"]),p["beam"])
        with self.assertRaisesRegex(ValueError,"24 向"):br.screen(p,g,grid)
        p["beam"]["arcs"][0][4]=20
        unavailable=br.screen(p,g,grid,editor=True)
        self.assertIsNone(unavailable["current"])
        self.assertIn("仅比较模板",unavailable["note"])
        self.assertEqual(unavailable["paths"],result["paths"])
        with self.assertRaisesRegex(ValueError,"上限"):
            br.screen(p,g,dict(spacing_mm=[.1]*3),editor=True)
        with self.assertRaisesRegex(ValueError,"计分格中心"):
            br.screen(p,g,dict(spacing_mm=[70]*3),editor=True)
        with self.assertRaisesRegex(ValueError,"布球"):
            br.screen(fixture([]),g,grid,editor=True)
        with self.assertRaisesRegex(ValueError,"未完整计分"):
            br.screen(p,g,dict(spacing_mm="native",bounds_rel_mm=[[-14,14],[-31,31],[-6,6]]),editor=True)
        with patch.object(br,"monotonic",side_effect=[0,21]):
            with self.assertRaisesRegex(ValueError,"20 秒上限"):
                br.screen(p,g,grid,editor=True)

    def test_target_local_neighbours_and_no_unmeasured_axis(self):
        p=fixture([[-13,0,0],[13,0,0],[-13,26,0],[0,0,-13],[0,0,13],[30,20,0]],[0,0,0,1,1,2])
        old=deepcopy(p)
        g=geo.make_native([61]*3,[2.]*3,[-60.]*3)
        report=br.screen(p,g,dict(spacing_mm="native"))
        self.assertEqual(p,old)
        pairs=[(s["owner"],s["a"],s["b"]) for s in report["sites"] if s["kind"]=="midpoint"]
        self.assertEqual(pairs,[(0,1,2),(0,1,3),(1,4,5)])
        for row in report["paths"]:
            a,b,c=row["targets"]
            self.assertEqual(set(a["directions"]),{"X","Y"})
            self.assertEqual(set(b["directions"]),{"Z"})
            self.assertIsNone(b["direction_gap"])
            self.assertIsNone(c["mid_over_core_p90"])
            self.assertEqual(c["neighbours"],0)
        p=fixture([[-13,0,0],[13,0,0]])
        self.assertEqual(br.screen(p,g,dict(spacing_mm="native"))["selected"],["xz24"])
        with self.assertRaisesRegex(ValueError,"完整计分"):
            br.screen(p,g,dict(spacing_mm="native",bounds_rel_mm=[[-14.,14.],[-10.,10.],[-10.,10.]]))

    def test_standalone_archives_and_same_budget(self):
        with tempfile.TemporaryDirectory() as tmp:
            source=Path(tmp)/"fixture"
            output=Path(tmp)/"directions"
            queue_bench.make(source)
            original=st.read(source/export.MARKER)["config"]
            def hashes():
                return {p:st.sha(p) for p in (source/"cases").rglob("*") if p.is_file()} | {
                    source/export.MARKER:st.sha(source/export.MARKER)}
            saved=hashes()
            with self.assertRaises(ValueError):export.prepare(source,source/"wrong")
            result=export.prepare(source,output)
            with self.assertRaises(ValueError):export.prepare(source,output)
            self.assertEqual(saved,hashes())
            self.assertEqual(result,st.read(output/"screen.json"))
            self.assertEqual(result["selected"],["xz24","orthogonal","even30"])
            self.assertEqual(len(result["sites"]),33+66)
            rows={r["id"]:r for r in result["paths"]}
            self.assertFalse(rows["xz24"]["rank"]["eligible"])
            self.assertGreater(rows["even30"]["rank"]["penalties"][0]["peak_loss"],0.)
            self.assertLess(rows["orthogonal"]["targets"][0]["direction_gap"],
                            rows["xz24"]["targets"][0]["direction_gap"])
            self.assertEqual(len(result["arms"]),3)
            baseline=None
            for item,header in zip(result["arms"],[b"0 0 0",b"3 3 0",b"4 30 0"]):
                root=output/item["folder"]
                marker=root/export.MARKER
                self.assertEqual(st.sha(marker),item["marker_sha256"])
                cfg=st.read(marker)["config"]
                self.assertEqual(cfg,st.validated(cfg,root/"cases"))
                self.assertEqual(st.ct_acceleration(cfg),"fast-grouped")
                self.assertEqual(st.segment_plan(cfg),[100,100])
                self.assertEqual(st.photons_per_packet(cfg["points"])*cfg["packets"],2_059_200)
                self.assertEqual(lm.digest(cfg),item["request_sha256"])
                ctx=layout_design.Context(root/"cases"/export.CASE)
                layout_store.require_snapshot(ctx,cfg)
                record=dict(config=cfg,geometry=ctx.g,grid=cfg["scoring"]["grid"],units="µGy/10⁶")
                if baseline is None:baseline=record
                else:beam_pair.matched(baseline,record)
                wire=lm.source_text(cfg["plan"])
                self.assertEqual(hashlib.sha256(wire).hexdigest(),item["source_table_sha256"])
                self.assertEqual(wire.splitlines()[33],header)
                self.assertEqual(set(wire.splitlines()[:33]),{b"10 10 1"})
                self.assertFalse(list((root/"results").iterdir()))
                rest={k:v for k,v in cfg.items() if k not in ("plan","plan_sha256","point_targets")}
                self.assertEqual(rest,dict(original,seed=263307101,packets=200,flight="grouped"))


if __name__=="__main__":unittest.main()
