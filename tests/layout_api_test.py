"""Round-trip from an unplanned synthetic DICOM CT to published beam snapshots."""
from __future__ import annotations

import base64
import copy
import json
from pathlib import Path
import sys
import tempfile
import unittest
import zlib

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
import anatomy
import beam_model
import geometry as geo
import import_case
import layout_api as api
import layout_model as lm
import records
import server
import settings as st
import study_regions
import synthetic_rois
import workbench


class Editor(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp=tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.root=Path(tmp.name).absolute()
        paths=synthetic_rois.create(cls.root/"inputs")
        cls.fcsv=paths.pop("landmarks").read_text(encoding="utf-8")
        cls.key,created,count=import_case.prepare(cls.root,image=str(paths["image"]),
            roi=paths["roi"],targets=paths["targets"],organs=paths["organs"])
        assert created and not count
        cls.app=workbench.Studio(cls.root)
        cls.addClassCleanup(setattr,cls.app,"layout_slices",None)
        cls.ctx=api.context(cls.app,cls.key)

    def call(self,op,**data):
        result=server.change(self.app,"layout",dict(action=op,case_id=self.key,**data))
        return json.loads(json.dumps(result,allow_nan=False))

    def test_empty_and_slices(self):
        self.assertEqual(self.app.case(self.key)["points"],[])
        with self.assertRaises(ValueError):st.validated(st.example(self.app.cases,self.key),self.app.cases)
        p=self.call("new")
        self.assertFalse(p["review"]["valid"])
        self.assertEqual(p["plan"]["spheres"],[])
        with self.assertRaises(ValueError):self.call("save",plan=p["plan"])
        scene=self.call("scene")
        self.assertEqual([v["name"] for v in scene["targets"]],["GTV-A","GTV-B"])
        self.assertTrue(zlib.decompress(base64.b64decode(scene["body"])))
        g=self.ctx.g
        index=[25,19,18]
        views=self.call("slices",index=index)["planes"]
        raw=np.fromfile(self.ctx.case/"scan.i16","<i2").reshape(geo.shape(g))
        preview=self.call("preview")
        self.assertNotIn("body",preview)
        self.assertEqual([o["name"] for o in preview["organs"]],["Central","Distant","Edge"])
        items=self.ctx.meta["structures"]["items"]
        self.assertEqual(len(scene["volume"]),len(items)+1)
        for i,desc in enumerate(scene["volume"]):
            block=api.view(self.app,self.ctx,part=i)
            self.assertEqual(len(block),desc["size"])
            self.assertTrue(block.readonly)
            self.assertEqual(st.sha(self.ctx.case/("scan.i16" if not i else f"roi-{i-1:04d}.bits")),desc["sha256"])
            self.assertEqual(bytes(block),(self.ctx.case/("scan.i16" if not i else f"roi-{i-1:04d}.bits")).read_bytes())
            del block
        for invalid in (-1,len(scene["volume"]),False):
            with self.assertRaises(ValueError):api.view(self.app,self.ctx,part=invalid)
        for a,plane in zip((2,1,0),views):
            def unpack(data):return zlib.decompress(base64.b64decode(data))
            self.assertEqual(unpack(plane["hu"]),np.take(raw,index[a],axis=a).T.tobytes())
            for i,encoded in enumerate(plane["masks"]):
                mask=api.structures.read_mask(self.ctx.case,g,items[i])
                expected=np.take(mask,index[a],axis=a).T
                self.assertEqual(unpack(encoded),np.packbits(expected,bitorder="little").tobytes())
        with self.assertRaises(ValueError):self.call("slices",index=[-1,0,0])
        with self.assertRaises(ValueError):self.call("new",extra="xxx")

    def test_running_is_read_only(self):
        self.app.active={"state":"running"}
        try:
            self.assertTrue(self.call("preview")["targets"])
            self.assertEqual(len(self.call("slices",index=[12,12,12])["planes"]),3)
            with self.assertRaisesRegex(ValueError,"仅可浏览"):self.call("new")
            with self.assertRaisesRegex(ValueError,"仅可浏览"):self.call("screen",plan={},grid={})
        finally:
            self.app.active=None

    def test_screen_is_local_and_read_only(self):
        p=self.call("new")["plan"]
        grid=dict(spacing_mm="native")
        with self.assertRaisesRegex(ValueError,"至少一个"):
            self.call("screen",plan=p,grid=grid)
        text=self.fcsv.replace(",P3,,",",P3,GTV=GTV-B,").replace(",P4,,",",P4,GTV=GTV-B,")
        p=self.call("import",plan=p,owner=0,text=text,system="fcsv")["plan"]
        p["beam"].update(mode="vectors",directions=[[1,2,3,1],[0,-1,0,3]],
                         spectrum=[[100,.2],[500,1.2]],fluence="area")
        p["spheres"][0]["beam_mm"]=5.
        saved=self.call("save",plan=p)["plan"]
        p=copy.deepcopy(saved)
        p["spheres"][1]["beam_mm"]=8.
        p["spheres"][3]["beam_mm"]=11.
        before=copy.deepcopy(p)
        catalog=self.call("catalog")
        coarse=self.call("screen",plan=p,grid=grid)["screen"]
        self.assertIsNone(coarse["current"])
        self.assertIn("current",coarse["missing"])
        self.assertIn("球核未命中",coarse["note"])
        screen=self.call("screen",plan=p,grid=dict(spacing_mm=[2,2,2]))["screen"]
        self.assertEqual(screen["current"],"current")
        self.assertEqual(screen["beam_mm"],[5.,11.])
        self.assertEqual([(s["owner"],s["cores"],s["neighbours"]) for s in screen["paths"][0]["targets"]],
                         [(0,2,1),(1,2,1)])
        self.assertTrue(all(t["direction_gap"] is None for r in screen["paths"] for t in r["targets"]))
        self.assertTrue(all("spectrum" not in r["path"] and "diameter_mm" not in r["path"] for r in screen["paths"]))
        self.assertNotIn("center_mm",json.dumps(screen))
        self.assertEqual(p,before)
        self.assertEqual(self.call("catalog"),catalog)
        self.assertEqual(self.call("load",id=saved["id"],revision=saved["revision"])["plan"],saved)
        with self.assertRaisesRegex(ValueError,"参数"):
            self.call("screen",plan=p,grid=grid,save=True)
        with self.assertRaisesRegex(ValueError,"未完整计分"):
            self.call("screen",plan=p,grid=dict(spacing_mm="native",bounds_rel_mm=[[-10,10]]*3))
        with api._SCREEN_LOCK:
            with self.assertRaisesRegex(ValueError,"正在运行|在运行"):
                self.call("screen",plan=p,grid=grid)
        p["spheres"][0]["center_mm"]=[999.,0.,0.]
        with self.assertRaisesRegex(ValueError,"靶区"):
            self.call("screen",plan=p,grid=grid)

    def test_import_coordinates_and_version(self):
        p=self.call("new")["plan"]
        # FCSV without hints goes to the active GTV. Explicit names override it.
        text=self.fcsv.replace(",P3,,",",P3,GTV=GTV-B,").replace(",P4,,",",P4,GTV=GTV-B,")
        a=self.call("import",plan=p,owner=0,text=text,system="fcsv")
        self.assertTrue(a["review"]["valid"],a["review"])
        plan=a["plan"]
        self.assertEqual([b["target"] for b in plan["spheres"]],[0,0,1,1])
        self.assertTrue(all(b["locked"] for b in plan["spheres"]))
        self.assertEqual(plan["spheres"][0]["center_mm"],[-45.,0.,0.])
        for system,value in (("fcsv",text.replace("LPS","RAS")),("relative",text),
                             ("lps","-1,-2"),("relative","x,y,z\nnan,0,0")):
            with self.assertRaises(ValueError):self.call("import",plan=p,owner=0,text=value,system=system)
        plan["beam"].update(mode="vectors",directions=[[1,2,3,.25],[0,-1,0,.75]],
                            spectrum=[[100,.2],[500,1.2]],fluence="area")
        plan["spheres"][0]["beam_mm"]=5.
        a=self.call("save",plan=plan)
        self.assertEqual([b["weight"] for b in a["review"]["balls"]],[1,4,4,4])
        saved=a["plan"]
        self.assertEqual(saved["revision"],1)
        self.assertEqual(beam_model.spectrum_bytes(saved),b"energy_kev,weight\n100,1\n500,6\n")
        cfg=lm.configure(dict(st.BASE,scoring=dict(grid=dict(spacing_mm="native"))),saved)
        # Browser JSON round-trips exact integer-valued floats as ints.
        browser=json.loads(json.dumps(cfg),parse_float=lambda s:int(float(s)) if float(s).is_integer() else float(s))
        canonical=api.restored(self.app,browser)
        self.assertEqual(st.validated(canonical,self.app.cases)["plan_sha256"],lm.digest(saved))
        self.assertEqual(beam_model.source_table(saved).decode().splitlines()[-3:],
                         ["2 2 0","1 2 3 1","0 -1 0 3"])
        browser["plan"]["beam"]["linked"]=False
        with self.assertRaises(ValueError):api.restored(self.app,browser)
        saved["name"]="版本二"
        latest=self.call("save",plan=saved)["plan"]
        self.assertEqual(latest["revision"],2)
        copy2=self.call("copy",name="副本",plan=saved)["plan"]
        self.assertNotEqual(copy2["id"],latest["id"])
        self.assertGreaterEqual(len(self.call("catalog")["items"]),3)
        self.assertNotEqual(self.call("load",id=latest["id"],revision=1)["plan"]["name"],latest["name"])

    def test_generation_and_per_ball_weights(self):
        p=self.call("new")["plan"]
        updated=self.call("import",plan=p,owner=0,system="relative",
                          text="x,y,z,diameter_mm,beam_mm,weight\n-30,0,0,8,7,2\n")["plan"]
        updated["beam"]["fluence"]="custom"
        updated["targets"][0].update(kind="hcp",spacing_mm=16.,count=7)
        results=self.call("generate",plan=updated,owner=0)
        self.assertTrue(results["review"]["valid"])
        self.assertEqual(results["review"]["generation"]["locked"],1)
        self.assertEqual(results["plan"]["spheres"][0],updated["spheres"][0])
        self.assertEqual(results["review"]["balls"][0]["weight"],2)
        self.assertEqual(results["review"]["balls"][0]["beam_mm"],7.)
        self.assertEqual(results["review"]["balls"][0]["diameter_mm"],8.)
        v=self.call("save",plan=results["plan"])["plan"]
        cfg=lm.configure(dict(st.BASE,scoring=dict(grid=dict(spacing_mm="native"))),v)
        ctx=study_regions.Context(self.app.cases,st.validated(cfg,self.app.cases))
        self.assertIsNotNone(ctx.group("midpoint",0))
        self.assertIsNone(ctx.group("midpoint",1))

    def test_tilted_weighted_snapshot(self):
        p=self.call("new")["plan"]
        p=self.call("import",plan=p,owner=0,system="relative",
                    text="x,y,z,diameter_mm,beam_mm,weight\n-30,0,0,8,7,2\n")["plan"]
        p["beam"].update(mode="sweep",arcs=[["XZ",350,20,0,0,3],["XY",22,-360,-45,45,1]],
                         angular_weights=[[1,2,0,1],[]],tilts=[[30,45],[-10,170]])
        saved=self.call("save",plan=p)["plan"]
        self.assertEqual(saved["beam"],p["beam"])
        payload=lm.configure(dict(st.BASE,scoring=dict(grid=dict(spacing_mm="native"))),saved)
        config=st.validated(api.restored(self.app,payload),self.app.cases)
        self.assertEqual(config["plan_sha256"],lm.digest(saved))
        self.assertEqual(lm.source_text(config["plan"]).splitlines()[1:],[
            b"4 4 0",b"0 350 5 0 0 3 30 45",b"0 355 5 0 0 6 30 45",
            b"0 5 5 0 0 3 30 45",b"1 22 -360 -45 45 4 -10 170"])
        changed=copy.deepcopy(saved)
        changed["beam"]["angular_weights"][0]=[4,3,2,1]
        newer=self.call("save",plan=changed)["plan"]
        self.assertNotEqual(lm.digest(saved),lm.digest(newer))
        self.assertEqual(self.call("load",id=saved["id"],revision=1)["plan"],saved)
        payload["plan"]["beam"]["tilts"][0][0]=-22
        with self.assertRaises(ValueError):api.restored(self.app,payload)


class HistoricalViews(unittest.TestCase):
    def test_legacy_mask_and_relative_grid(self):
        from types import SimpleNamespace
        with tempfile.TemporaryDirectory() as tmp:
            cases=Path(tmp)
            case=cases/"ct01"
            case.mkdir()
            g=geo.make_legacy(6)
            with (case/"scan.i16").open("wb") as f:f.truncate(2*geo.count(g))
            bits=np.zeros(geo.mask_bytes(g),dtype="u1")
            i=(150*300+150)*300+150
            bits[i>>3]=1<<(i&7)
            bits.tofile(case/"gtv.bits")
            hashes={name:st.sha(case/name) for name in ("scan.i16","gtv.bits")}
            st.write(case/"case.json",dict(grid_mm=6,hashes=hashes))
            entry=dict(digest=st.sha(case/"case.json"))
            app=SimpleNamespace(cases=cases,case=lambda key:entry)
            try:
                scene=api.action(app,dict(case_id=case.name,action="preview"))
                self.assertEqual(scene["geometry"]["kind"],geo.KIND_LEGACY)
                self.assertEqual(scene["targets"][0]["center"],[.5,.5,.5])
                result=api.action(app,dict(case_id=case.name,action="slices",index=[150]*3))
                for p in result["planes"]:
                    self.assertEqual(len(p["masks"]),1)
                    packed=zlib.decompress(base64.b64decode(p["masks"][0]))
                    self.assertEqual(packed[(150*300+150)>>3],64)
                with self.assertRaises(ValueError):api.action(app,dict(case_id=case.name,action="new"))
            finally:
                app.layout_slices=None


class SourceOptions(unittest.TestCase):
    def test_continuous_arc_program(self):
        b=dict(beam_model.default(),mode="sweep",
               arcs=[["XZ",7.5,360,-60,60,.5],["XY",0,-180,5,5,1.5],["YZ",30,10,-90,90,1]])
        beam_model.validate(b)
        self.assertEqual(beam_model.directions(b),0)
        p=dict(beam=b,spheres=[dict(target=0,diameter_mm=10,beam_mm=None)])
        self.assertEqual(beam_model.source_table(p),
          b"10 10 1\n3 3 0\n0 7.5 360 -60 60 1\n1 0 -180 5 5 3\n2 30 10 -90 90 2\n")
        for index,value in ((0,"ZX"),(1,361),(2,0),(2,-361),(3,-91),(4,91),(4,-61),
                            (4,float("nan")),(5,0),(5,False)):
            row=b["arcs"][0].copy()
            row[index]=value
            with self.subTest(row=row),self.assertRaises(ValueError):
                beam_model.validate(dict(b,arcs=[row]))
        for patch in (dict(arcs=[]),dict(arcs=b["arcs"]*11),dict(mode="preset"),
                      dict(directions=[[1,0,0,1]])):
            with self.assertRaises(ValueError):beam_model.validate(dict(b,**patch))
        with self.assertRaises(ValueError):beam_model.validate(dict(beam_model.default(),mode="sweep"))

    def test_weights_and_rejections(self):
        self.assertEqual(beam_model.weights([.25,.375,.625]),[2,3,5])
        self.assertEqual(beam_model.weights([.4,.6,2]),[2,3,10])
        for items in ([0],[-.1],[True],[.25,float("inf")],[1,1.e-14]):
            with self.assertRaises(ValueError):beam_model.weights(items)
        for kw in (dict(spectrum=[[1500,1]]),dict(spectrum=[[500,1],[500,1]]),
                   dict(spectrum=[[20,1],[1500,1]]),dict(spectrum=[[25.,1],[10000,1]]),
                   dict(spectrum=[[25,1],[10001,1]]),dict(count=721),dict(offset_deg=361),
                   dict(mode="vectors",directions=[[0,0,0,1]]),dict(mode="vectors",directions=[]),
                   dict(directions=[[0,0,1,1]]),dict(preset="custom"),dict(fluence="unknown")):
            with self.subTest(kw=kw):
                with self.assertRaises(ValueError):beam_model.validate(dict(beam_model.default(),**kw))
