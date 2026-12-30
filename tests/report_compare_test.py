"""Report comparison with deterministic arrays. No particle simulation or patient data."""
from __future__ import annotations

import csv
import io
import os
from pathlib import Path
import sys
import tempfile
import threading
import time
from types import SimpleNamespace
import unittest
import zlib

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import ct_view_browser as browser
import dicom_folder
import import_case
import records
import report_data
import roi_picker
import rt_api
import server
import settings as st
import study_measure
import study_profiles
import study_regions
import study_report
import synthetic_hospital as example


KEY = "20260225-200000-aaaaaaaa"


def create(base, *, multiple=False, attach=True):
    src = example.create(base/"source")
    if not attach:
        (src/"RD").unlink()
    else:
        # +9 mm displacement from the peaks at -18 and +18 in the simulation.
        rd = example.dose(src/"RD")
        x = 9*(np.arange(17)-8)
        peak = np.exp(-.5*((np.abs(x-9)-18)/7)**2)
        rd.PixelData = np.broadcast_to(200+3500*peak, (9, 15, 17)).astype("<u2").tobytes()
        rd.save_as(src/"RD", enforce_file_format=True)
    if multiple:
        example.plan(src/"RP2", name="second").save_as(src/"RP2", enforce_file_format=True)
        example.dose(src/"RD2", name="relative", rp="second", relative=True).save_as(
            src/"RD2", enforce_file_format=True)
    pair, = dicom_folder.discover(src).choices
    primary, targets, organs = roi_picker.suggest(pair.entries)
    name, _, _ = import_case.prepare(base/"data", image=src, structure=pair.structure.path,
                                     landmarks=src.parent/"multi.fcsv", selection=pair, roi=primary,
                                     targets=targets, organs=organs)
    return base/"data"/"cases"/name


def fixture(case, root, engine="pair", grid=None):
    root.mkdir()
    scoring = dict(grid=grid or dict(spacing_mm="native"), storage="compact")
    cfg = st.validated(dict(st.example(case.parent, case.name), packets=100, threads=1,
                            engine=engine, scoring=scoring), case.parent)
    ctx = study_regions.Context(case.parent, cfg)
    x = ctx.axes[0][:, None, None]
    fields, devices, signals = {}, {}, {}
    for arm in st.modes(cfg):
        values = .02+.17*np.exp(-.5*((np.abs(x)-18)/7)**2)
        if arm == "cpu":
            values = .6*values
        field = np.broadcast_to(values, ctx.shape).astype("<f4").ravel()
        field[0] = 0.
        field.tofile(root/(arm+".f32"))
        fields[arm] = field
        devices[arm] = dict(dose_max=float(field.max()), scored_mev=0., unscored_mev=0., transport_s=0.)
        energies = [r.total(ctx.grams, field)/study_measure.factor(cfg) for r in ctx.regions]
        signals[arm] = np.tile(energies, (2, 1))
    locations, ratios = study_measure.readings(ctx, signals, fields)
    record = dict(config=cfg, grid=ctx.spec, geometry=ctx.g, devices=devices, locations=locations,
                  ratios=ratios, cost=ctx.cost, storage=ctx.mode, paired=engine == "pair",
                  units="µGy / 10⁶ incident photons", status=study_measure.status(ctx, signals, 1))
    record["profiles"] = study_profiles.compute(record, fields, ctx.grams)
    return study_report.Images(root, case.parent, record)


def query(view, action, **args):
    defaults = dict(id=KEY, digest=view.digest, arm=st.modes(view.record["config"])[0])
    return report_data.query(view, dict(defaults, action=action) | args)


def reference(view):
    plan, = query(view, "catalog")["plans"]
    return dict(bundle=plan["bundle"], plan=plan["plan"], dose=0, sha=plan["doses"][0]["sha"])


class CompareData(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)
        cls.addClassCleanup(cls.directory.cleanup)
        cls.base = Path(cls.directory.name)
        cls.case = create(cls.base)
        cls.view = fixture(cls.case, cls.base/"both")

    def test_native_planes_masks_and_arms(self):
        v = self.view
        ref = reference(v)
        self.assertEqual(len(query(v, "dose", **ref)), 9*15*17*2)
        self.assertNotIn("source", str(rt_api.plan_list(v)))
        for a, axis in enumerate(["yz", "xz", "xy"]):
            cell = v.shape[a]//2
            data = zlib.decompress(v.bytes(axis, cell, detail=True))
            block = np.take(v.dose[0], cell, axis=a)
            for j in range(2):
                plane = np.frombuffer(data, "<f4", block.size, j*4*block.size)
                np.testing.assert_array_equal(plane, np.take(v.dose[j], cell, axis=a).T.ravel())
        for arm, j in [("gpu", 0), ("cpu", 1)]:
            xs = query(v, "sample", start=[-18, 0, 0], end=[18, 0, 0], steps=6, arm=arm)["samples"]
            np.testing.assert_array_equal(xs, v.dose[j][27:34, 22, 19])
        for item in v.record["locations"]:
            if item["role"] not in ("target_union", "GTV", "OAR"):
                continue
            data = query(v, "dvh", roi=item["index"], **ref)
            self.assertTrue(data["study"]["full"])
            other = data["hospital"]
            if item["label"] in ("Distant", "Edge"):
                self.assertFalse(other["full"])
                self.assertIsNone(other["dxx"])
                self.assertEqual(other["covered"] == 0, item["label"] == "Edge")
                self.assertEqual(other["dvh"] is None, item["label"] == "Edge")
            else:
                self.assertTrue(other["full"])
                self.assertEqual(other["dvh"][0], 100.)
                self.assertGreaterEqual(other["dxx"]["D2"], other["dxx"]["D95"])

    def test_local_independent_grid_no_padding(self):
        grid = dict(spacing_mm=[5., 7., 9.], bounds_rel_mm=[[-48., 49.], [-49., 49.], [-50., 50.]])
        v = fixture(self.case, self.base/"local", "cpu", grid)
        samples = query(v, "sample", start=[-49., 0, 0], end=[50., 0, 0], steps=99)["samples"]
        self.assertIsNone(samples[0])
        self.assertIsNotNone(samples[1])
        self.assertEqual(samples[-3], float(v.dose[0][-1, 7, 5]))
        self.assertEqual(samples[-2:], [None, None])
        data = query(v, "dvh", roi=0, **reference(v))
        self.assertFalse(data["study"]["full"])
        self.assertIsNone(data["study"]["dxx"])
        self.assertTrue(data["hospital"]["full"])
        self.assertGreater(data["study"]["covered"], 0)
        common = data["common"]
        self.assertTrue(common["shape_only"])
        self.assertEqual(common["covered"], data["study"]["covered"])
        self.assertEqual(common["study"]["covered"], common["hospital"]["covered"])
        self.assertFalse(common["hospital"]["full"])
        self.assertIsNone(common["hospital"]["dxx"])

    def test_reject_stale_or_unrelated_data(self):
        v = self.view
        ref = reference(v)
        for bad in [dict(sha="0"*64), dict(bundle="../"), dict(plan=True), dict(dose=-1),
                    dict(arm="other"), dict(digest=None), dict(path="ignore")]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                query(v, "dose", **(ref | bad))
        for roi in [False, -1, len(v.record["locations"])-1]:
            with self.assertRaises(ValueError):
                query(v, "dvh", roi=roi, **ref)
        for steps in [0, -1, True, 32769]:
            with self.assertRaises(ValueError):
                query(v, "sample", start=[1, 0, 0], end=[0, 0, 0], steps=steps)
        with self.assertRaises(ValueError):
            query(v, "sample", start=[1e10, 0, 0], end=[0, 0, 0], steps=3)


INIT = r"""
window.errors=[];
addEventListener('error',e=>errors.push(e.message));
addEventListener('unhandledrejection',e=>errors.push(e.reason.message));
window.$=id=>document.getElementById(id);
window.q=s=>document.querySelector(s);
window.qa=s=>Array.from(document.querySelectorAll(s));
window.grab={};
const createURL=URL.createObjectURL;
URL.createObjectURL=b=>{window.exported=b;return createURL.call(URL,b)};
HTMLAnchorElement.prototype.click=function(){
 const name=this.download;exported.text().then(data=>grab[name]=data);
};
window.waitFor=async(test,name)=>{
 for(let i=0;i<300;i++){
   if(errors.length)throw Error(errors.join(' '));
   if(test())return;
   await new Promise(ok=>setTimeout(ok,25));
 }
 throw Error(name+' '+$('problem')?.textContent+' '+$('compareStatus')?.textContent);
};
window.ensure=(v,name)=>{if(!v)throw Error(name)};
window.show=async action=>{
 const old=+document.body.dataset.ready;
 action();await waitFor(()=>+document.body.dataset.ready>old,'refresh');
};
window.change=(id,value,event='change')=>{
 $(id).value=value;$(id).dispatchEvent(new Event(event));
};
window.act=(el,t,x,y,extra={})=>{
 if(t==='click'){
   act(el,'pointerdown',x,y,extra);act(el,'pointerup',x,y,extra);
 }
 const r=el.getBoundingClientRect();
 el.dispatchEvent(new PointerEvent(t,{isPrimary:true,pointerId:1,bubbles:true,button:0,
    clientX:r.left+x*r.width,clientY:r.top+y*r.height,...extra}));
};
window.drag=(selector,mode,x0,x1,y=.5)=>{
 q('#mouseMode [data-tool='+mode+']').click();
 const c=q(selector);
 act(c,'pointerdown',x0,y);act(c,'pointermove',x1,y);act(c,'pointerup',x1,y);
};
window.pixels=()=>qa('.pane canvas').map(c=>c.toDataURL());
window.values=()=>qa('.pane .probe').map(el=>el.textContent).join('|');
"""

GEOMETRY = r"""(async()=>{
 await waitFor(()=>document.body.dataset.ready&&!$('beamCover').hidden,'geometry available');
 await show(()=>$('beamCover').click());
 ensure(qa('.pane').length===2&&q('.rt.beam .probe')&&!q('.beam .probe').textContent.includes('Gy'),'geometry units');
 ensure($('dualDVH').hidden&&$('reference').hidden&&$('beamInfoLine').textContent.includes('XZ'),'separate source');
 const initial=q('.pane .probe').textContent;
 await show(()=>$('beamNext').click());
 ensure($('beamAngle').value==='0'&&$('beamInfoLine').textContent.includes('传播 LPS'),'angle selection');
 ensure(q('.pane .probe').textContent===initial,'full MC retained');
 await show(()=>$('beamPrev').click());
 ensure($('beamAngle').value==='23','angle rewind');
 await show(()=>$('beamReset').click());
 await show(()=>change('beamSpot','0'));
 ensure($('beamInfoLine').textContent.includes('1 球'),'one sphere selected');
 await show(()=>q('#axis [data-axis="0"]').click());
 ensure(qa('.pane input').every(el=>el.value===q('.pane input').value),'linked geometry plane');
 const mc=pixels()[0],centre=$('readout').textContent;
 await show(()=>change('beamPreset','six'));
 ensure(q('.beam strong').textContent.includes('候选')&&$('beamInfoLine').textContent.includes('未重算'),'candidate label');
 ensure($('beamSpot').value==='0'&&$('beamAngle').length===7&&pixels()[0]===mc,'candidate changed simulation');
 $('screenPaths').click();
 await waitFor(()=>$('screenResults').open,'screen results');
 ensure(qa('#screenTable tbody tr').length===BeamPaths.catalog.length+1,'path rows');
 const before=$('screenTable').innerText,profile=$('profileReading').textContent,readout=values();
 await show(()=>change('doseScale','sqrt'));
 await show(()=>$('resetScale').click());
 await show(()=>$('smooth').click());
 ensure($('screenTable').innerText===before&&$('profileReading').textContent===profile&&
    $('readout').textContent===centre,'screen depends on dose scale or contours');
 await show(()=>$('hospitalScale').click());
 await show(()=>$('smooth').click());
 ensure(values()===readout&&pixels()[0]===mc,'original scale mismatch');
 await show(()=>$('beamRestore').click());
 ensure(!$('beamInfoLine').textContent.includes('未重算')&&$('beamAngle').length===25,'restore original path');
 await show(()=>$('beamPlay').click());
 await show(()=>$('three').click());
 ensure($('beamPlay').textContent==='回放'&&$('beamTools').hidden&&qa('.pane').length===3,'stop when hidden');
 ensure(!errors.length,'geometry script errors');
})()"""

DIRECT = r"""(async()=>{
 await waitFor(()=>q('.beam .probe')?.textContent,'direct geometry review');
 ensure($('reference').hidden&&!$('compare').disabled&&$('dualDVH').hidden,'no premature hospital layer');
 ensure(window.readDoses===0,'skip RT dose download');
 $('compare').click();
 await waitFor(()=>q('.rt .probe')?.textContent.includes(' Gy'),'lazy hospital dose');
 ensure(window.readDoses===1&&!$('reference').hidden&&!$('dualDVH').hidden,'single dose download');
})()"""

PAIRED = r"""(async()=>{
 await waitFor(()=>q('.rt .probe')?.textContent.includes('Gy'),'pair');
 ensure($('arm').length===2&&$('reference').length===2,'two engines, one hospital plan');
 ensure(!reportPeakPairs([0,7,2,0]).length&&!reportPeakPairs([8,0,8]).length,'single and endpoints');
 ensure(!reportPeakPairs([0,8,2,null,2,7,0]).length,'no pair across a gap');
 ensure(reportPeakPairs([0,2,0,2,0])[0].ratio===null,'zero valley');
 const p=reportPeakPairs([0,4,4,4,1,6,0])[0];
 ensure(p.a===2&&p.v===4&&p.b===5&&p.ratio===5,'plateau and PVDR');
 ensure(reportPairChoices([p],[{a:4,b:7}]).length===2,'distant peaks kept separate');
 const base=values(),original=pixels();
 ensure(base.includes('低于阈值')&&base.includes('µGy')&&base.includes(' Gy'),'units and threshold');
 await show(()=>$('beamCover').click());
 const geo=pixels();
 ensure(geo[0]===original[0]&&geo[1]!==original[1],'MC canvas unchanged');
 await show(()=>change('doseLow',0,'input'));
 ensure(pixels()[1]===geo[1],'coverage independent of dose threshold');
 await show(()=>$('iso').click());
 ensure(pixels()[1]===geo[1],'isodose lines excluded from geometry');
 await show(()=>{$('iso').click();change('doseLow',20,'input')});
 await show(()=>$('compare').click());
 ensure(base===values()&&pixels().every((s,i)=>s===original[i]),'RT dose restored');
 $('grow').click();
 ensure($('zoomText').textContent==='125%'&&pixels().every((s,i)=>s!==original[i]),'linked zoom');
 const zoom=pixels();drag('.rt canvas','pan',.52,.43);
 ensure(pixels().every((s,i)=>s!==zoom[i]),'linked pan');
 $('fit').click();ensure(pixels().every((s,i)=>s===original[i]),'fit');
 await show(()=>{change('window','custom');change('ctWidth',1000,'input');change('ctLevel',220,'input')});
 ensure(pixels().every((s,i)=>s!==original[i])&&values()===base,'linked W/L');
 await show(()=>$('hospitalScale').click());
 ensure(pixels().every((s,i)=>s===original[i]),'restore');
 await show(()=>change('doseLow',1,'input'));
 ensure(pixels().every((s,i)=>s!==original[i])&&!values().includes('低于阈值'),'show low values');
 await show(()=>$('iso').click());
 ensure(!$('isoNames').hidden&&qa('#isoNames b').length===4,'isodoses');
 await show(()=>q('#axis [data-axis="1"]').click());
 ensure(qa('.pane span').every(el=>el.textContent===q('.pane span').textContent),'matched coronal');
 await show(()=>q('#axis [data-axis="2"]').click());
 await show(()=>{for(let i=0;i<12;i++)q('.rt canvas').dispatchEvent(new WheelEvent('wheel',{deltaY:-120}))});
 ensure(qa('.pane input').every(e=>+e.value===31)&&q('.rt .probe').textContent==='未覆盖','fast scroll');
 await show(()=>{const s=q('.pane input');s.value=19;s.oninput()});
 ensure(qa('.pane input').every(e=>+e.value===19),'linked slider');
 await show(()=>{q('#mouseMode [data-tool=point]').click();act(q('.rt canvas'),'click',.5,.5)});
 ensure(values()!==base&&values().includes('µGy')&&values().includes(' Gy'),'both probes');
 drag('.rt canvas','line',.25,.75);
 await waitFor(()=>!$('downloadPath').disabled,'profile samples');
 ensure(qa('#pathGraph path').length===2&&qa('#pathGraph circle').length===6,'paired peaks');
 ensure($('pathStats').textContent.includes('PVDR')&&$('pathStats').textContent.includes('偏移'),'markers');
 change('pathIndex',0,'input');
 ensure($('pathProbe').textContent.includes('未覆盖'),'no interpolation outside reference');
 $('downloadPath').click();$('dualDVH').click();
 await waitFor(()=>!$('downloadDVH').disabled,'complete DVH');
 ensure(!$('dualGraphs').classList.contains('split')&&qa('#dualGraphs path').length===2,'DVH overlay');
 $('downloadDVH').click();
 const distant=qa('#dualROI option').find(o=>o.text==='Distant');
 change('dualROI',distant.value);
 await waitFor(()=>$('dualStats').children.length,'partial DVH');
 ensure($('dualGraphs').classList.contains('split')&&qa('#dualGraphs svg').length===2,'partial separate');
 ensure(qa('#dualStats tbody tr')[1].textContent.includes('部分'),'coverage label');
 ensure($('commonDVH')?.textContent.includes('共同覆盖区'),'shared coverage offered');
 $('commonDVH').click();
 ensure(!$('dualGraphs').classList.contains('split')&&qa('#dualGraphs path').length===2,'shared overlay');
 const shared=qa('#dualStats tbody tr');
 ensure(shared[0].cells[2].textContent===shared[1].cells[2].textContent&&
     shared[0].cells[3].textContent===shared[1].cells[3].textContent,'same CT cells');
 $('commonDVH').click();
 ensure($('dualGraphs').classList.contains('split'),'restore separate curves');
 const old=values();
 await show(()=>change('arm','cpu'));
 await waitFor(()=>!$('downloadPath').disabled&&!$('downloadDVH').disabled,'CPU refresh');
 ensure(q('.pane strong').textContent.includes('Geant4')&&values()!==old,'CPU readout');
 ensure(q('#pathBox .keyStudy').textContent.includes('Geant4'),'overlay refreshed');
 await show(()=>$('three').click());
 ensure(qa('.pane').length===3&&$('dualBox').hidden&&$('dualDVH').hidden,'three views');
 await show(()=>$('compare').click());
 ensure(qa('.pane').length===2,'return to linked comparison');
 await waitFor(()=>Object.keys(grab).length===2,'exports');
 const result={...grab};
 delete grab['LatticeMC-profile.csv'];
 change('quickProfile','2');
 await waitFor(()=>!$('downloadPath').disabled&&$('pathTitle').textContent.includes('Z'),'Z profile');
 ensure(q('#axis [data-axis="1"]').getAttribute('aria-pressed')==='true','select in-plane direction');
 $('downloadPath').click();
 await waitFor(()=>grab['LatticeMC-profile.csv'],'direction CSV');
 result.axis=grab['LatticeMC-profile.csv'];delete grab['LatticeMC-profile.csv'];
 $('clearPath').click();
 ensure($('pathBox').hidden&&$('quickProfile').value==='','clear profile');
 $('comparePair').click();
 await waitFor(()=>!$('downloadPath').disabled&&$('pathTitle').textContent.includes('近邻'),'linked pair');
 ensure(qa('#pathGraph path').length===2&&$('pathHint').textContent.includes('归档'),'archived trace');
 change('pathIndex',0,'input');
 $('downloadPath').click();
 await waitFor(()=>grab['LatticeMC-profile.csv'],'archived CSV');
 result.pair=grab['LatticeMC-profile.csv'];
 ensure(!errors.length&&!$('problem').textContent,'clean render');
 return result;
})()"""

SELECT = r"""(async()=>{
 await waitFor(()=>$('reference')?.length===3&&document.body.dataset.ready,'manual plan selection');
 ensure($('reference').value===''&&$('compare').disabled&&qa('.pane').length===3,'no silent selection');
 const abs=qa('#reference option').find(o=>o.text.endsWith('Gy')).value;
 const rel=qa('#reference option').find(o=>o.text.endsWith('相对值')).value;
 change('reference',abs);change('reference',rel);
 await waitFor(()=>q('.rt .probe')?.textContent.includes('相对值'),'relative plan');
 ensure(!q('.rt .probe').textContent.includes('Gy'),'no fake Gy');
 change('reference',abs);
 await waitFor(()=>q('.rt .probe')?.textContent.includes(' Gy'),'absolute plan');
 ensure(q('.pane strong').textContent.includes('Geant4')&&$('arm').hidden,'CPU only');
 await show(()=>act(q('.rt canvas'),'click',.67,.5));
 ensure(q('.pane .probe').textContent==='未计分'&&q('.rt .probe').textContent.includes(' Gy'),'local extent');
 drag('.pane canvas','line',.2,.8);
 await waitFor(()=>!$('downloadPath').disabled,'independent grid profile');
 $('downloadPath').click();
 await waitFor(()=>Object.keys(grab).length===1,'local export');
 change('reference','');
 await waitFor(()=>$('compare').disabled&&qa('.pane').length===3,'clear selection');
 ensure(!errors.length&&!$('problem').textContent,'clean render');
 return grab['LatticeMC-profile.csv'];
})()"""


@unittest.skipUnless(os.environ.get("LATTICE_TEST_BROWSER"), "Set LATTICE_TEST_BROWSER for Chromium")
class ReportBrowser(unittest.TestCase):
    def test_weighted_path_export(self):
        import layout_design
        import layout_model
        import layout_store
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            base=Path(tmp)
            case=create(base)
            root=base/"paths"
            view=fixture(case,root,"cpu")
            rec=view.record
            ctx=layout_design.Context(case)
            plan=layout_model.initial(case.name,ctx.meta,ctx.sha)
            plan["beam"].update(mode="sweep",arcs=[["XZ",350,20,0,0,1],["XY",23,-90,-15,25,3]],
                                tilts=[[30,45],[-10,47]],angular_weights=[[1,2,0,1],[]])
            plan=layout_store.save(ctx,plan)
            rec["config"]=layout_model.configure(rec["config"],plan)
            counts=[0]*288
            counts[0],counts[72],counts[144],counts[221]=10,20,10,120
            # Synthetic partial ledger for the UI only, no transport.
            rec["devices"]["cpu"].update(photons=320,beam_sampling=dict(photons=160,counts=counts))
            html=root/"paths.html"
            html.write_bytes(study_report.make(root,case.parent,rec))
            with browser.browser(os.environ["LATTICE_TEST_BROWSER"],base,1400,900) as send:
                send("Page.enable")
                send("Page.addScriptToEvaluateOnNewDocument",source=INIT)
                send("Page.navigate",url=html.as_uri())
                for _ in range(200):
                    if browser.evaluate(send,"document.body?.dataset.ready"):break
                    time.sleep(.03)
                text=browser.evaluate(send,r"""(async()=>{
                  ensure($('samplingStatus').textContent.includes('部分分段'),'partial proof');
                  ensure(qa('#samplingTable tbody tr').length===2,'per-arc shares');
                  ensure(q('#samplingTable tbody tr').textContent.includes('25%'),'share denominator');
                  $('samplingCsv').click();
                  await waitFor(()=>grab['beam-sampling.csv'],'sampling CSV');
                  await show(()=>$('beamCover').click());
                  ensure($('beamAngle').length===3,'do not present sectors as whole arcs');
                  await show(()=>change('beamAngle','0'));
                  ensure($('beamInfoLine').textContent.includes('3 个有效区间'),'disabled sector');
                  $('screenPaths').click();
                  await waitFor(()=>$('screenResults').open,'screen');
                  $('screenCsv').click();
                  await waitFor(()=>grab['beam-geometry.csv'],'geometry CSV');
                  return grab;
                })()""")
            rows=list(csv.DictReader(io.StringIO(text["beam-sampling.csv"])))
            self.assertEqual(len(rows),120)
            self.assertAlmostEqual(sum(float(r["nominal_fraction"]) for r in rows),1.)
            self.assertEqual(sum(int(r["observed_photons"]) for r in rows),160)
            stopped=[r for r in rows if r["path"]=="1" and r["sector"]=="3"]
            self.assertEqual(len(stopped),12)
            self.assertTrue(all(r["observed_photons"]=="0" and r["nominal_fraction"]=="0" for r in stopped))
            self.assertTrue(all(r["total_photons"]=="320" and r["audited_photons"]=="160" for r in rows))
            screen=list(csv.DictReader(io.StringIO(text["beam-geometry.csv"])))
            self.assertTrue({"original","xz","xz120","even30","sphere"}<={r["path"] for r in screen})

    def test_archive_and_read_only_views(self):
        import layout_report

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            base = Path(tmp)
            jobs = {}
            for i, engine in enumerate(["pair", "cpu", "gpu"]):
                src = base/engine
                src.mkdir()
                case = create(src, multiple=i == 1, attach=i != 2)
                grid = dict(spacing_mm=[5., 7., 9.], bounds_rel_mm=[[-48., 49.], [-49., 49.], [-50., 50.]])
                key = KEY[:-1]+str(i)
                root = base/key
                view = fixture(case, root, engine, grid if i == 1 else None)
                jobs[key] = root, view
                if i == 0:
                    archive = root/"report.html"
                    archive.write_bytes(study_report.make(root, case.parent, view.record))
                    digest = view.digest
                    before = st.sha(archive)
                    st.write(root/records.RECEIPT, dict(files={"report.html": before}))
            app = SimpleNamespace(cases=case.parent, tick=lambda: None, completed=lambda k: jobs[k][0])
            with server.LocalServer(app) as http:
                # Deterministic fields replace transport, not the request or display paths.
                http.view.resolve = jobs.__getitem__
                worker = threading.Thread(target=http.serve_forever, daemon=True)
                worker.start()
                try:
                    with browser.browser(os.environ["LATTICE_TEST_BROWSER"], base, 1420, 900) as send:
                        send("Page.enable")
                        send("Page.addScriptToEvaluateOnNewDocument", source=INIT)

                        def js(expr):
                            reply = send("Runtime.evaluate", expression=expr, awaitPromise=True, returnByValue=True)
                            if "exceptionDetails" in reply:
                                self.fail(str(reply["exceptionDetails"])[:600])
                            return reply["result"].get("value")

                        def load(url):
                            send("Page.navigate", url=url)
                            start = time.monotonic()
                            while not js("document.readyState==='complete'&&location.href===" + repr(url)):
                                self.assertLess(time.monotonic()-start, 15)
                                time.sleep(.03)

                        load(archive.as_uri())
                        self.assertEqual(js(layout_report.SCENARIO.replace("@MEASUREMENT@", digest)), "legacy")
                        self.assertTrue(js("$('reference').hidden&&qa('.pane').length===3&&!errors.length"))
                        js(GEOMETRY)
                        a, b, c = [http.url+"results/"+key+"/" for key in jobs]
                        send("Page.addScriptToEvaluateOnNewDocument", source=r"""
                          window.readDoses=0;
                          const realFetch=window.fetch;
                          window.fetch=(url,opt)=>{
                            if(opt?.body&&JSON.parse(opt.body).action==='dose')window.readDoses++;
                            return realFetch(url,opt);
                          };""")
                        load(a+"comparison.html#beams")
                        js(DIRECT)
                        load(a+"report.html")
                        exports = js(PAIRED)
                        trace = list(csv.DictReader(io.StringIO(exports["LatticeMC-profile.csv"])))
                        shifts = [float(r["Hospital_minus_simulation_mm"]) for r in trace
                                  if r["Hospital_minus_simulation_mm"]]
                        self.assertEqual(len(shifts), 3)
                        np.testing.assert_allclose(shifts, 9, atol=.26)
                        self.assertEqual(trace[0]["RTDOSE_Gy"], "")
                        self.assertEqual(trace[0]["Measurement_sha256"], digest)
                        self.assertEqual(trace[0]["Simulation_arm"], "gpu")
                        dvh = list(csv.DictReader(io.StringIO(exports["LatticeMC-DVH.csv"])))
                        self.assertEqual(len(dvh), 402)
                        self.assertEqual({r["Unit"] for r in dvh}, {"uGy_per_1e6", "Gy"})
                        self.assertTrue(all(r["Full_coverage"] == "1" for r in dvh))
                        axis = list(csv.DictReader(io.StringIO(exports["axis"])))
                        self.assertEqual({r["Profile_kind"] for r in axis}, {"Z"})
                        self.assertEqual(len({r["X_LPS_mm"] for r in axis}), 1)
                        self.assertEqual(len({r["Y_LPS_mm"] for r in axis}), 1)
                        self.assertGreater(float(axis[-1]["Z_LPS_mm"]), float(axis[0]["Z_LPS_mm"]))
                        pair = list(csv.DictReader(io.StringIO(exports["pair"])))
                        original = next(iter(jobs.values()))[1].record["profiles"]["pairs"][0]["arms"]["cpu"]
                        self.assertEqual([float(r["Simulation_uGy_per_1e6"]) for r in pair], original["dose"])
                        self.assertEqual([float(r["Simulation_PVDR"]) for r in pair if r["Simulation_PVDR"]],
                                         [original["pvdr"]])
                        load(b+"comparison.html")
                        local = list(csv.DictReader(io.StringIO(js(SELECT))))
                        self.assertTrue(any(not r["Simulation_pct"] and r["RTDOSE_pct"] for r in local))
                        self.assertTrue(any(r["Simulation_pct"] and r["RTDOSE_pct"] for r in local))
                        load(c+"comparison.html")
                        js("waitFor(()=>document.body.dataset.ready&&qa('.pane').length===3,'no RT dose')")
                        self.assertTrue(js("$('mode').hidden&&$('reference').hidden&&!errors.length"))
                        js(GEOMETRY)
                        self.assertEqual(st.sha(archive), before)
                finally:
                    http.shutdown()
                    worker.join()
