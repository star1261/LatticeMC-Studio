"""Opt-in synthetic RTPLAN → local water lab → WSL → browser round trip.

Requires the normal desktop runtime and LATTICE_TEST_BROWSER. The isolated
profile, generated CT, RTPLAN and water outputs are temporary. No patient
directory or path provided by the browser is used.
"""
from __future__ import annotations

import argparse
import base64
import os
from pathlib import Path
import sys
import tempfile
import threading
import time

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
import ct_view_browser as chrome
import dicom_folder
import import_case
import roi_picker
import rt_water_report
import server
import synthetic_hospital as example
import workbench


def static_fixture(app):
    """A separable mathematical field, for sampling and chart tests only."""
    import numpy as np
    import records
    import rt_delivery
    import rt_machine
    import rt_water_native
    import settings
    root = app.linac.parent/records.identifier()
    (root/"cpu").mkdir(parents=True)
    path = root/"cpu/energy.f64"
    s = (np.arange(120)+.5)*2.5-150.
    x, y, z = np.meshgrid(s, s, s, indexing="ij", sparse=True)
    field = 1.e-4*np.exp(-((x/49)**8+(z/35)**8))*(1.-np.exp(-(y+150.)/6))*np.exp(-(y+150.)/170)
    field.astype("<f8").tofile(path)
    delivery = rt_delivery.Delivery(rt_machine.example_plan(), 1, 3, "6mv").summary
    cfg = dict(format=rt_water_native.FORMAT, seed=101, engine="cpu", photons=96000, spectrum="6mv",
               rays_sha256="f"*64)
    item = dict(arm="cpu", verified=96000, deposit_mev=float(field.sum()), peak_mev=float(field.max()),
                grid_sha256=settings.sha(path), kev_per_transmitted=float(field.sum()/96),
                total_rse=None, transport_s=.01)
    data = dict(id=root.name, identity=dict(demo=True, fixture=True), delivery=delivery, request=cfg,
                results=dict(cpu=item), counts=[96000], grid=dict(n=120, pitch_mm=2.5, half_mm=150,
                order="XYZ, Z-fastest", units="MeV", dtype="<f8", centre="virtual-isocentre"))
    rt_water_report.save(root, data)
    return root.name


def run(engine="gpu", capture=None, *, preview_only=False):
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        base = Path(tmp)
        src = example.create(base/"synthetic")
        pair, = dicom_folder.discover(src).choices
        primary, targets, organs = roi_picker.suggest(pair.entries)
        import_case.prepare(base/"data", image=src, structure=pair.structure.path, selection=pair,
                            roi=primary, targets=targets, organs=organs)
        app = workbench.Studio(base/"data")
        app.environment["state"] = "ready"
        if preview_only:
            static_key = static_fixture(app)
        with server.LocalServer(app) as http:
            thread = threading.Thread(target=http.serve_forever, daemon=True)
            thread.start()
            try:
                with chrome.browser(os.environ["LATTICE_TEST_BROWSER"], base, 1440, 960) as send:
                    def js(expr):
                        return chrome.evaluate(send, expr)

                    def wait(expr, timeout=25):
                        end = time.monotonic()+timeout
                        while time.monotonic() < end:
                            if js(expr):
                                return
                            if issue := js("window.faults?.[0]||(!document.getElementById('wlError')?.hidden"
                                           "&&document.getElementById('wlError')?.textContent)"):
                                raise RuntimeError(issue)
                            time.sleep(.1)
                        raise RuntimeError((expr, app.linac.status()))

                    def snapshot(name):
                        if capture:
                            raw = send("Page.captureScreenshot", format="png")
                            (capture/(name+".png")).write_bytes(base64.b64decode(raw["data"]))

                    send("Page.enable")
                    send("Page.addScriptToEvaluateOnNewDocument", source=(
                        "window.faults=[];addEventListener('error',e=>faults.push(e.message));"
                        "addEventListener('unhandledrejection',e=>faults.push(e.reason.message));"
                        "window.wel=k=>document.getElementById('wl'+k);"
                        "window.chooseWater=(k,v)=>{wel(k).value=v;wel(k).dispatchEvent(new Event('change'));};"))
                    send("Page.navigate", url=http.url+"#hospital")
                    wait("document.getElementById('rtWater')?.hidden===false")
                    js("document.getElementById('rtWater').click()")
                    wait("wel('Run').disabled===false&&wel('MU').textContent==='275'")
                    assert js("[...wel('Engine').options].map(o=>o.value).join(',')==='gpu,cpu'")
                    if preview_only:
                        assert js("wel('Hint').textContent.includes('分次或射束范围不同')")
                        # Exercise the local reviewer and its two downloads without any disk
                        # writes from the browser or modification to the active delivery.
                        js("""window.hr=k=>document.getElementById('hr'+k);
                           window.hrFiles={};window.hrClick=HTMLAnchorElement.prototype.click;
                           HTMLAnchorElement.prototype.click=function(){
                             if(!this.download.startsWith('LatticeMC-head-'))return hrClick.call(this);
                             const name=this.download;
                             fetch(this.href).then(r=>r.text()).then(s=>{hrFiles[name]=s});
                           };
                           window.hrImport=s=>{const d=new DataTransfer();
                             d.items.add(new File([s],'model.json',{type:'application/json'}));
                             hr('File').files=d.files;hr('File').dispatchEvent(new Event('change'));};
                           wel('Review').click()""")
                        wait("document.getElementById('headReview').open&&hr('Save').disabled")
                        js("hr('Example').click()")
                        wait("!hr('Content').hidden&&!hr('Save').disabled")
                        assert js("hr('Stages').children.length===9&&hr('Status').textContent.includes('合成示例')")
                        assert js("!!hr('Stages').querySelector('[data-key=dynamic][data-state=failed]')")
                        assert js("hr('Rows').textContent.includes('超限')&&hr('Limit').textContent.includes('未启用')")
                        snapshot("review")
                        js("hr('Stages').lastElementChild.click()")
                        assert js("hr('Missing').textContent.includes('全程')&&hr('Missing').textContent.includes('单次')")
                        js("hr('Save').click()")
                        wait("Object.keys(hrFiles).length===1")
                        assert js("JSON.parse(Object.values(hrFiles)[0]).absolute_patient_dose===false")
                        js("hr('Template').click()")
                        wait("!!hrFiles['LatticeMC-head-synthetic-template.json']")
                        js("hrImport('invalid-json')")
                        wait("hr('Status').classList.contains('problem')")
                        assert js("hr('Save').disabled&&hr('Content').hidden&&hr('Rows').childElementCount===0")
                        js("hrImport(hrFiles['LatticeMC-head-synthetic-template.json'])")
                        wait("!hr('Content').hidden&&!hr('Save').disabled")
                        assert js("hr('Rows').textContent.includes('超限')&&hr('Status').textContent.includes('合成示例')")
                        js("HTMLAnchorElement.prototype.click=hrClick;hr('Close').click()")
                        wait("!document.getElementById('headReview').open&&hr('Save').disabled")
                        assert js("wel('MU').textContent==='275'&&!wel('Run').disabled")
                        for mode in ("cpu","gpu"):
                            js("chooseWater('Engine','"+mode+"')")
                            assert js("wel('Engine').value==='"+mode+"'&&!wel('Run').disabled")
                        wait("wel('History').options.length===2")
                        js("chooseWater('History','"+static_key+"')")
                        wait("!wel('Results').hidden&&!wel('Profiles').disabled")
                        js("window.wp=k=>document.getElementById('wp'+k);wel('Profiles').click()")
                        wait("!wp('View').hidden&&!wp('Csv').disabled")
                        assert js("wp('Axis').value==='depth'&&wp('DepthBox').hidden&&wp('Status').textContent.includes('850 mm')")
                        assert js("wp('Point').textContent.includes('100%')")
                        snapshot("depth")
                        js("wp('Axis').value='u';wp('Axis').dispatchEvent(new Event('change'))")
                        assert js("!wp('DepthBox').hidden&&wp('Point').textContent.startsWith('0 mm')")
                        js("wp('Depth').value='0.1';wp('Depth').dispatchEvent(new Event('change'))")
                        wait("wp('Status').classList.contains('problem')&&wp('Csv').disabled&&wp('View').hidden")
                        js("wp('Depth').value='50';wp('Depth').dispatchEvent(new Event('change'))")
                        wait("!wp('Csv').disabled&&!wp('View').hidden&&wp('Status').textContent.includes('中心点')")
                        snapshot("transverse")
                        js("wp('Close').click();wel('SourceTab').click()")
                        assert app.linac.status()["task"] is None and not app.history and not app.active
                        assert not js("window.faults.length")
                        print("PASS water preview with only GPU and CPU, no submitted job")
                        return
                    if engine=="both":
                        # Explicit compatibility probe only. Emulate the retired client in this
                        # throwaway test page without exposing that choice on the application.
                        js("wel('Engine').add(new Option('旧版对照请求','both'))")
                    js("chooseWater('Photons','96000');chooseWater('Engine','"+engine+"')")
                    assert js("wel('Engine').value==='"+engine+"'")
                    snapshot("source")
                    js("wel('Run').click()")
                    wait("!wel('Cancel').hidden")
                    wait("!wel('Results').hidden&&!wel('Grid').disabled&&wel('Value').textContent.includes('MeV')", 200)
                    snapshot("results")
                    js("""window.wp=k=>document.getElementById('wp'+k);
                       window.wpFiles={};window.wpClick=HTMLAnchorElement.prototype.click;
                       HTMLAnchorElement.prototype.click=function(){
                         if(!this.download.includes('-profiles.'))return wpClick.call(this);
                         const name=this.download.split('.').pop();
                         fetch(this.href).then(r=>r.text()).then(s=>{wpFiles[name]=s});
                       };
                       wel('Profiles').click()""")
                    wait("!wp('View').hidden&&!wp('Csv').disabled")
                    assert js("wp('Axis').value==='X'&&wp('DepthBox').hidden&&wp('Status').textContent.includes('等中心')")
                    js("wp('Axis').value='Y';wp('Axis').dispatchEvent(new Event('change'));"
                       "wp('Sample').value='0';wp('Sample').dispatchEvent(new Event('input'))")
                    assert js("wp('Point').textContent.includes('-148.75 mm')")
                    snapshot("profiles")
                    js("wp('Csv').click();wp('Json').click()")
                    wait("!!wpFiles.csv&&!!wpFiles.json")
                    assert js(r"wpFiles.csv.trim().split('\n').length===361")
                    assert js("JSON.parse(wpFiles.json).grid_sha256.length===64&&"
                              "JSON.parse(wpFiles.json).arm===wel('Arm').value")
                    js("HTMLAnchorElement.prototype.click=wpClick;wp('Close').click()")
                    wait("!document.getElementById('waterProfiles').open")
                    js("document.querySelector('#wlSlices canvas').dispatchEvent(new WheelEvent('wheel',{deltaY:1}))")
                    assert js("document.querySelector('#wlSlices input').value==='61'")
                    if engine == "both":
                        js("chooseWater('Arm','cpu')")
                        wait("!wel('Grid').disabled&&wel('Diff').textContent.includes('GPU')")
                    job = app.linac.status()["task"]
                    meta = rt_water_report.load(app.linac.parent/job["result"], verify_grids=True)
                    assert not meta["identity"]["demo"] and meta["delivery"]["mu"] == 275
                    assert sum(meta["counts"]) == 96000 and meta["counts"][1] == 0
                    assert not list(app.linac.parent.rglob("*.rays"))
                    print("verified", meta["results"], flush=True)
                    js("wel('SourceTab').click();wel('Run').click()")
                    wait("wel('Status').textContent.includes('复用')&&!wel('Results').hidden", 90)
                    assert app.linac.status()["task"]["result"] == job["result"]
                    js("wel('Close').click()")
                    wait("!document.getElementById('waterLab').open")
                    assert not app.history and not app.active
                    assert not js("window.faults.length")
                    print("Verified reuse and isolation from patient jobs.", flush=True)
            finally:
                http.shutdown()
                thread.join()
                if app.linac.worker:
                    app.linac.worker.join(240)
                app.layout_slices = None


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine", choices=("cpu", "gpu", "both"), default="gpu")
    parser.add_argument("--preview-only",action="store_true",help="Open the synthetic plan without starting transport")
    args=parser.parse_args()
    run(args.engine,preview_only=args.preview_only)
