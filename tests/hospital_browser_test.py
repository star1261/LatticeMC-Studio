"""Optional loopback integration check using only generated DICOM objects."""
import os
from pathlib import Path
import sys
import tempfile
import threading
import time
import unittest

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
import ct_view_browser as chrome
import dicom_folder
import import_case
import roi_picker
import server
import synthetic_hospital as example
import workbench


SCENARIO = r"""(async()=>{
  const $=name=>document.getElementById(name);
  const check=(x,msg)=>{if(!x)throw Error(msg);};
  const wait=async(fn,msg)=>{
    for(let i=0;i<200;i++){
      if(window.faults?.length)throw Error(window.faults[0]);
      if(fn())return;
      await new Promise(ok=>setTimeout(ok,40));
    }
    throw Error(msg+' '+$('rtNotice').textContent);
  };
  const set=(name,value,event='change')=>{
    const el=$(name);el.value=value;el.dispatchEvent(new Event(event,{bubbles:true}));
  };
  const click=id=>{check(!$(id).disabled,id+' disabled');$(id).click();};
  await wait(()=>$('lpGrid')?.dataset.source==='volume'&&!$('rtOpen').hidden,'CT and hospital');
  const original=$('lpView0'),loc=$('lpPosition').textContent;
  await wait(()=>$('rtMetrics').children.length===7&&$('rtValue').textContent==='21.72 Gy','full DVH and centre dose');
  check($('rtBeam').length===2&&!$('rtMotion').hidden,'two beam types');
  check($('rtFrame').textContent.endsWith('1 / 4')&&$('rtSegment').textContent.includes('55 MU'),'MU');
  check(!$('rtFootprint').disabled&&$('rtFootprint').checked&&$('rtAxis').checked,'aperture controls');
  await wait(()=>$('rtGeometry').textContent.includes('野内'),'projected isocentre');
  check($('rtDetails').textContent.includes('源点 LPS'),'source details');
  const previous=$('rtValue').textContent;
  click('rtFootprint');click('rtAxis');
  check(!$('rtFootprint').checked&&!$('rtAxis').checked&&$('rtValue').textContent===previous,'independent dose');
  click('rtFootprint');click('rtAxis');
  check(getComputedStyle(document.querySelector('.configuration')).display==='none','simulation hidden');
  click('rtNext');
  check($('rtSegment').textContent.includes('未出束'),'zero weight move');
  click('rtNext');
  check($('rtGantry').textContent.startsWith('1°')&&$('rtMu').textContent.includes('55 / 275'),'angle wrap');
  set('rtBeam',1);
  check($('rtBank').value==='0'&&$('rtBank').selectedOptions[0].textContent==='MLCY','MLCY');
  await wait(()=>$('rtGeometry').textContent.includes('左 → 右'),'patient entry side');
  check($('rtMu').textContent.includes('123 MU'),'MU reference by beam number');
  click('rtWater');
  await wait(()=>$('waterLab').open&&!$('wlRun').disabled,'validated water selection');
  check($('wlPlan').value==='1'&&$('wlBeam').value==='3'&&$('wlMU').textContent==='123','water beam by number');
  check($('wlHead').textContent.includes('MLCY'),'MLCY geometry');
  set('wlBeam','');
  await wait(()=>$('wlMU').textContent==='398'&&!$('wlRun').disabled,'water group MU');
  check($('wlView').length===2&&$('wlOff').textContent==='2','both zero MU moves');
  set('wlSlider',1.5,'input');
  check($('wlExposure').textContent.includes('停束'),'zero interval');
  set('wlSlider',0.5,'input');
  check($('wlExposure').textContent.includes('354.5'),'interpolated angle');
  click('wlPlay');
  await wait(()=>$('wlPlay').textContent==='暂停'&&Number($('wlSlider').value)>.55,'moving leaves');
  click('wlPlay');click('wlClose');
  check($('rtMu').textContent.includes('123 MU')&&$('rtValue').textContent===previous,'read-only review preserved');
  click('rtPlay');
  await wait(()=>$('rtIndex').value==='3'&&$('rtPlay').textContent==='播放','playback');
  set('rtBev','opening');
  await wait(()=>$('rtOpening').textContent.includes('2 个出束段')&&$('lpCaption3').textContent.includes('0–100%'),'integral');
  set('rtBev','3d');
  await wait(()=>$('lpView3').parentElement.querySelector('.lp-tile-name').textContent==='三维视图','3D return');
  set('rtBev','field');
  set('rtRegion',3);
  await wait(()=>$('rtCoverage').textContent.includes('仅已覆盖部分')&&$('rtMetrics').children.length===3,'partial DVH');
  set('rtRegion',4);
  await wait(()=>$('rtMetrics').textContent.includes('未被剂量网格覆盖'),'absent coverage');
  check($('rtExport').disabled,'uncovered export');
  set('rtRegion',0);
  click('rtLineTab');
  await wait(()=>$('rtMetrics').children.length===2&&!$('rtExport').disabled,'profile');
  click('rtLines');
  set('rtOpacity',0,'input');
  set('rtThreshold',50,'input');
  check($('rtValue').textContent==='21.72 Gy','display does not alter measured value');
  const doseBefore=$('rtValue').textContent;
  $('lpView0').dispatchEvent(new WheelEvent('wheel',{deltaY:-1,cancelable:true}));
  await wait(()=>$('rtValue').textContent!==doseBefore,'scroll update');
  check($('rtValue').textContent==='26.72 Gy','nonuniform frame update');
  click('rtIso');
  await wait(()=>$('rtValue').textContent===doseBefore,'isocentre');
  check(document.documentElement.scrollWidth<=innerWidth&&$('rtPanel').scrollWidth<=$('rtPanel').clientWidth+1,'overflow');
  click('rtClose');
  await wait(()=>$('rtPanel').hidden&&$('lpPosition').textContent===loc,'restore original view');
  check($('lpView0')===original&&$('lpGrid').dataset.source==='volume','CT buffer reused');
  click('rtOpen');
  await wait(()=>$('rtMotion').hidden===false,'second open');
  click('openPlan');
  await wait(()=>$('planDialog').open&&!$('lpWork').inert,'editor');
  check(!HospitalReview.active()&&$('rtPanel').hidden,'editor isolation');
  check(!window.faults?.length,'no browser errors');
  return true;
})()"""


class BrowserDiagnostics(unittest.TestCase):
    def test_browser_error_without_object_description(self):
        def failure(*args,**kwargs):
            return {"result":{},"exceptionDetails":{"text":"Execution context was destroyed"}}
        with self.assertRaisesRegex(ValueError,"Execution context was destroyed"):
            chrome.evaluate(failure,"1")


@unittest.skipUnless(os.environ.get("LATTICE_TEST_BROWSER"), "Set LATTICE_TEST_BROWSER for Chromium")
class HospitalBrowser(unittest.TestCase):
    def test_shared_ct_and_qa(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            base = Path(tmp)
            src = example.create(base/"source")
            pair, = dicom_folder.discover(src).choices
            primary, targets, organs = roi_picker.suggest(pair.entries)
            import_case.prepare(base/"data", image=src, structure=pair.structure.path, selection=pair,
                                roi=primary, targets=targets, organs=organs)
            app = workbench.Studio(base/"data")
            app.environment.update(state="ready")
            attempted = []
            app.run = attempted.append
            with server.LocalServer(app) as http:
                thread = threading.Thread(target=http.serve_forever, daemon=True)
                thread.start()
                try:
                    with chrome.browser(os.environ["LATTICE_TEST_BROWSER"], base, 1366, 870) as send:
                        send("Page.enable")
                        send("Page.addScriptToEvaluateOnNewDocument", source=(
                            "window.faults=[];addEventListener('error',e=>faults.push(e.message));"
                            "addEventListener('unhandledrejection',e=>faults.push(e.reason.message))"))
                        send("Page.navigate", url=http.url+"#hospital")
                        for _ in range(150):
                            if chrome.evaluate(send, "document.readyState==='complete' && !!document.getElementById('rtOpen')"):
                                break
                            time.sleep(.04)
                        else:
                            self.fail("Hospital workbench did not finish loading")
                        # Keep the pending scenario reachable for the entire
                        # asynchronous CDP call, including during browser GC.
                        self.assertTrue(chrome.evaluate(send, "window.qaScenario="+SCENARIO))
                finally:
                    http.shutdown()
                    thread.join()
                    app.layout_slices = None
            self.assertFalse(attempted)
