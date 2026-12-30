"""Exercise the installed UI against an algebra-only fixture without launching a simulation."""
import os
from pathlib import Path
import sys
import tempfile
import threading
import time
import unittest
from unittest.mock import patch

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
import ct_view_browser as chrome
import influence_fixture as f
import server


SETUP=r"""(()=>{
  const $=id=>document.getElementById(id);
  const check=(condition,label)=>{if(!condition)throw Error(label);};
  const wait=async(cond,label)=>{
    for(let i=0;i<275;i++){
      if(faults.length)throw Error(String(faults[0]));
      if(cond())return;
      await new Promise(next=>setTimeout(next,40));
    }
    throw Error(label+' '+$('ifMessage').textContent+' '+$('lpStatus').textContent);
  };
  const click=key=>{
    const b=typeof key==='string'?$(key):key;
    check(b&&b.getClientRects().length&&!b.disabled&&!b.closest('[inert]'),'disabled or hidden '+key);
    b.click();
  };
  const text=(id,v)=>$(id).textContent.includes(v);
  const press=(id,v)=>click([...$(id).querySelectorAll('button')].find(b=>b.textContent===v));
  const set=(id,v)=>{$(id).value=v;$(id).dispatchEvent(new Event('input',{bubbles:true}));};
  const ready=()=>!$('ifInspect').disabled;
  const fit=()=>{
    const d=$('influenceDialog');check(d.open&&d.scrollWidth<=d.clientWidth+1,'overflow');
    check($('ifContent').scrollWidth<=$('ifContent').clientWidth+1,'content');
  };
  window.qa={$,check,wait,click,text,press,set,ready,fit};
})()"""
STEPS=[
("setup",r"""
  await wait(()=>$('lpGrid')?.dataset.source==='volume'&&!$('openPlan').disabled,'shared CT');
  if(!$('openPlan').getClientRects().length)click(document.querySelector('#flowNav [data-stage=plan]'));
  await wait(()=>$('openPlan').getClientRects().length,'plan step');
  click('openPlan');await wait(()=>$('planDialog').open&&!$('lpWork').inert,'editor');
  await wait(()=>!$('lpLoad').disabled,'history');
  check($('flowImport').inert&&$('treeCases').inert&&$('appHeader').inert,'lock case switching');
  check($('lpVersions').open&&$('lpHistory').length===1&&!$('lpImportBox').open,
    'show an existing version when there is no applied plan and keep import collapsed');
  click($('lpVersions').querySelector('summary'));
  check(!$('lpVersions').open,'can collapse saved plans');
  click($('lpVersions').querySelector('summary'));
  check($('lpVersions').open,'reopen saved plans');
  click('lpLoad');await wait(()=>text('lpStamp','v1')&&!$('lpWork').inert,'load saved');
  check($('lpLocked').checked,'first sphere lock retained');
  click(document.querySelector('#lpTabs [data-tab=source]'));
  check(!$('lpVersions').open&&$('lpActiveName').textContent===$('lpName').value,'current plan selected');
  check(!$('lpResearch').open,'research tools initially collapsed');
  click($('lpResearch').querySelector('summary'));
  click('lpOptimize');await wait(()=>$('influenceDialog').open&&ready(),'open optimizer');
  check($('ifSphere').length===3&&$('ifOrgans').children.length===3,'locks and OAR');
  click(document.querySelector('#ifOrgans [data-avoid="2"]'));
  click('ifInspect');await wait(()=>$('ifMessage').dataset.error==='true'&&ready(),'reject collision');
  check(text('ifMessage','Central'),'reject exact obstacle');
  click(document.querySelector('#ifOrgans [data-avoid="2"]'));
  set('ifSeed',999999989);set('ifSegments',4);
  click('ifInspect');await wait(()=>text('ifActions','复用缓存并筛选')&&ready(),'cost');
  fit();
"""),
("screen",r"""
  press('ifActions','复用缓存并筛选');
  await wait(()=>text('ifActions','准备独立复算')&&ready(),'review');
  check(text('ifContent','GTV-A')&&text('ifContent','GTV-B')&&text('ifContent','Distant'),'separate targets and organs');
  fit();
"""),
("queue",r"""
  press('ifActions','准备独立复算');await wait(ready,'preview controls');set('ifRepeat',4);press('ifActions','另存并预览');
  await wait(()=>text('ifActions','登记到批量实验')&&ready(),'preview');
  check(text('ifContent','3,840,000'),'physical count');
  press('ifActions','登记到批量实验');await wait(()=>text('ifActions','打开批量实验')&&ready(),'registered');
  check(document.querySelector('#ifActions a').href.includes('experiments.html#'),'queue link');
  fit();
"""),
("geometry",r"""
  press('ifActions','返回结果');await wait(ready,'review controls');click('ifMove');click('ifInspect');
  await wait(()=>text('ifContent','写入草稿')&&ready(),'geometry');
  fit();
"""),
("undo",r"""
  press('ifContent','写入草稿');
  await wait(()=>!$('influenceDialog').open&&!$('lpWork').inert&&!$('lpUndo').disabled,'draft');
  click('lpUndo');await wait(()=>!$('lpWork').inert,'undo');
  click(document.querySelector('#lpTabs [data-tab=source]'));
  if(!$('lpResearch').open)click($('lpResearch').querySelector('summary'));
  click('lpOptimize');
  await wait(()=>$('influenceDialog').open&&ready()&&!$('ifPrevious').hidden,'reopen');
  click('ifPrevious');await wait(()=>text('ifActions','另存并载入副本')&&ready(),'previous');
  press('ifActions','另存并载入副本');
  await wait(()=>!$('influenceDialog').open&&!$('lpWork').inert&&text('lpHistory','待复算'),'load copy');
  check($('lpHistory').length===2&&$('lpName').value.includes('待复算'),'one copy');
  check(!faults.length,'browser faults');
""")]


def run(base,snapshot=lambda name,send:None,width=1366,height=870):
    app,ctx,plan,params=f.create(base)
    space=f.regions.Space(ctx.case,plan,params["selected"],[],0)
    f.fabricated(space,f.cache.seeds(params["seed"],4))
    with server.LocalServer(app) as http, patch("workbench.launch",side_effect=AssertionError("unexpected GPU call")) as launch:
        thread=threading.Thread(target=http.serve_forever,daemon=True)
        thread.start()
        try:
            with chrome.browser(os.environ["LATTICE_TEST_BROWSER"],base,width,height,software=True) as send:
                send("Page.enable")
                send("Page.addScriptToEvaluateOnNewDocument",source=(
                    "window.faults=[];addEventListener('error',e=>faults.push(e.message));"
                    "addEventListener('unhandledrejection',e=>faults.push(e.reason.message))"))
                send("Page.navigate",url=http.url)
                for _ in range(180):
                    if chrome.evaluate(send,"document.readyState==='complete' && !!document.getElementById('ifClose')"):break
                    time.sleep(.04)
                else:raise ValueError("Workbench unavailable")
                chrome.evaluate(send,SETUP)
                for name,code in STEPS:
                    try:
                        done=chrome.evaluate(send,"window.testFlow=(async()=>{const {$,check,wait,click,text,press,set,ready,fit}=qa;"+code+"\nreturn true;})()")
                        if not done:raise ValueError("Incomplete browser step: "+name)
                    except Exception:
                        snapshot("failed-"+name,send)
                        raise
                    snapshot(name,send)
        finally:
            http.shutdown()
            thread.join()
            app.layout_slices=None
    launch.assert_not_called()
    if app.experiments.key or app.active or app.influence.busy:raise ValueError("Preview unexpectedly dispatched a job")


@unittest.skipUnless(os.environ.get("LATTICE_TEST_BROWSER"),"Set LATTICE_TEST_BROWSER for Chromium")
class InfluenceBrowser(unittest.TestCase):
    def test_local_screen_and_queue(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            run(Path(tmp))
