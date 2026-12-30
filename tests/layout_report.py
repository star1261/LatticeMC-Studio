"""Read-only archive replay. Regenerate synthetic layout reports outside the run."""
from __future__ import annotations

import argparse
import base64
import os
from pathlib import Path
import sys
import tempfile

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
import ct_view_browser as web
import layout_design
import layout_store
import records
import settings as st
import study_report

SCENARIO=r"""
(async()=>{
 const $=id=>document.getElementById(id),wait=()=>new Promise(ok=>setTimeout(ok,25));
 const check=(cond,label)=>{if(!cond)throw Error(label)};
 const ready=async old=>{
   for(let i=0;i<280;i++){
    if($('problem').textContent)throw Error($('problem').textContent);
    if(+document.body.dataset.ready>old)return;
    await wait();
   }
   throw Error('no frames');
 };
 await ready(0);
 const bytes=id=>Uint8Array.from(atob($(id).textContent),c=>c.charCodeAt(0));
 const hash=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');
 const record=JSON.parse(new TextDecoder().decode(bytes('record'))),cfg=record.config,plan=cfg.plan;
 check(await hash(bytes('record'))==='@MEASUREMENT@','measurement bytes');
 check($('planPanel').hidden===!plan,'panel visibility');
 const curves=record.profiles||JSON.parse($('profileExtra').textContent);
 check(curves.schema==='line-dose-1','profile version');
 check(curves.radial.length===cfg.points.length,'radial count');
 check($('radialSelect').length===curves.radial.length,'radial list');
 check($('lineSelect').length===curves.pairs.length,'pair list');
 check($('profileCsv').disabled===!curves.pairs.length,'summary download');
 check($('bands').querySelectorAll('tbody tr').length===curves.radial[0].sites.length,'bands');
 const trigger=id=>$(id).dispatchEvent(new Event('change'));
 const toggle=async id=>{
   const old=+document.body.dataset.ready;
   $(id).click();await ready(old);
 };
 const views=Array.from($('views').querySelectorAll('canvas'));
 const pixels=()=>views.map(el=>el.toDataURL());
 const normal=pixels();
 if($('hospitalScale')){
   const sample=$('readout').textContent.split(' µGy')[0];
   let count=+document.body.dataset.ready;
   check($('doseScale').value==='linear'&&+$('doseLow').value===20&&+$('opacity').value===60,'hospital defaults');
   $('doseScale').value='sqrt';trigger('doseScale');await ready(count);
   check(pixels().some((x,i)=>x!==normal[i]),'square-root palette');
   count=+document.body.dataset.ready;
   $('doseLow').value=30;$('doseLow').dispatchEvent(new Event('input'));await ready(count);
   check($('readout').textContent.split(' µGy')[0]===sample,'threshold changed the dose');
   count=+document.body.dataset.ready;
   $('doseHigh').value=20;$('doseHigh').dispatchEvent(new Event('input'));await ready(count);
   check(+$('doseLow').value===19,'crossed dose limits');
   count=+document.body.dataset.ready;
   $('resetScale').click();await ready(count);
   check(+$('doseLow').value===0&&+$('doseHigh').value===100,'full range');
   count=+document.body.dataset.ready;
   $('hospitalScale').click();await ready(count);
   check(pixels().every((v,i)=>v===normal[i]),'window reset');
 }
 await toggle('smooth');
 const raw=pixels();check(raw[2]===normal[2],'native axial display');
 await toggle('smooth');check(pixels().every((v,i)=>v===normal[i]),'non-destructive ROI');
 await toggle('iso');await toggle('iso');
 const old=+document.body.dataset.ready;
 $('opacity').value=0;$('opacity').dispatchEvent(new Event('input'));await ready(old);
 check($('alpha').textContent==='0%'&&pixels().some((v,i)=>v!==normal[i]),'dose opacity');
 const changed=+document.body.dataset.ready;
 $('opacity').value=$('hospitalScale')?60:85;trigger('window');
 await ready(changed);
 for(const view of views){
   const input=view.parentNode.querySelector('input'),previous=+input.value;
   const dir=previous>0?1:-1;
   const old=+document.body.dataset.ready;
   for(const sign of [dir,-dir]){
     view.dispatchEvent(new WheelEvent('wheel',{deltaY:sign*120,cancelable:true}));
     check(+input.value===(sign===dir?previous-dir:previous),'scroll direction');
   }
   await ready(old);
 }
 if(curves.pairs.length){
   const a=$('arm').value,p=curves.pairs[0],item=p.arms[a];
   check($('profileChart').querySelectorAll('polyline').length===$('arm').length,'dose series');
   check($('pairTable').querySelectorAll('tbody tr').length===curves.pairs.length,'pair table');
   if(item.valley){
     const pos=+document.body.dataset.ready;
     $('locateValley').click();await ready(pos);
     check(+$('profileIndex').value===item.valley.index,'valley location');
     check($('profileReading').textContent.includes('LPS'),'sample positions');
   }
   $('gradient').checked=true;trigger('gradient');
   check($('lineHeadline').textContent.includes('最陡处'),'gradient switch');
   $('gradient').checked=false;trigger('gradient');
   $('target').value=String(p.owner);trigger('target');
   check($('lineSelect').length===curves.pairs.filter(r=>r.owner===p.owner).length,'pair filter');
   check($('radialSelect').length===curves.radial.filter(r=>r.owner===p.owner).length,'shell filter');
   $('target').value='all';trigger('target');
   if($('arm').length===2){
     const last=+document.body.dataset.ready;
     $('arm').selectedIndex=1;trigger('arm');await ready(last);
     check($('lineNote').textContent.includes('Geant4'),'change dose field');
     const fresh=+document.body.dataset.ready;
     $('arm').selectedIndex=0;trigger('arm');await ready(fresh);
   }
 }else check($('locateValley').disabled&&$('lineCsv').disabled,'singleton');
 check(document.documentElement.scrollWidth<=innerWidth,'report horizontal overflow');
 if(!plan)return 'legacy';
 check(await hash(bytes('frozenPlan'))===cfg.plan_sha256,'plan bytes');
 check($('planTitle').textContent===plan.name+' · v'+plan.revision,'frozen name');
 check($('planHash').textContent.includes(cfg.plan_sha256),'frozen digest');
 const q=JSON.parse($('layoutInfo').textContent);
 check(q.valid&&q.balls.length===plan.spheres.length,'ball info');
 check($('layoutTable').querySelectorAll('tbody tr').length===plan.spheres.length,'layout table');
 check($('targetParams').querySelectorAll('tbody tr').length===plan.targets.length,'target table');
 check($('angles').querySelectorAll('tbody tr').length===(plan.beam.arcs??plan.beam.directions).length,'directions');
 check($('spectrum').querySelectorAll('tbody tr').length===plan.beam.spectrum.length,'spectrum');
 for(let j=0;j<q.balls.length;j++){
   const v=q.balls[j],s=plan.spheres[j],d=s.diameter_mm??plan.targets[s.target].diameter_mm;
   check(v.uid===s.uid&&d===v.diameter_mm,'order/diameter');
   check(v.beam_mm===(s.beam_mm??(plan.beam.linked?d:plan.beam.diameter_mm)),'aperture');
 }
 check(Math.abs(q.balls.reduce((s,b)=>s+b.fluence,0)-1)<1e-12,'fluence sum');
 const select=$('spotSelect'),before=+document.body.dataset.ready;
 select.value=String(q.balls.length-1);select.dispatchEvent(new Event('change'));
 await ready(before);
 check($('readout').textContent.includes('LPS')&&$('spotStatus').textContent.includes('球 '+q.balls.length+' '),'locate');
 return q.balls.length;
})()
"""


def check(root,trials,screenshot=None,width=1550):
    receipts=st.read(root/"verified.json")
    with tempfile.TemporaryDirectory(prefix="layout-replay-",ignore_cleanup_errors=True) as tmp:
        directory=Path(tmp)
        with web.browser(os.environ["LATTICE_TEST_BROWSER"],directory,width,960) as send:
            for key in trials or receipts["trials"]:
                st.check(key in receipts["trials"],"未登记的测试组。")
                summary=st.read(root/(key+".json"))
                job=records.folder(root/"results",summary["job"])
                st.check(st.sha(job/records.RECEIPT)==receipts["receipts"][key],"原始校验清单不符。")
                result=records.verify(job,root/"cases")
                cfg=result["config"]
                if "plan" in cfg:
                    ctx=layout_design.Context(root/"cases"/cfg["case_id"])
                    layout_store.require_snapshot(ctx,cfg)
                    if key=="vectors":
                        latest=layout_store.load(ctx,cfg["plan"]["id"])
                        st.check(latest["revision"]>cfg["plan"]["revision"] and
                                 latest["spheres"]!=cfg["plan"]["spheres"],"缺少改版对照。")
                page=directory/(key+".html")
                page.write_bytes(study_report.make(job,root/"cases",result))
                send("Page.navigate",url=page.as_uri())
                import time
                deadline=time.monotonic()+30
                while not web.evaluate(send,"location.href.endsWith('/"+key+".html') && document.readyState==='complete'"):
                    st.check(time.monotonic()<deadline,"未载入页面。")
                    time.sleep(.05)
                print("PASS",key,web.evaluate(send,SCENARIO.replace("@MEASUREMENT@",st.sha(job/"measurement.json"))),flush=True)
                if screenshot is not None:
                    web.evaluate(send,"document.getElementById('curves').scrollIntoView();true")
                    time.sleep(.35)
                    with screenshot.open("xb") as output:
                        output.write(base64.b64decode(send("Page.captureScreenshot",format="png")["data"]))
                    screenshot=None


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("trials",nargs="*")
    parser.add_argument("--screenshot",type=Path)
    parser.add_argument("--width",type=int,default=1550)
    args=parser.parse_args()
    check(args.root,args.trials,args.screenshot,args.width)
