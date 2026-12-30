"""End-to-end UI smoke test. Uses only an in-memory synthetic field.
Run from Studio via python tests/eval_online.py --browser ... [--screens <folder>].
The API and on-disk review protocol have separate tests in dose_eval_data_test.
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
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from ct_view_browser import browser, evaluate
import server
from ui.eval import data as api

A = '20250102-140509-00000001'
B = '20250101-120312-00000002'
C = '20250103-150109-00000003'
MISSING = '20250104-120000-ffffffff'


def synthetic():
    shape = [167, 161, 109]
    step = [2., 2., 3.]
    half = [d*n/2 for d,n in zip(step,shape)]
    axes = [(np.arange(n)+.5)*s-h for s,n,h in zip(step,shape,half)]
    edges = [(np.arange(n+1))*s-h for s,n,h in zip(step,shape,half)]
    x,y,z = np.ix_(*axes)
    center = np.array([18., -20., 135.])
    g = dict(shape=shape,spacing_mm=step,half_mm=half,center_mm=center.tolist(),virtual=False)
    gtv = (x/68)**2+(y/47)**2+(z/59)**2<1
    organ = ((x-72)/24)**2+(y/30)**2+(z/40)**2<1
    body = (x/150)**2+(y/109)**2+(z/275)**2
    ct = np.where(body>1,-990,np.where(body>.91,-75,42))
    bone = ((np.abs(x)-92)/32)**2+((y+8)/68)**2+(z/81)**2
    ct = np.where((bone<1)&(bone>.78),490,ct)
    ct = np.where((x/20)**2+((y-67)/16)**2+(z/165)**2<1,190,ct)
    ct = (ct+7*np.sin(x*.2+y*z)).astype('<i2')
    dose = (.04*np.exp(-2*body)).astype('<f4')
    points = [[i*29.,j*28.,k*30.] for i in range(-1,2) for j in range(-1,2) for k in range(-1,2)]
    for a,b,c in points:
        d2=(x-a)**2+(y-b)**2+(z-c)**2
        dose+=.11*np.exp(-d2/545)+.7*np.exp(-d2/40)
    values = {'dose':dose,'ct':ct,'rse':np.where(gtv,1/(dose+.03),np.nan).astype('<f4')}
    config = dict(points=points,plan=dict(beam=dict(mode='sweep',arcs=[['XY',0,360,-10,10,1]],
        diameter_mm=10.,linked=True),spheres=[dict(beam_mm=None)]*len(points)))
    masks = [gtv,gtv,organ,np.flip(organ,0),body<1]
    presets = []
    for i,(name,mask) in enumerate(zip(['GTV 并集','GTV 1','OAR L','OAR R','BODY'],masks)):
        ref = dose[mask].astype('f8')
        metrics = np.percentile(ref,np.arange(100,-1,-1))
        stats = dict(dvh=metrics.tolist(),mean=float(ref.mean()),d2=metrics[2],d50=metrics[50],d95=metrics[95],
                    d98=metrics[98],se=.00045,rse=.0012)
        presets.append(dict(index=i,label=name,role=['target_union','GTV','OAR','OAR','OAR'][i],owner=i-1,
             items=[dict(state='full',cells=int(mask.sum()),volume_ml=ref.size*.012,coverage=1,values=stats)]))
    balls = [dict(index=i+1,radius_mm=5.,owner=0,center_mm=(center+p).tolist()) for i,p in enumerate(points)]
    locations = [dict(a=i+1,b=None,index=i,owner=0,kind='core',role='site',center=p,rmax_mm=5.,rmin_mm=0.,
                  state='full',cells=42,stats=dict(gpu=dict(mean=.76+i*.001 if i else .43,rse=.03,se=.01)))
                 for i,p in enumerate(points)]
    locations.append(dict(role='GTV',owner=0,label='GTV 1'))
    pair_list = []
    for i,p in enumerate(points):
        for j,b in enumerate(points):
            distance=float(np.linalg.norm(np.subtract(b,p)))
            if i>=j or distance>31:continue
            t=np.linspace(0,1,31)
            line=(1-t[:,None])*np.array(p)+t[:,None]*np.array(b)
            series=.12+.68*np.cos(t*np.pi)**6
            def mark(k):
                return dict(lps_mm=(center+line[k]).tolist(),dose=float(series[k]),index=k,s_mm=k*distance/30)
            arm=dict(dose=series.tolist(),peak_a=mark(0),peak_b=mark(30),valley=mark(15),mid=mark(15),peak_mean=.8,
                     pvdr=.8/.12,error=None,uncertainty='no_blocks')
            pair_list.append(dict(a=i+1,b=j+1,state='full',owner=0,samples=31,length_mm=distance,step_mm=distance/30,
                 radii_mm=[5.,5.],search_mm=[5.,distance-5.],arms=dict(gpu=arm)))
    # Job B represents an archived paired calculation.
    for pair in pair_list:
        pair["arms"]["cpu"] = pair["arms"]["gpu"]
    for location in locations:
        if "stats" in location:
            location["stats"]["cpu"] = location["stats"]["gpu"]
    profile = dict(pairs=pair_list)
    record = dict(config=config,geometry=g,locations=locations,profiles=profile,ratios=[],cost=dict(stored_cells=int(gtv.sum())))
    common = dict(case='cttest',plan='测试方案',arm='gpu',revision=1,photons=5000000,max=float(dose.max()),
            balls=balls,storage='standard',blocks=24,grid=dict(full=True),record=record,shape=shape,spacing_mm=step,
            axes=[a.tolist() for a in axes],edges=[a.tolist() for a in edges],scan_type='<i2',digest='a'*64)

    entries = {A:('cttest',12345), B:('cttest',12346), C:('ctother',12347)}

    def process(_,item):
        op=item['op']
        if op=='list':
            return dict(ok=True,studies=[dict(id=key,case=case,name='测试方案',arms=['gpu','cpu'] if key==B else ['gpu'],
                revision=1,seed=seed,grid='native',flight='grouped',spectrum='6mv',balls=len(balls))
                for key,(case,seed) in entries.items()])
        selected=item['picks']
        if op=='open':
            return dict(ok=True,geometry=g,presets=[dict(p,items=p['items']*len(selected)) for p in presets],
             same_grid=True,case_digest=('e' if selected[0]['id']==C else 'f')*64,
             studies=[dict(common,id=k['id'],arm=k['arm'],case=entries[k['id']][0],seed=entries[k['id']][1],
               digest=k['id'][-1]*64,record=dict(record,config=dict(config,case_id=entries[k['id']][0])))
               for k in selected])
        if op=='mask':
            return np.packbits(masks[item['roi']],bitorder='little').tobytes()
        return values[op].tobytes()
    return process


INIT = """
window.issues=[];
window.ops=[];
const originalFetch=window.fetch;
window.fetch=(url,init)=>{
  if(String(url)==='api/evaluation'){
    const query=JSON.parse(init.body);
    ops.push(query);
    if(query.op==='open'&&window.wrongCase)return originalFetch(url,init).then(async res=>{
      const data=await res.json();data.studies[0].case='ctwrong';
      return Response.json(data);
    });
  }
  return originalFetch(url,init);
};
window.addEventListener('error',e=>issues.push(e.message));
window.addEventListener('unhandledrejection',e=>issues.push(String(e.reason)));
window.E=k=>document.getElementById('ev'+k);
window.ctrl=k=>document.querySelector('#evaluation [data-ev="'+k+'"]');
window.ctl=(e,value,kind='change')=>{if(e.type==='checkbox')e.checked=value;else e.value=value;e.dispatchEvent(new Event(kind,{bubbles:true}))};
window.tab=k=>document.querySelector('#evAnalysis [data-tab="'+k+'"]').click();
window.src=k=>document.querySelector('#evaluation [data-source="'+k+'"]').click();
window.nextFrames=()=>new Promise(res=>requestAnimationFrame(()=>requestAnimationFrame(()=>requestAnimationFrame(()=>res(true)))));
window.nonempty=canvas=>{
  let temp=document.createElement('canvas');temp.width=temp.height=100;
  let g=temp.getContext('2d');g.drawImage(canvas,0,0,100,100);
  return g.getImageData(0,0,100,100).data.filter((v,i)=>i%4===3&&v>12).length;
};
"""


def check(send, url, screens, software):
    def js(s):
        return evaluate(send,s)

    def wait(expr):
        until=time.monotonic()+30
        while time.monotonic()<until:
            if js("window.issues?.length"):raise AssertionError(js("issues"))
            if js(expr):return
            time.sleep(.1)
        raise AssertionError((expr,js("E('Alert')?.textContent")))

    def view(w,h,tag=''):
        send('Emulation.setDeviceMetricsOverride',width=w,height=h,deviceScaleFactor=1,mobile=False)
        js('nextFrames()')
        if screens:
            f=screens/(tag+str(w)+'.png')
            f.write_bytes(base64.b64decode(send('Page.captureScreenshot',format='png')['data']))
        sizes=js("""['Tool','Status','Browser','Settings','Middle','Panes','Analysis'].map(k=>{const e=E(k);
          return [k,e.clientWidth,e.clientHeight,e.scrollWidth-e.clientWidth,e.scrollHeight-e.clientHeight]})""")
        print(w,sizes,flush=True)
        assert all(size[1]>0 and size[2]>0 and size[3]<=1 for size in sizes)
        assert js("E('Middle').getBoundingClientRect().right<=innerWidth+1")

    send('Page.enable')
    if software:
        # Chromium may still have software WebGL when --disable-gpu is set.
        send('Page.addScriptToEvaluateOnNewDocument',source="""
         const ctx=HTMLCanvasElement.prototype.getContext;
         HTMLCanvasElement.prototype.getContext=function(type,...args){
            return type==='webgl2'?null:ctx.call(this,type,...args);
         };
        """)
    send('Page.addScriptToEvaluateOnNewDocument',source=INIT)
    send('Page.navigate',url=url+'#evaluate/'+A+'/83-80-54')
    wait("!!document.getElementById('evScene')&&E('Scene').dataset.rendered==='ready'")
    assert js("E('Count2').textContent==='55 / 109' && E('Rois').querySelectorAll('.ev-roi').length===5")
    assert js("E('Report').getAttribute('href')==='results/"+A+"/report.html'")
    assert js("['Plane2','Plane1','Plane0'].every(k=>nonempty(E(k))>100)")
    assert js("nonempty(E('Scene').querySelector('canvas'))>100")
    if software:assert js("E('Engine').textContent.startsWith('软件')")
    js("E('Low').click();nextFrames()")
    assert js("ctrl('upper').value==='10' && E('Pct').textContent==='100%'")
    js("document.querySelector('#evRanges button').click();nextFrames()")
    assert js("ctrl('upper').value==='100' && ctrl('cut').value==='0'")
    for w,h in [(1920,1030),(1366,720),(1024,768),(1600,900)]:view(w,h)
    js("ctl(E('Range2'),63,'input');nextFrames()")
    assert js("E('Count2').textContent==='64 / 109'")
    for style in ['fill','bands','lines','hotcold','wash']:
        js("ctl(ctrl('style'),'"+style+"');nextFrames()")
        assert js("nonempty(E('Plane2'))>50")
    js("tab('pairs');ctl(ctrl('showPeaks'),true);ctl(ctrl('clip'),'oblique');nextFrames()")
    assert js("E('Analysis').querySelector('.eva-grid tr[aria-selected=true]')!==null")
    view(1600,900,'pairs')
    js("tab('balls');ctl(ctrl('showIssues'),true);ctl(ctrl('beamOn'),true);nextFrames()")
    assert js("!E('Beam').hidden && !!E('Analysis').querySelector('[data-flag=low]')")
    js("tab('line');E('Draw').click();nextFrames()")
    js("""(async()=>{let e=E('Plane2'),r=e.getBoundingClientRect();
      for(let dx of [-25,25]){for(let t of ['pointerdown','pointerup'])e.dispatchEvent(new PointerEvent(t,
        {isPrimary:true,button:0,clientX:r.left+r.width/2+dx,clientY:r.top+r.height/2}));
        await nextFrames()}})()""")
    assert js("E('Draw').getAttribute('aria-pressed')==='false'")
    for mode in ['cloud','mip','iso']:
        js("ctl(ctrl('mode'),'"+mode+"');nextFrames()")
        assert js("nonempty(E('Scene').querySelector('canvas'))>10")
    js("src('rse')");wait("!E('RseOnly').hidden")
    js("ctl(E('B'),E('B').options[1].value)");wait("!E('Sources').querySelector('[data-source=delta]').disabled")
    js("src('delta');nextFrames()")
    assert js("E('Dose').textContent.includes('B − A')&&E('Pct').textContent==='0%'")
    js("E('Back').click();nextFrames()")
    assert js("!E('aluation').open && !E('Scene') && document.title.includes('工作台')")
    js("ops.length=0;document.querySelector('#flowNav [data-stage=evaluate]').click();document.getElementById('flowCatalog').click()")
    catalog="E('aluation').dataset.state==='catalog'&&!E('aluation').dataset.record&&E('Loading').hidden"
    wait(catalog)
    assert js("ops.length===1&&ops[0].op==='list'&&E('CatalogRows').children.length===4")
    for width in (1600, 768, 320, 1600):
        send("Emulation.setDeviceMetricsOverride",width=width,height=800,deviceScaleFactor=1,mobile=False)
        js("nextFrames()")
        assert js("E('Catalog').clientWidth>0&&E('Catalog').scrollWidth<=E('Catalog').clientWidth+1")
        assert js("E('Body').clientWidth===0&&E('CatalogRows').children[0].clientWidth>0")
        if screens:
            (screens/("catalog"+str(width)+".png")).write_bytes(base64.b64decode(send("Page.captureScreenshot",format="png")["data"]))
    js("E('Back').click();nextFrames()")
    js("ops.length=0;window.wrongCase=true;LmcEvaluation.open({id:'"+A+"'})")
    wait(catalog)
    assert js("ops.map(q=>q.op).join(',')==='list,open'&&!E('Alert').hidden")
    js("window.wrongCase=false;E('Back').click();nextFrames()")
    for opts in ("{}", "{id:'"+MISSING+"'}", "{id:'"+A+"',caseId:'ctother'}",
                 "{catalogOnly:true,caseId:'cttest',id:'"+C+"'}", "{caseId:'cttest'}"):
        js("ops.length=0;LmcEvaluation.open("+opts+")")
        wait(catalog)
        assert js("ops.length===1&&ops[0].op==='list'&&E('A').value===''&&E('B').disabled")
        if opts!="{caseId:'cttest'}":
            js("E('Back').click();nextFrames()")
    assert js("E('CatalogRows').firstElementChild.dataset.id==='"+A+"'&&E('CatalogRows').textContent.includes('12345')")
    js("ctl(E('CatalogFind'),'12347','input');nextFrames()")
    assert js("E('CatalogRows').children.length===1&&E('CatalogRows').firstElementChild.dataset.id==='"+C+"'")
    js("E('CatalogRows').firstElementChild.click()")
    wait("E('aluation').dataset.record==='"+C+"'&&E('Scene').dataset.rendered==='ready'")
    assert js("E('B').disabled&&E('Report').getAttribute('href')==='results/"+C+"/report.html'")
    assert js("ops.filter(x=>x.op==='open').length===1&&ops.find(x=>x.op==='open').picks[0].id==='"+C+"'")
    js("ctl(E('A'),'"+A+"/gpu')")
    wait("E('aluation').dataset.record==='"+A+"'&&E('Loading').hidden")
    assert js("E('B').options.length===3&&E('B').options[1].value==='"+B+"/gpu'")
    js("ctl(E('B'),'"+B+"/gpu')")
    wait("E('Loading').hidden&&!E('Sources').querySelector('[data-source=delta]').disabled")
    js("ops.length=0;E('Reload').click()")
    wait("ops.length&&E('Loading').hidden")
    assert js("ops.length===1&&ops[0].op==='list'&&E('A').value==='"+A+"/gpu'&&E('B').value==='"+B+"/gpu'")
    js("ctl(E('A'),'"+B+"/cpu')")
    wait("E('aluation').dataset.record==='"+B+"'&&E('Loading').hidden")
    assert js("E('Compare').getAttribute('href')==='review.html#"+B+"/cpu'&&E('B').value===''")
    js("E('Back').click();nextFrames()")
    print("PASS explicit evaluation catalog, missing IDs, case priority, paired CPU link, switch and reload")
    assert not js("issues.length"),js("issues")


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--browser',default=os.environ.get('LATTICE_TEST_BROWSER'))
    p.add_argument('--screens',type=Path)
    p.add_argument('--software',action='store_true')
    opts=p.parse_args()
    if not opts.browser:p.error('set LATTICE_TEST_BROWSER or use --browser')
    if opts.screens:opts.screens.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='evaluation-',ignore_cleanup_errors=True) as tmp:
        parent=Path(tmp)
        app=server.Studio(parent/'data')
        with server.LocalServer(app) as httpd, patch.object(api,'process',side_effect=synthetic()):
            worker=threading.Thread(target=httpd.serve_forever,daemon=True)
            worker.start()
            try:
                with browser(Path(opts.browser),parent,1600,900,software=opts.software) as send:
                    check(send,httpd.url,opts.screens,opts.software)
            finally:
                httpd.shutdown()
                worker.join()
    print('PASS synthetic four-view evaluation and return to planner')


if __name__=='__main__':
    main()
