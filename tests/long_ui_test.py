"""Optional local browser test. Set LATTICE_TEST_BROWSER to a Chrome/Edge executable.

No service, clinical files, WSL, simulation or network connection is used.
"""
import base64
import html
import json
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest
import zlib

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import display
import ui
import geometry as geo
import numpy as np
import settings as st

BROWSER = os.environ.get('LATTICE_TEST_BROWSER')


source = ui.read


def example_plane(pair=False, different_ct=False):
    # One exact zero next to a tiny non-zero deposit, both inside the mask.
    data=bytearray(90000*(12 if pair else 8))
    center=150*300+150
    data[270000+center:270002+center]=b'\1\1'
    struct.pack_into('<f',data,360000+4*(center+1),1e-9)
    if pair:
        struct.pack_into('<ff',data,720000+4*center,.05,.05)
    if different_ct:
        data[4]=1
    return base64.b64encode(zlib.compress(data)).decode()


NATIVE_SHAPE = (7, 5, 3)
NATIVE_SPACING = (6, 8, 10)
NATIVE_POINTS = [[-6, -4, 0], [6, 4, 0]]


def native_geometry(shape=NATIVE_SHAPE, spacing=NATIVE_SPACING):
    first = [-shape[i] * spacing[i] / 2.0 + spacing[i] / 2.0 for i in range(3)]
    return geo.make_native(list(shape), list(spacing), first)


def native_case_entry(case_id, geometry, points, *, title='原生 CT', z_mm=0.0, z_index=1,
                      gtv_ml=1.5, note='原生网格测试'):
    return dict(id=case_id, title=title, points=points, geometry=geometry,
                ct=list(geometry["shape"]), z_mm=z_mm, z_index=z_index, gtv_ml=gtv_ml,
                note=note, grid_mm=None, preview=None, preview_path=None, digest='test')


def build_native_fixture(temp, *, shape=NATIVE_SHAPE, spacing=NATIVE_SPACING, points=None,
                         engine='pair'):
    """Small non-cubic anisotropic native case with real files for display.Images."""
    temp = Path(temp)
    points = NATIVE_POINTS if points is None else points
    g = native_geometry(shape, spacing)
    shape = list(g["shape"])
    n = int(np.prod(shape))
    rng = np.random.default_rng(20261221)
    scan = np.arange(n, dtype="<i2").reshape(shape)
    mat = rng.integers(0, 5, size=n, dtype=np.uint8).reshape(shape)
    mask = np.zeros(shape, dtype=bool)
    mask[2:4, 1:3, 1] = True
    bits = np.packbits(mask.reshape(-1), bitorder="little")
    gpu = (np.arange(n, dtype="<f4") * 0.01).reshape(shape)
    cpu = (np.arange(n, dtype="<f4") * 0.01 + 1.0).astype("<f4")
    cases = temp / "cases"
    case = cases / "ct00"
    case.mkdir(parents=True)
    root = temp / "result"
    root.mkdir()
    (case / "scan.i16").write_bytes(scan.tobytes())
    (case / "ct-material.u8").write_bytes(mat.tobytes())
    (case / "gtv.bits").write_bytes(bits.tobytes())
    (root / "gpu.f32").write_bytes(gpu.tobytes())
    (root / "cpu.f32").write_bytes(cpu.tobytes())
    st.write(case / "case.json", dict(schema=2, points=points, geometry=g,
                                      ct=shape, z_mm=0.0, z_index=1, preview=None))
    digest = st.sha(case / "case.json")
    counts = np.bincount(mat.reshape(-1), minlength=5).tolist()
    overlay = float(int(mask.sum()) * g["voxel_volume_mm3"] / 1000.0)
    case_snap = dict(schema=2, unit="HU", virtual=False, geometry=g,
                     geometry_sha256=geo.sha256(g), model_shape=shape, ref_shape=shape,
                     contours=1, reference_mask_checked=True, gtv_ml=1.5,
                     overlay_ml=overlay, overlay_voxels=int(mask.sum()), ct_cells=n,
                     voxel_volume_mm3=g["voxel_volume_mm3"], material_counts=counts,
                     cuts=[-800, -200, 40, 150], display_z_mm=0.0, case_digest=digest)
    cfg = dict(st.BASE, phantom="case", case_id="ct00", layout="custom", points=points,
               engine=engine, spectrum="6mv", packets=400, adaptive=False, flight="standard")
    location = dict(label="核心 1", a=1, b=None, kind=0, center=[0.0, 0.0, 0.0],
                    voxels=3, grams=0.003, in_gtv=1.0, difference=None,
                    gpu=dict(dose=1.0, rse=.01, mev=1.0),
                    cpu=dict(dose=1.01, rse=.01, mev=1.0))

    def device(mean):
        return dict(device="synthetic", packets=400, photons=240000, blocks=4, met=False,
                    steps=1000, iterations=8, source_hash="demo", interactions=counts,
                    material_mev=[0.0] * 5, gtv=dict(mean=mean))

    summaries = [dict(label=label, n=1 if i == 0 else 0, gpu=1.0, cpu=1.01,
                      difference=1.0, extreme=None)
                 for i, label in enumerate(["核心", "内壳", "外壳", "近邻中点"])]
    measurement = dict(version=st.VERSION, config=cfg, case=case_snap, matched=True,
                       devices={"gpu": device(1.0), "cpu": device(1.01)},
                       labels=["空气", "肺", "水", "软组织", "骨"],
                       materials=["空气", "肺", "水", "软组织", "骨"],
                       density_g_cm3=[0.0012, 0.3, 1.0, 1.03, 1.92],
                       material_voxels=counts, change_pct=1.0, summaries=summaries,
                       locations=[location], scale=160217.6634)
    fixture = dict(root=root, cases=cases, geometry=g, shape=shape, scan=scan, mat=mat,
                   mask=mask, bits=bits, gpu=gpu, cpu=cpu, counts=counts, points=points,
                   measurement=measurement, images=display.Images(root, cases, measurement))
    return fixture


def native_state_mock(cases, defaults, history=None, planes=None):
    lines = [
        "const pressed=[];",
        "const id='20261201-120000-12345678';",
        "const nativeCases=" + json.dumps(cases, ensure_ascii=False) + ";",
        "const nativeDefaults=" + json.dumps(defaults, ensure_ascii=False) + ";",
        "const current={version:'test',cases:nativeCases,environment:{state:'ready'},"
        "defaults:nativeDefaults,presets:PRESETS,history:"
        + json.dumps(history or [], ensure_ascii=False) + ",running:null,output:'本机结果'};",
        "const nativeBase=window.fetch, reads=[];",
        "window.fetch=async(url,args)=>{",
    ]
    if planes is not None:
        lines += [
            " const planeMap=" + json.dumps(planes, ensure_ascii=False) + ";",
            " if(url.includes('/plane/')){",
            "  if(args&&args.headers&&args.headers['X-Lattice']!=='1')throw Error('header');",
            "  reads.push(url);",
            "  const m=url.match(/\\/plane\\/(xy|xz|yz)\\/(\\d+)$/);",
            "  const code=planeMap[m[1]+'/'+m[2]];",
            "  if(!code)throw Error('missing '+url);",
            "  return new Response(Uint8Array.from(atob(code),c=>c.charCodeAt(0)));",
            " }",
        ]
    lines += [
        " const action=url.split('/').at(-1);",
        " if(action==='layout')return Response.json({error:'fixture has no CT pixels'});",
        " if(action==='state')return Response.json(current);",
        " nativeBase(url,args).catch(()=>{});",
        " pressed.push([action,args&&args.body]);",
        " return Response.json({ok:true,id});",
        "};",
    ]
    return "\n".join(lines)


def close_fixture(fixture):
    """Release Windows memmaps before the temporary directory is removed."""
    images = fixture.get('images') if isinstance(fixture, dict) else None
    if images is None:
        return
    arrays = [getattr(images, 'scan', None), getattr(images, 'material', None)]
    arrays += list(getattr(images, 'dose', {}).values())
    for arr in arrays:
        if isinstance(arr, np.memmap):
            try:
                arr._mmap.close()
            except (AttributeError, OSError, BufferError):
                pass


MOCK = """
const pressed=[], points=Array.from({length:53},(_,i)=>[i%5*30-60,Math.floor(i/5)%5*30-60,Math.floor(i/25)*30-30]);
const current={version:'test',cases:[{id:'ct00',title:'合成模型',points}],environment:{state:'ready'},
  gpu:{index:2,name:'synthetic',utilization_pct:72,used_mib:1536,total_mib:8192},
  defaults:{...BASE,phantom:'case',case_id:'ct00',points,layout:'custom'},presets:PRESETS,history:[],running:null};
const id='20261201-120000-12345678';
window.fetch=async(url,args)=>{
  const action=url.split('/').at(-1);
  if(action==='layout')return Response.json({error:'fixture has no CT pixels'});
  if(action==='state')return Response.json(current);
  const body=JSON.parse(args.body);
  pressed.push([action,body]);
  if(action==='run'){
    current.running={id,state:'running',version:current.version,config:body,progress:33,live:{
      packets:700,photons:7123200,segments:2,total_segments:130,eta_s:3720,photons_per_s:123400,
      decision:{streak:0,remaining:2,limits:{region_rse:null,worst_rse:.035}},
      trend:[{packets:600,core:.1,mid:.04,ratio:2.5,region_rse:.02,worst_rse:.06},
             {packets:700,core:.1,mid:.05,ratio:2,region_rse:.01,worst_rse:.05}]}};
  }else if(action==='pause'){
    current.running.live.pausing=true;
  }else if(action==='resume'){
    current.running={...current.history.shift(),state:'running',resumable:false};
    current.running.live.pausing=false;
  }
  return Response.json({ok:true,id});
};
"""
EXERCISE = """
const click=id=>get(id).click();
const set=(id,x,type='input')=>{get(id).value=x;get(id).dispatchEvent(new Event(type))};
const w=()=>check(document.documentElement.scrollWidth<=document.documentElement.clientWidth,'overflow '+innerWidth);
const n=()=>get('packets').valueAsNumber;
const long=()=>get('longRun').checked;
document.querySelector('#flowNav [data-stage="compute"]').click();
check(n()===200&&!long()&&!get('run').disabled,'default');
check(get('gpuLoad').textContent==='72%'&&get('gpuMemory').textContent==='1.50 / 8.00 GiB','GPU and memory');
check(get('deviceMeter').title.startsWith('GPU 2 · synthetic · ')&&get('tpsPercent').textContent==='空闲','device tooltip');
for(const target of [1e8,1e9,1e10]){
  document.querySelector('[data-photons="'+target+'"]').click();
  check(n()*10176>=target&&(n()-50)*10176<target,'fixed '+target);
  check(get('fluence').textContent===String(n()*10176/1e8)+' 亿光子','display exact count');
  check(long()&&get('longRun').disabled,'auto checkpoint');
  click('adaptive');
  check(n()%100===0&&n()*10176>=target&&(n()-100)*10176<target,'adaptive');
  click('adaptive');
}
const engines=[...get('engine').querySelectorAll('button')];
check(engines.map(b=>b.dataset.value).join(',')==='gpu,cpu'&&!get('flightMode'),'two choices only');
check([...get('wlEngine').options].map(o=>o.value).join(',')==='gpu,cpu','water lab has the same two engines');
check(engines.every(b=>b.offsetWidth>1)&&Math.abs(engines[0].offsetWidth-engines[1].offsetWidth)<=1,'equal engine widths');
engines[1].click();
check(engines[1].getAttribute('aria-pressed')==='true','CPU selection');
engines[0].click();
set('phantom','water','change');
check(n()*9744>=1e10&&(n()-50)*9744<1e10,'layout updates the count');
set('phantom','case','change');
check(get('run').hidden,'new case requires opening computation explicitly');
document.querySelector('#flowNav [data-stage="compute"]').click();
set('packets',8000);
check(!long()&&!get('longRun').disabled,'legacy');
set('packets',700);
engines[1].click();
click('adaptive');
check(!long()&&!get('longRun').disabled,'CPU adaptive');
engines[0].click();
check(!long()&&!get('longRun').disabled,'short single engine unchanged');
click('adaptive');
click('longRun');
check(long(),'opt in');
click('longRun');
set('packets',8050);
check(long(),'automatic');
set('packets',1100050);
check(get('run').disabled,'reject over limit');
set('packets',1100000);
check(!get('run').disabled,'accept limit');
const enter=new KeyboardEvent('keydown',{bubbles:true,cancelable:true,key:'Enter'});
get('packets').dispatchEvent(enter);
get('config').requestSubmit();await wait();
check(enter.defaultPrevented&&!pressed.length,'typing a photon count cannot start a run');
click('adaptive');
w();
click('run');await wait();
check(pressed[0][1].engine==='gpu'&&!('flight' in pressed[0][1]),'compatible adaptive launch');
check(pressed[0][0]==='run'&&pressed[0][1].long_run===true&&pressed[0][1].packets===1100000,'request');
check(!get('live').hidden&&get('saved').textContent.includes('7,123,200'),'live count');
check(get('percent').textContent==='0.06%','committed percent');
check(get('tpsSpeed').textContent==='12.34 万 光子/s'&&get('tpsRemaining').textContent==='01:02:00','throughput and ETA');
check(get('tpsPercent').textContent==='0.06%'&&Math.abs(get('tpsProgress').value-100*700/1100000)<1e-9,'footer committed percent');
check(!get('tpsLiveToggle').hidden&&get('tpsLiveToggle').getAttribute('aria-expanded')==='false','compact job details');
click('tpsLiveToggle');
check(get('job').classList.contains('details-open')&&get('liveCanvas').clientWidth>0,'open statistics');
click('tpsLiveToggle');
check(!get('job').classList.contains('details-open'),'minimize statistics');
check(get('savedInfo').textContent.includes('连续达标 0 / 2')&&get('savedInfo').textContent.includes('尚有 2 项'),'server streak');
check(get('eta').textContent.includes('1 小时 2 分钟')&&get('liveWorst').textContent==='5.00%','live statistics');
for(const metric of ['core','mid','ratio','region_rse','worst_rse']){
  set('liveMetric',metric,'change');
  const label=get('liveCanvas').getAttribute('aria-label');
  check(label.includes('700 包'),'live '+metric);
  if(metric==='region_rse')check(!label.includes('目标'),'no single target');
  if(metric==='worst_rse')check(label.includes('目标 3.50%'),'real target');
}
w();
click('pause');await wait();
check(pressed.at(-1)[0]==='pause'&&pressed.at(-1)[1].id===id&&get('pause').disabled,'requested pause');
current.history=[{...current.running,resumable:true,state:'paused'}];current.running=null;
document.dispatchEvent(new Event('visibilitychange'));await wait();
const primary=get('flowResume');
check(!primary.hidden&&!primary.disabled&&get('resume').hidden&&get('run').hidden,'one visible resume action');
get('config').requestSubmit();await wait();
check(pressed.at(-1)[0]==='pause','no implicit launch from paused state');
check(get('tpsPercent').textContent==='已暂停'&&get('tpsProgress').value>0,'paused footer matches saved progress');
check(!get('tpsLiveToggle').hidden&&!get('job').hidden,'paused details available');
click('tpsLiveToggle');
check(get('job').classList.contains('details-open')&&!get('liveGraph').hidden&&get('liveWorst').textContent,'saved trend and worst error');
click('tpsLiveToggle');
click('history');
document.querySelector('[data-act="resume"]').click();await wait();
check(get('confirmDialog').open&&pressed.at(-1)[0]==='pause','explicit resume confirmation');
click('confirmAction');await wait();
check(pressed.at(-1)[0]==='resume'&&pressed.at(-1)[1].id===id&&!get('historyDialog').open,'resume in history');
check(!get('pause').hidden&&get('resume').hidden,'resumed toolbar');
click('cancel');click('confirmAction');await wait();
check(pressed.at(-1)[0]==='cancel','cancel');
current.history=[{...current.running,state:'complete',report:'report.html',version:'test'}];current.running=null;
document.dispatchEvent(new Event('visibilitychange'));await wait();
check(!get('report').hidden&&get('liveStats').hidden===false,'complete');
check(get('tpsSpeed').textContent==='—'&&get('tpsRemaining').textContent==='—'&&get('tpsPercent').textContent==='空闲','clear stale readings');
click('history');
check(!document.querySelector('[data-comparison]'),'exclude cumulative runs');
get('historyDialog').close();
document.querySelector('#flowNav [data-stage="compute"]').click();click('reset');document.querySelector('#flowNav [data-stage="compute"]').click();click('run');await wait();
check(pressed.at(-1)[0]==='run'&&!('long_run' in pressed.at(-1)[1]),'legacy post');
"""


@unittest.skipUnless(BROWSER, "Set LATTICE_TEST_BROWSER to run headless browser checks.")
class CumulativeBrowser(unittest.TestCase):
    def workbench_page(self, mock):
        page = source('index.html').replace('<head>', '<head><base href="http://127.0.0.1:1/test/">')
        page = re.sub(r'<link rel="stylesheet" href="([^"]+)">',
                      lambda m: '<style>'+source(m[1])+'</style>', page)
        scripts = re.findall(r'<script defer src="([^"]+)"></script>', page)
        page = re.sub(r'<script defer src="([^"]+)"></script>', '', page)
        mock = 'const BASE='+json.dumps(st.BASE)+',PRESETS='+json.dumps(st.PRESETS)+';'+mock
        code = ''.join('<script>'+source(name)+'</script>' for name in scripts)
        return page.replace('</body>', '<script>'+mock+'</script>'+code+'</body>')

    def report_page(self, measurement, sections):
        page = source('result.html').replace('@@CSS@@', source('inspect.css')).replace('@@JS@@', source('inspect.js'))
        return page.replace('@@MEASUREMENT@@', json.dumps(measurement)).replace('@@SECTIONS@@', json.dumps(sections))

    def check_page(self, page, script, width=1366):
        test = """
        <script>
        (async()=>{
          const get=id=>document.getElementById(id);
          const wait=()=>new Promise(resolve=>setTimeout(resolve,80));
          const check=(condition,name)=>{if(!condition)throw Error(name)};
          try {
            await wait();
            __TEST__
            parent.document.title='smoke-passed';
          } catch(err){ parent.document.title='Failed '+err.message; }
        })()
        </script>
        """.replace('__TEST__', script)
        with tempfile.TemporaryDirectory(prefix="lattice-ui-") as temp:
            file = Path(temp) / 'index.html'
            body=page.replace('</body>', test+'</body>')
            # Desktop Chromium can enforce a 500px minimum window size. Use an
            # exactly sized same-origin frame for narrow viewport coverage.
            if width < 500:
                body=f'<meta charset="utf-8"><iframe width="{width}" height="1000" srcdoc="{html.escape(body)}"></iframe>'
            file.write_text(body, encoding='utf-8')
            proc = subprocess.run([BROWSER, '--headless=new', '--disable-background-networking',
                                   '--no-first-run', '--no-default-browser-check', '--disable-gpu',
                                   '--user-data-dir='+str(Path(temp)/'profile'),
                                   '--window-size='+str(width)+',800', '--virtual-time-budget=2500',
                                   '--dump-dom', file.as_uri()], capture_output=True, timeout=45,
                                  creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
            title = re.search(r'<title>(.*?)</title>', proc.stdout.decode('utf-8','replace'))
            self.assertEqual(title.group(1) if title else proc.stderr.decode('utf-8','replace')[:300],
                             'smoke-passed')

    def test_workbench(self):
        page = self.workbench_page(MOCK)
        for width in (320, 375, 1366):
            with self.subTest(width=width):
                self.check_page(page, EXERCISE, width)

    def identity_page(self, setup):
        g=native_geometry((100,80,80),(2.,2.,2.))
        points=[[-15.,0.,0.],[15.,0.,0.]]
        cases=[native_case_entry(key,g,points,title=key) for key in ('ct01','ct02')]
        defaults=dict(st.BASE,phantom='case',case_id='ct01',layout='custom',points=points)
        mock=native_state_mock(cases,defaults)+"""
          const other='20261202-140000-abcdef01';
          const config={...nativeDefaults,case_id:'ct02',packets:400,long_run:true,
            scoring:{grid:{spacing_mm:'native'},storage:'standard',margin_mm:10}};
          const record=(key,state)=>({id:key,state,started:'2026-12-02 14:00:00',version:current.version,
            config:structuredClone(config),resumable:['paused','error','cancelled'].includes(state),
            report:state==='complete'?'results/'+key+'/report.html':'',progress:0,
            live:{packets:key===id?100:200,photons:key===id?960000:1920000}});
          const refresh=()=>document.dispatchEvent(new Event('visibilitychange'));
          const action=s=>document.querySelector('#flowNav [data-stage='+s+']').click();
        """+setup
        return self.workbench_page(mock)

    def test_result_identity_after_completion_expiry_and_manual_selection(self):
        page=self.identity_page("""
          current.running=record(id,'running');
          current.history=[record(other,'complete')];
        """)
        self.check_page(page,"""
          const selected=()=>get('flowResultList').querySelector('[aria-pressed=true]');
          const viewed=[];
          window.LmcEvaluation.open=opts=>viewed.push(opts);
          get('review').addEventListener('click',e=>e.preventDefault());
          current.running=null;
          current.history.unshift(record(id,'complete'));refresh();await wait();
          check(get('workspace').dataset.stage==='evaluate'&&get('report').href.includes(id),'new report');
          check(selected()?.dataset.task===id&&selected().parentElement.querySelector('a').href.includes(id),'same config selects new id');
          get('flowAssess').click();get('flowCompare').click();
          check(viewed.at(-1).id===id&&get('review').hash==='#'+id,'assessment and comparison always agree');
          const rows=get('flowResultList').querySelectorAll('button');
          check(rows.length===2&&rows[0].textContent!==rows[1].textContent,'distinguish same-minute results');
          rows[1].click();get('flowAssess').click();get('flowCompare').click();
          check(viewed.at(-1).id===other&&get('review').hash==='#'+other&&get('job').hidden,'manual result replaces old notice');
          const lost=current.history.pop();refresh();await wait();
          check(!selected()&&get('flowAssess').hidden&&get('flowHint').textContent.includes(other.slice(-8)),'expired result has no substitute');
          get('flowCompare').click();check(!get('review').hash,'expired comparison has no substitute');
          get('flowCatalog').click();
          check(viewed.at(-1).catalogOnly&&viewed.at(-1).caseId==='ct02'&&!viewed.at(-1).id,'explicit catalog');
          current.history.push(lost);refresh();await wait();
          check(selected()?.dataset.task===other,'same record returns after transient absence');
          action('compute');get('reset').click();
          check(get('caseSelect').value==='ct02'&&get('workspace').dataset.stage==='compute','reset preserves case');
          check(!pressed.some(x=>['run','resume'].includes(x[0])),'navigation never submits');
        """)

    def test_checkpoint_identity_on_apply_and_confirmation(self):
        page=self.identity_page("""
          current.history=[record(other,'paused'),record(id,'cancelled')];
        """)
        self.check_page(page,"""
          function load(){
            get('flowHistory').click();
            get('records').querySelectorAll('[data-act=load]')[1].click();
          }
          for(const status of ['cancelled','error','paused']){
            current.history[1]=record(id,status);refresh();await wait();load();await wait();
            check(!get('flowResume').hidden&&get('resume').hidden&&get('run').hidden,'one resume '+status);
            check(get('flowWhen').title===id&&get('flowBar').value===25,'pinned progress '+status);
            get('flowNew').click();get('advanced').click();get('applyOptions').click();await wait();
            check(!get('flowResume').hidden&&get('run').hidden,'untouched settings retain checkpoint '+status);
            get('flowResume').click();
            const caption=get('confirmText').textContent;
            check(caption.includes(id)&&caption.includes('960,000'),'id and saved photons '+status);
            get('confirmDialog').close();
          }
          get('flowResume').click();current.history.pop();refresh();await wait();
          get('confirmAction').click();await wait();
          check(!pressed.some(x=>x[0]==='resume')&&get('flowResume').hidden&&get('run').hidden,'expired checkpoint blocked');
          check(!get('flowNew').hidden&&get('flowHint').textContent.includes(id.slice(-8)),'expired choice explicit');
          get('flowNew').click();
          check(!get('run').hidden&&!pressed.some(x=>x[0]==='run'),'separate preparation never launches');
          current.history.push(record(id,'error'));refresh();await wait();load();
          get('flowNew').click();get('advanced').click();get('seed').value='3456';get('applyOptions').click();
          check(get('flowResume').hidden&&!get('run').hidden,'seed change must create a separate request');
          get('run').click();await wait();
          const cfg=JSON.parse(pressed.find(x=>x[0]==='run')[1]);
          check(cfg.seed===3456&&JSON.stringify(cfg.scoring)===JSON.stringify(config.scoring),'no implicit scoring defaults');
        """)

    def test_same_config_link_switch_and_changed_confirmation(self):
        page=self.identity_page("""
          current.history=[record(id,'paused'),record(other,'paused')];
          location.hash='view='+id;
        """)
        self.check_page(page,"""
          const aligned=key=>get('job').dataset.task===key&&get('flowWhen').title===key;
          check(aligned(id)&&get('flowBar').value===25,'first selected checkpoint');
          location.hash='view='+other;await wait();
          check(aligned(other)&&get('flowBar').value===50,'same parameters, different checkpoint');
          get('flowResume').click();
          check(get('confirmText').textContent.includes(other),'confirm second checkpoint');
          current.history[1].live={packets:300,photons:2880000};refresh();await wait();
          get('confirmAction').click();await wait();
          check(!pressed.some(x=>x[0]==='resume')&&!get('configError').hidden,'changed progress requires new confirmation');
          get('flowResume').click();
          check(get('confirmText').textContent.includes('2,880,000'),'updated saved photons');
          get('confirmAction').click();await wait();
          check(JSON.parse(pressed.find(x=>x[0]==='resume')[1]).id===other,'resume by exact id');
        """)

    def test_background_change_does_not_discard_edits(self):
        page=self.identity_page("""
          current.history=[record(id,'complete')];current.picker={state:'idle',serial:1};
        """)
        self.check_page(page,"""
          action('compute');get('advanced').click();get('seed').value='334455';
          current.picker={state:'done',serial:2,id:'ct01',message:'已导入'};
          refresh();await wait();
          check(get('optionsDialog').open&&get('caseSelect').value==='ct02','import does not replace CT under open editor');
          current.running=record(other,'running');current.running.config.case_id='ct01';
          refresh();await wait();
          check(get('optionsDialog').open&&get('seed').value==='334455'&&get('applyOptions').disabled&&
            get('job').dataset.task===other&&get('caseSelect').value==='ct02','running elsewhere keeps draft and locks commit');
          current.running=null;refresh();await wait();
          check(!get('applyOptions').disabled,'original settings unlocked');
          get('applyOptions').click();await wait();
          check(get('caseSelect').value==='ct02'&&get('advancedLabel').textContent.includes('334455'),'original edits apply to original case');
          check(!pressed.some(x=>['run','resume'].includes(x[0])),'no job creation');
        """)

    def test_external_active_job_and_batch_status(self):
        page=self.identity_page("""
          current.history=[record(id,'complete')];
          const read=window.fetch;
          window.fetch=async(url,opts)=>{
            if(url.endsWith('/run')){
              current.running=record(other,'running');current.running.config.engine='cpu';
              return Response.json({ok:true,id});
            }
            return read(url,opts);
          };
        """)
        self.check_page(page,"""
          action('compute');get('run').click();await wait();
          check(get('taskName').textContent.includes('CPU')&&get('flowFacts').textContent.includes('CPU')&&
            get('job').dataset.task===other&&get('flowFacts').textContent.includes(other.slice(-8)),'active id and engine override reuse');
          current.history.unshift({...current.running,state:'complete',report:'results/'+other+'/report.html'});
          current.running=null;current.experiment={id:'batch',done:8,total:14};refresh();await wait();
          check(get('fields').disabled&&get('tpsPercent').textContent.includes('8/14')&&
            Math.abs(get('tpsProgress').value-800/14)<.01,'batch progress between jobs');
        """)

    def test_workspace_navigation(self):
        geometry = native_geometry((7, 5, 3), (12, 16, 20))
        points = [[-20., -15., 0.], [20., 15., 0.]]
        cases = [native_case_entry(key, geometry, points, title=title, gtv_ml=1.1)
                 for key, title in [('ct00', '本机 A'), ('ct01', '本机 B')]]
        defaults = dict(st.BASE, phantom='case', case_id='ct00', points=points, layout='custom')
        history = [dict(id='20261201-120000-12345678', state='complete', config=defaults),
                   dict(id='20261201-120500-22345678', state='paused', config=dict(defaults, case_id='ct01'))]
        page = self.workbench_page(native_state_mock(cases, defaults, history))
        script = """
          const fire=(id,value,event='input')=>{
            get(id).value=value;
            get(id).dispatchEvent(new Event(event,{bubbles:true}));
          };
          const key=(el,k,ctrlKey=false)=>el.dispatchEvent(
            new KeyboardEvent('keydown',{key:k,ctrlKey,bubbles:true,cancelable:true}));
          const visibleRows=()=>get('records').querySelectorAll('article:not([hidden])');
          check(!get('run').disabled,'initial setup');
          check(get('gpuLoad').textContent==='—'&&get('gpuMemory').textContent==='—','missing GPU telemetry');
          const tabs=[...get('flowNav').querySelectorAll('button')];
          check(tabs.map(b=>b.dataset.stage).join(' ')==='case plan compute evaluate','four steps');
          check(get('tpsMenus').querySelectorAll(':scope>button').length===1&&!get('deskCommands'),'one toolbar');
          check(!get('flowImport').disabled&&!get('flowHistory').disabled,'import and history');
          check(get('loadGraph').hidden&&get('memGraph').hidden,'missing telemetry has no false bars');
          check(get('rtOpen').hidden,'no unlinked plan');
          const originalBoard=get('ctBoard');
          const grip=get('configGrip'),workspace=get('workspace');
          const doseProxy=get('gridShortcut');
          check(grip.getAttribute('aria-controls')==='config','settings grip');
          workspace.classList.add('rt-mode');
          await Promise.resolve();
          check(grip.getAttribute('aria-controls')==='rtPanel'&&grip.getAttribute('aria-label').includes('医院计划'),'review grip');
          check(doseProxy.title.includes('模拟剂量网格')&&doseProxy.title.includes('只读'),'separate RTDOSE from MC grid');
          workspace.classList.remove('rt-mode');
          await Promise.resolve();
          check(grip.getAttribute('aria-controls')==='config'&&!doseProxy.title.includes('只读'),'restore simulation');
          get('ctExpand').click();
          check(get('workspace').classList.contains('expanded'),'maximize from CT');
          get('deskReset').click();
          check(!get('workspace').classList.contains('expanded')&&originalBoard===get('ctBoard'),'restore shared board');
          const [cases,plan]=tabs,tools=get('flowTools');
          cases.focus();key(cases,'ArrowRight');
          check(document.activeElement===plan,'keyboard switch');
          tools.focus();key(tools,'ArrowDown');
          check(get('toolList').contains(document.activeElement),'menu keyboard open');
          key(document.activeElement,'Escape');
          check(get('toolList').hidden&&document.activeElement===tools,'menu keyboard close');
          if(get('treeToggle').getAttribute('aria-expanded')==='false')get('treeToggle').click();
          get('treeFilter').focus();
          check(document.activeElement===get('treeFilter')&&!get('treeContent').hidden,'open tree');
          fire('treeFilter','本机 b');
          check(get('caseTree').querySelectorAll('button').length===1,'filter tree');
          fire('treeFilter','');
          // A new digest invalidates the search even when the catalog id is unchanged.
          // A metadata-only relabel must keep the search.
          const updateCatalog=async()=>{
            document.dispatchEvent(new Event('visibilitychange'));await wait();
          };
          fire('roiSearch','Central');
          current.cases[0].title='本机 A · 重命名';
          current.gpu={name:'synthetic',utilization_pct:45,used_mib:null,total_mib:8192};
          await updateCatalog();
          check(get('roiSearch').value==='Central','relabel preserves ROI query');
          check(get('deviceMeter').title.startsWith('GPU · synthetic · '),'no invented GPU index on older telemetry');
          check(get('gpuLoad').textContent==='45%'&&get('gpuMemory').textContent==='—'&&get('memGraph').hidden,'missing memory cannot look like zero');
          current.cases[0].title='本机 A';
          current.cases[0].digest='changed-structure-set';
          delete current.gpu;
          await updateCatalog();
          check(get('caseSelect').value==='ct00'&&!get('roiSearch').value,'same id replacement resets search');
          if(innerWidth>1000 && innerHeight>=640){
            tabs[2].click();
            const r=get('run').getBoundingClientRect();
            check(r.height>0,'submit area is visible');
            check(r.bottom<=innerHeight && get('ctBoard').clientHeight>140,'viewport or submit area');
            get('packetShortcut').click();
            check(document.activeElement===get('packets'),'packet jump');
          }
          get('navCases').click();
          fire('caseFilter','本机 b');
          check(get('caseList').childElementCount===1,'case filtering');
          get('caseList').firstChild.click();
          check(get('caseSelect').value==='ct01' && !get('caseDialog').open,'select case');
          check(!get('ctBoard').hidden&&get('model').hidden&&!get('openCTView'),'embedded CT');
          key(document,'k',true);
          check(get('launchDialog').open,'Ctrl K');
          fire('launchInput','剂量网格');
          key(get('launchInput'),'Enter');
          check(get('optionsDialog').open&&!get('launchDialog').open,'grid entry');
          check(get('dosePitch').value==='native','retain native spacing');
          check(document.activeElement===get('dosePitch'),'focus grid');
          document.querySelector('[data-jump=seed]').click();
          check(document.activeElement===get('seed'),'jump to seed');
          get('optionsDialog').close();
          get('focusModel').click();
          check(get('workspace').classList.contains('expanded'),'expand');
          cases.click();
          check(!get('workspace').classList.contains('expanded')&&get('phantom').clientWidth,'expand to model');
          get('ctExpand').click();
          tabs[2].click();get('packetShortcut').click();
          check(!get('workspace').classList.contains('expanded')&&document.activeElement===get('packets'),'expand to photons');
          get('ctExpand').click();
          key(document,'Escape');
          check(!get('workspace').classList.contains('expanded'),'restore');
          get('findTool').click();
          fire('launchInput','报告');
          key(get('launchInput'),'ArrowDown');
          check(document.activeElement.closest('#launchList'),'navigate results');
          document.activeElement.click();
          check(get('historyDialog').open&&visibleRows().length===2,'history');
          fire('jobState','paused','change');
          check(visibleRows().length===1,'state filter');
          fire('jobFilter','本机 a');
          check(!visibleRows().length,'combine filters');
          fire('jobFilter','22345678');
          check(visibleRows().length===1,'id filter');
          check(document.documentElement.scrollWidth<=document.documentElement.clientWidth,'overflow');
          if(innerWidth>1000){
            location.hash='cases';
            await wait();
            check(get('caseDialog').open&&!get('historyDialog').open,'history to cases');
            location.hash='history';
            await wait();
            check(get('historyDialog').open&&!get('caseDialog').open,'cases to history');
          }
          get('historyDialog').close();
          fire('phantom','water','change');
          check(get('ctBoard').hidden&&!get('model').hidden&&!get('navCT'),'water preview');
          get('caseTree').querySelector('[data-case=ct00]').click();
          check(get('caseSelect').value==='ct00'&&!get('ctBoard').hidden,'tree switches from water to CT');
          fire('phantom','water','change');
          get('navCases').click();
          check(get('caseDialog').open,'case picker for non CT');
          get('caseDialog').close();
          get('navDose').click();
          check(!get('fixedGrid').hidden&&get('doseOptions').hidden,'fixed grid');
          get('optionsDialog').close();
          get('navPlan').click();
          check(get('pointDialog').open,'water point editor');
          if(innerWidth>1000){
            location.hash='cases';
            await wait();
            check(get('pointDialog').open&&!get('caseDialog').open,'protect unfinished edits');
          }
          check(pressed.length===0,'navigation dispatched a command');
        """
        for width in (320, 1280, 1920):
            with self.subTest(width=width):
                self.check_page(page, script, width)

    def test_folder_import_return(self):
        g = native_geometry((7, 5, 3), (12, 16, 20))
        entry = native_case_entry("ct55", g, [], title="扫描后载入")
        entry["structures"] = [
            dict(index=0, name="PTV", role="GTV", ct_fraction=1.),
            dict(index=1, name="Body", role="OAR", ct_fraction=1., scan_edges=["z_min","z_max"]),
            dict(index=2, name="BowelBag", role="OAR", ct_fraction=1., inner_slices=[2])]
        mock = native_state_mock([], st.BASE) + """
        current.picker={state:'idle',serial:0,id:'',message:''};
        const savedFetch=window.fetch;
        window.fetch=async(url,args)=>{
          if(url.endsWith('/import')){
            pressed.push(['import',JSON.parse(args.body)]);
            current.cases=[__ENTRY__];
            current.picker={state:'ready',serial:1,id:'ct55',message:'已导入'};
            return Response.json({ok:true});
          }
          return savedFetch(url,args);
        };
        """.replace('__ENTRY__',json.dumps(entry))
        verify = """
          await wait();
          check(pressed.length===1 && pressed[0][0]==='import','one import request');
          check(Object.keys(pressed[0][1]).length===0,'no paths through HTTP');
          check(get('phantom').value==='case'&&get('caseSelect').value==='ct55','quick import');
          check(!get('caseDialog').open&&!get('planTools').hidden,'return to workspace');
          check(get('run').disabled&&get('runLabel').textContent==='请先布球','pending layout');
            check(get('caseDetails').open&&get('structureInfo').textContent.includes('Body（首层、末层）'),
                  'show edge ROI');
            check(!get('caseDetails').classList.contains('incomplete')&&
                  get('structureInfo').textContent.includes('BowelBag 第 2 层'),'full coverage with inner ring');
        """
        commands = {
            "case dialog": """get('navCases').click();
                            check(!get('importLocal').disabled,'folder command unavailable');
                            get('importLocal').click();""",
            "case tree": "get('flowImport').click();",
            "quick find": """get('findTool').click();
                            get('launchList').querySelector('button').click();
                            check(get('caseDialog').open,'search leads to case dialog');
                            get('importLocal').click();""",
        }
        for name, command in commands.items():
            with self.subTest(entry=name):
                self.check_page(self.workbench_page(mock), command + verify)

    def test_native_workbench(self):
        geometry_a = native_geometry((7, 5, 3), (12, 16, 20))   # half 42 x 40 x 30 mm
        geometry_bad = native_geometry((7, 5, 3), (6, 8, 10))  # half 21 x 20 x 15 mm
        inside = [[-20.0, -15.0, 0.0], [20.0, 15.0, 0.0]]
        boundary = [[-29.5, -27.5, 0.0], [29.5, 27.5, 0.0]]    # |p| + 12.5 == half
        outside = [[-30.0, 0.0, 0.0], [30.0, 0.0, 0.0]]       # legal on old 300 mm, not native
        cases = [native_case_entry('ct00', geometry_a, inside, title='原生网格模型', gtv_ml=1.1),
                 native_case_entry('ct01', geometry_bad, outside, title='越界模型', gtv_ml=0.4),
                 native_case_entry('ct02', geometry_a, boundary, title='边界模型', gtv_ml=0.7)]
        defaults = dict(st.BASE, phantom='case', case_id='ct00', points=inside, layout='custom')
        page = self.workbench_page(native_state_mock(cases, defaults))
        exercise = """
          const set=(id,x,type='input')=>{get(id).value=x;get(id).dispatchEvent(new Event(type))};
          const w=()=>check(document.documentElement.scrollWidth<=document.documentElement.clientWidth,'overflow '+innerWidth);
          await wait();
          check(!get('ctBoard').hidden&&!get('ctLayer'),'direct review');
          check(get('caseSelect').value==='ct00','initial case '+get('caseSelect').value);
          check(get('caseInfo').textContent.includes('原生网格 7 × 5 × 3'),'case shape '+get('caseInfo').textContent);
          check(get('caseInfo').textContent.includes('12 × 16 × 20'),'case spacing '+get('caseInfo').textContent);
          check(get('caseInfo').textContent.includes('84 × 80 × 60'),'case extent '+get('caseInfo').textContent);
          check(get('protocol').textContent.includes('原生 CT 网格 7 × 5 × 3'),'protocol '+get('protocol').textContent);
          check(!get('protocol').textContent.includes('旧版 300'),'native protocol');
          check(get('fitLabel').textContent==='CT 网格全景','fit label '+get('fitLabel').textContent);
          check(get('cost').textContent.includes('标准模式')&&get('cost').textContent.includes('4.7 KB')&&
                get('cost').textContent.includes('1.7 KB'),'cost '+get('cost').textContent);
          set('caseSelect','ct02','change');
          check(get('configError').hidden&&get('caseSelect').value==='ct02','boundary accepted '+get('configError').textContent);
          check(get('caseInfo').textContent.includes('2 个球心'),'boundary case info '+get('caseInfo').textContent);
          set('caseSelect','ct01','change');
          check(!get('configError').hidden,'reject out-of-bounds');
          check(get('configError').textContent.includes('CT 网格')&&get('configError').textContent.includes('12.5'),
                'bounds message '+get('configError').textContent);
          check(get('caseInfo').textContent.includes('7 × 5 × 3'),'state retained after rejection');
          set('caseSelect','ct00','change');
          check(get('configError').hidden,'recover '+get('configError').textContent);
          set('phantom','water','change');
          check(get('protocol').textContent.endsWith('剂量网格边长 1 mm'),'water protocol '+get('protocol').textContent);
          check(get('fitLabel').textContent==='完整水箱','water fit '+get('fitLabel').textContent);
          get('edit').click();
          check(get('pointDialog').open,'water editor');
          {const input=get('rows').querySelector('input');input.value='131';input.dispatchEvent(new Event('input',{bubbles:true}));}
          check(!get('pointError').hidden&&get('pointError').textContent.includes('130'),'water ±130 '+get('pointError').textContent);
          get('pointDialog').close();
          set('phantom','case','change');
          check(get('caseInfo').textContent.includes('原生网格 7 × 5 × 3'),'back to native '+get('caseInfo').textContent);
          w();
        """
        for width in (375, 1366):
            with self.subTest(width=width):
                self.check_page(page, exercise, width)

    def test_default_grouping_only_for_new_supported_study(self):
        g=native_geometry((100,80,80),(2.,2.,2.))
        points=[[-15.,0.,0.],[15.,0.,0.]]
        entry=native_case_entry("ct00",g,points)
        defaults=dict(st.BASE,phantom="case",case_id="ct00",points=points,layout="custom")
        mock=native_state_mock([entry],defaults)+"\ncurrent.flight_capabilities="+json.dumps(st.flight_capabilities())+";"
        self.check_page(self.workbench_page(mock),"""
          document.querySelector('#flowNav [data-stage="compute"]').click();
          const total=get('packets').value;
          const engine=x=>document.querySelector('#engine [data-value="'+x+'"]').click();
          const submit=async()=>{
            let cfg;
            const original=window.fetch;
            window.fetch=async(url,args)=>{
              if(url.endsWith('/run')){
                cfg=JSON.parse(args.body);
                return Response.json({error:'captured'},{status:400});
              }
              return original(url,args);
            };
            get('run').click();await wait();window.fetch=original;
            check(!!cfg,'expected an explicit request');return cfg;
          };
          check(!get('flightMode')&&get('engine').children.length===2,'no algorithm picker');
          engine('cpu');engine('gpu');
          check(get('packets').value===total,'restore requested total');
          check(!pressed.some(x=>x[0]==='run'),'switching never launches');
          const first=await submit();
          check(first.engine==='gpu'&&first.flight==='grouped','new fixed study');
          engine('cpu');const ref=await submit();
          check(ref.engine==='cpu'&&!('flight' in ref)&&ref.packets===first.packets,'CPU same packets, no GPU mode');
          engine('gpu');get('adaptive').click();const ad=await submit();
          check(ad.engine==='gpu'&&ad.adaptive&&!('flight' in ad),'auto compatible adaptive mode');
          get('adaptive').click();const last=await submit();
          check(last.flight==='grouped'&&last.packets===first.packets,'restore fixed GPU');
        """,1366)

    def test_regional_opt_in_preserves_budget_and_drivers(self):
        g=native_geometry((100,80,80),(2.,2.,2.))
        points=[[-15.,0.,0.],[15.,0.,0.]]
        entry=native_case_entry("ct00",g,points)
        defaults=dict(st.BASE,phantom="case",case_id="ct00",points=points,layout="custom")
        mock=native_state_mock([entry],defaults)+"\ncurrent.flight_capabilities="+json.dumps(st.flight_capabilities())+";"
        self.check_page(self.workbench_page(mock),"""
          document.querySelector('#flowNav [data-stage="compute"]').click();
          const row=get('regionalOptions'),box=get('regionalPrecision'),input=get('packets');
          const getCfg=async()=>{
            let cfg;
            const original=window.fetch;
            window.fetch=async(url,args)=>{
              if(url.endsWith('/run')){
                cfg=JSON.parse(args.body);
                return Response.json({error:'captured'},{status:400});
              }
              return original(url,args);
            };
            get('run').click();await wait();window.fetch=original;
            check(!!cfg,'no configuration submitted');return cfg;
          };
          check(row.hidden&&!box.checked,'fixed budget by default');
          get('adaptive').click();
          check(!row.hidden&&!box.disabled&&!box.checked,'opt-in for scored CT');
          const before=input.value;
          box.click();
          check(input.value===before&&input.min==='4000','no implicit increase');
          check(get('run').disabled&&!get('packetError').hidden,'insufficient budget blocked');
          input.value=4200;input.dispatchEvent(new Event('input',{bubbles:true}));
          const gpu=await getCfg();
          check(gpu.flight==='grouped'&&gpu.packets===4200&&gpu.adaptive&&gpu.scoring.precision==='regional-v1','regional GPU');
          document.querySelector('#engine [data-value="cpu"]').click();
          const cpu=await getCfg();
          check(!('flight' in cpu)&&cpu.engine==='cpu'&&cpu.scoring.precision==='regional-v1','regional CPU');
          get('adaptive').click();
          const fixed=await getCfg();
          check(row.hidden&&!box.checked&&!fixed.adaptive&&!('precision' in fixed.scoring),'old request retained');
        """,1366)

    def test_load_native_history_preserves_flight(self):
        g=native_geometry((100,80,80),(2.,2.,2.))
        points=[[-15.,0.,0.],[15.,0.,0.]]
        entry=native_case_entry("ct00",g,points)
        base=dict(st.BASE,phantom="case",case_id="ct00",points=points,layout="custom",
                  scoring=dict(grid=dict(spacing_mm="native"),storage="standard"))
        for mode in ("standard","hybrid","grouped","walk","woodcock"):
            previous=dict(base)
            if mode!="standard":
                previous["flight"]=mode
            saved=dict(id="20261201-120000-12345678",state="complete",config=previous,version="test")
            mock=(native_state_mock([entry],st.BASE,[saved])+"\ncurrent.flight_capabilities="+
                  json.dumps(st.flight_capabilities())+";location.hash='view='+id;")
            with self.subTest(mode=mode):
                self.check_page(self.workbench_page(mock),"""
                  check(!get('flightMode')&&get('engine').children.length===2,'no version list');
                  check(!pressed.some(x=>x[0]==='run'),'view must not launch');
                  document.querySelector('#flowNav [data-stage="compute"]').click();
                  document.querySelector('#engine [data-value="cpu"]').click();
                  document.querySelector('#engine [data-value="gpu"]').click();
                  get('run').click();await wait();
                  const event=pressed.find(x=>x[0]==='run');
                  check(event&&((JSON.parse(event[1]).flight??'standard')==='MODE'),'historical GPU request');
                  check((current.history[0].config.flight??'standard')==='MODE','unchanged snapshot');
                """.replace('MODE',mode),1366)

    def test_existing_pair_can_resume_but_cannot_launch_new_pair(self):
        g=native_geometry((100,80,80),(2.,2.,2.))
        entry=native_case_entry("ct00",g,[[-15.,0.,0.],[15.,0.,0.]])
        cfg=dict(st.BASE,phantom="case",case_id="ct00",points=entry["points"],layout="custom",
                 engine="pair",flight="woodcock",long_run=True,
                 scoring=dict(grid=dict(spacing_mm="native"),storage="standard"))
        saved=dict(id="20261201-120000-12345678",state="paused",resumable=True,config=cfg,version="test")
        mock=(native_state_mock([entry],st.BASE,[saved])+"\ncurrent.flight_capabilities="+
              json.dumps(st.flight_capabilities())+";location.hash='view='+id;")
        self.check_page(self.workbench_page(mock),"""
          const snapshot=JSON.stringify(current.history);
          document.querySelector('#flowNav [data-stage="compute"]').click();
          if(!get('flowNew').hidden)get('flowNew').click();
          check(!get('engineNotice').hidden&&get('run').disabled,'explicit device required for new runs');
          check(!get('engine').querySelector('[aria-pressed="true"]'),'a historical pair is not a single-device run');
          get('run').click();await wait();
          check(!pressed.some(x=>x[0]==='run'),'no accidental new dual run');
          document.querySelector('#engine [data-value="gpu"]').click();
          check(get('engineNotice').hidden&&!get('run').disabled,'explicit GPU choice');
          get('run').click();await wait();
          const cfg=JSON.parse(pressed.find(x=>x[0]==='run')[1]);
          check(cfg.engine==='gpu'&&cfg.flight==='grouped'&&cfg.seed===current.history[0].config.seed,'new task');
          check(JSON.stringify(current.history)===snapshot,'saved pair untouched');
        """,1366)
        self.check_page(self.workbench_page(mock),"""
          get('history').click();
          const resume=document.querySelector('[data-act="resume"]');
          check(resume&&!resume.disabled,'resume remains available');
          resume.click();await wait();
          check(get('confirmDialog').open&&!pressed.some(x=>x[0]==='resume'),'confirm original pair first');
          get('confirmAction').click();await wait();
          const cfg=JSON.parse(pressed.find(x=>x[0]==='resume')[1]);
          check(Object.keys(cfg).join(',')==='id'&&cfg.id===id,'resume original by id');
          check(!pressed.some(x=>x[0]==='run')&&current.history[0].config.engine==='pair','no resubmission');
        """,1366)

    def test_study_settings_and_partial_coverage(self):
        g=native_geometry((100,80,80),(2.,2.,2.))
        points=[[x,0.,0.] for x in [-45.,-15.,15.,45.]]
        case=native_case_entry("ct00",g,points)
        case["point_targets"]=[0,0,1,1]
        case["structures"]=[dict(index=i,role="GTV" if i<2 else "OAR",name=name,ct_fraction=1.)
                            for i,name in enumerate(["A","B","Lung"])]
        defaults=dict(st.BASE,phantom="case",case_id="ct00",points=points,layout="custom")
        preview=dict(ok=True,coverage=dict(state="full",fraction=1.),
                     scoring=dict(stored_cells=1728,block_bytes=55296,final_map_bytes=30,disk_bytes=9e8),
                     structures=[dict(item,state="full" if i<2 else "partial",fraction=1. if i<2 else .35)
                                 for i,item in enumerate(case["structures"])])
        mock=native_state_mock([case],defaults).replace(
            "if(action==='state')", "if(action==='grid-preview')return Response.json("+
            json.dumps(preview)+");if(action==='state')")
        page=self.workbench_page(mock)
        exercise="""
          const click=id=>get(id).click();
          const set=(id,x)=>{get(id).value=x;get(id).dispatchEvent(new Event('input',{bubbles:true}))};
          document.querySelector('#flowNav [data-stage="compute"]').click();
          check(get('longRun').checked&&get('longRun').disabled,'checkpoint');
          const target=get('packets').value;
          const engine=value=>document.querySelector('#engine [data-value="'+value+'"]').click();
          check(!get('flightMode')&&!get('engineNotice').textContent,'no version list');
          engine('cpu');engine('gpu');
          check(get('packets').value===target,'preserve total on engine change');
          click('adaptive');
          check(!get('run').disabled,'automatic adaptive mode');
          click('adaptive');
          check(get('packets').value===target&&!get('run').disabled,'restore fixed');
          click('advanced');
          check(get('doseMode').value==='study'&&get('studyStorage').value==='standard','defaults');
          check(get('studyMargin').value==='10','default margin');
          set('studyStorage','compact');
          check(get('selectionSettings').hidden,'hide selection');
          set('studyStorage','full');
          check(get('doseCost').textContent.includes('逐批'),'report estimated bytes');
          set('studyStorage','standard');
          set('studyMargin',7.5);
          set('studyBoxes','-15 15 -25 25 -17 17');
          get('studyOrgans').querySelector('input').click();
          const lung=get('studyLimits').querySelector('[data-scope="organs"]');
          lung.parentElement.querySelector('input[type=checkbox]').click();
          lung.value=2;
          set('studyPackets',140);
          click('applyOptions');
          check(!get('doseIssue').hidden&&get('optionsDialog').open,'segment validation');
          set('studyPackets',200);
          click('doseLocal');set('minX',-60);
          click('studyEstimate');await wait();
          check(get('studyBudget').textContent.includes('1,728'),'storage preview');
          check(get('optionsDialog').scrollWidth<=get('optionsDialog').clientWidth,'form overflow');
          click('applyOptions');await wait();
          check(get('doseCoverage').textContent.includes('Lung 35%'),'coverage warning');
          click('applyOptions');await wait();
          check(get('structureInfo').textContent.includes('Lung 35%'),'preview');
          check(!get('run').disabled,'automatic support for custom segment size');
          click('run');await wait();
          const cfg=JSON.parse(pressed.at(-1)[1]),o=cfg.scoring;
          check(!cfg.flight&&!cfg.dose_grid&&cfg.long_run&&o.grid.bounds_rel_mm[0][0]===-60,'single mesh');
          check(o.limits.organs.Lung===.02&&o.segment_packets===200,'limits');
          check(o.organs[0]==='Lung'&&o.margin_mm===7.5&&o.extra_boxes[0][2][1]===17,'storage');
        """
        for width in (375,1366):
            with self.subTest(width=width):
                self.check_page(page,exercise,width)

    def test_dose_grid_in_native_case(self):
        g = native_geometry((600, 160, 80), (.1, .5, 1.))
        points = [[-14., 0., 0.], [14., 0., 0.]]
        cases = [native_case_entry(key, g, points) for key in ("ct00", "ct01")]
        defaults = dict(st.BASE, phantom="case", case_id="ct00", points=points, layout="custom")
        mock = native_state_mock(cases, defaults).replace(
            "if(action==='state')", "if(action==='grid-preview')return Response.json("
            "{ok:true,coverage:{state:'partial',fraction:.625}});if(action==='state')")
        page = self.workbench_page(mock)
        exercise = """
          const set=(id,x,type='input')=>{get(id).value=x;get(id).dispatchEvent(new Event(type,{bubbles:true}))};
          const click=id=>get(id).click();
          const prec='0.1 × 0.5 × 1';
          check(get('protocol').textContent.includes(prec)&&get('caseInfo').textContent.includes(prec),'spacing');
          click('advanced');
          check(!get('doseOptions').hidden&&get('dosePitch').value==='native','native default');
          check(get('dosePitch').options[0].textContent.includes(prec),'precise option');
          check(get('doseMode').value==='study','default scoring');
          set('doseMode','reference');
          set('dosePitch','custom');
          set('doseX','.00001');click('applyOptions');
          check(get('optionsDialog').open&&!get('doseIssue').hidden,'allocation limited');
          set('doseX','.1');set('doseY','.2');set('doseZ','.25');
          click('doseLocal');
          set('minX',-31);click('applyOptions');
          check(get('doseIssue').textContent.includes('X'),'reject invalid box');
          set('minX',-5);set('maxX',5);
          check(get('doseShape').textContent.includes('100 × 400 × 320'),'custom '+get('doseShape').textContent);
          check(get('optionsDialog').scrollWidth<=get('optionsDialog').clientWidth,'grid overflow');
          click('applyOptions');await wait();
          check(!get('doseWarning').hidden&&get('doseCoverage').textContent.includes('62.5%'),'partial');
          click('doseExpand');check(!get('doseLocal').checked&&get('doseWarning').hidden,'expand');
          set('dosePitch','2');click('applyOptions');await wait();
          check(get('protocol').textContent.includes('全域计分对照 2 × 2 × 2'),'preset');
          click('longRun');check(!get('run').disabled&&get('longRun').checked,'dual grid checkpoints');click('longRun');
          set('caseSelect','ct01','change');
          check(!get('protocol').textContent.includes('计分对照'),'clear on case change');
          click('advanced');set('doseMode','reference');click('doseLocal');set('minX',0);
          click('applyOptions');await wait();click('applyOptions');await wait();
          check(get('protocol').textContent.includes('局部计分对照 '+prec),'keep '+get('protocol').textContent+' / '+
            get('doseIssue').textContent+' / '+get('optionError').textContent+' / '+get('applyOptions').textContent);
          document.querySelector('#flowNav [data-stage="compute"]').click();
          click('run');await wait();
          const p=JSON.parse(pressed.at(-1)[1]);
          check(p.case_id==='ct01' && p.dose_grid.spacing_mm==='native' &&
            JSON.stringify(p.dose_grid.bounds_rel_mm)==='[[0,30],[-40,40],[-40,40]]','grid request');
        """
        for width in (375, 1366):
            with self.subTest(width=width):
                self.check_page(page, exercise, width)

    def test_structure_coverage_before_run(self):
        g = native_geometry((100, 80, 80), (2., 2., 2.))
        points = [[x,0.,0.] for x in [-45.,-15.,15.,45.]]
        case = native_case_entry("ct00",g,points)
        case["point_targets"] = [0,0,1,1]
        case["structures"] = [dict(index=i,role="GTV" if i<2 else "OAR",name=name,
                                   ct_fraction=1.) for i,name in enumerate(["A","B","Lung"])]
        defaults = dict(st.BASE, phantom="case", case_id="ct00", points=points, layout="custom")
        preview = dict(ok=True, coverage=dict(state="full",fraction=1.),
                       structures=[dict(item,state="full" if i<2 else "partial",fraction=1. if i<2 else .35)
                                   for i,item in enumerate(case["structures"])])
        mock = native_state_mock([case], defaults).replace(
            "if(action==='state')", "if(action==='grid-preview')return Response.json("+
            json.dumps(preview)+");if(action==='state')")
        page = self.workbench_page(mock)
        self.check_page(page, """
          const click=id=>get(id).click();
          check(get('structureInfo').textContent.includes('Lung 100%'),'full organ preview');
          if(!get('lines').checked)click('lines');
          check(get('planLabel').textContent.includes('2 条近邻线'),'edges '+get('planLabel').textContent);
          const limit=()=>{click('doseLocal');get('minX').value=-60;
              get('minX').dispatchEvent(new Event('input',{bubbles:true}));};
          click('advanced');get('doseMode').value='reference';limit();click('applyOptions');await wait();
          check(!get('doseWarning').hidden&&get('doseCoverage').textContent.includes('Lung 35%'),
                'partial organ with full GTV '+get('doseCoverage').textContent);
          click('doseExpand');check(!get('doseLocal').checked,'expand');
          limit();click('applyOptions');await wait();click('applyOptions');await wait();
          check(get('structureInfo').textContent.includes('Lung 35%'),'partial preview');
          document.querySelector('#flowNav [data-stage="compute"]').click();
          click('run');await wait();
          const p=JSON.parse(pressed.at(-1)[1]);
          check(JSON.stringify(p.point_targets)==='[0,0,1,1]'&&p.dose_grid.bounds_rel_mm[0][0]===-60,
                'owners and crop');
        """)

    def test_raw_viewer(self):
        mock = MOCK
        mock += """
          const done={id,started:'2026-12-01 12:00:00',state:'complete',version:'test',
                      config:current.defaults,report:'report.html'};
          const pairId='20261201-120100-11111111',badId='20261201-120200-22222222';
          current.history=[done,{...done,id:pairId,config:{...done.config,engine:'pair'}},
                            {...done,id:badId},{...done,id:'20261201-120300-33333333',
                            config:{...done.config,spectrum:'mono'}}];
          const mockState=window.fetch, reads=[];
          window.fetch=async(url,args)=>{
            if(!url.includes('/plane/'))return mockState(url,args);
            if(args.headers['X-Lattice']!=='1')throw Error('header');
            reads.push(url);
            const code=url.includes(pairId)?'__PAIR__':url.includes(badId)?'__DIFFERENT__':'__ONE__';
            return new Response(Uint8Array.from(atob(code),c=>c.charCodeAt(0)));
          };
        """.replace('__PAIR__',example_plane(True)).replace('__DIFFERENT__',example_plane(
            different_ct=True)).replace('__ONE__',example_plane())
        page = self.workbench_page(mock)
        exercise = """
          const value=(name,v)=>{get(name).value=v;get(name).dispatchEvent(new Event('change'))};
          const color=(name,x)=>get(name).getContext('2d').getImageData(x,150,1,1).data.join(',');
          const dialog=get('rawDialog'),body=dialog.querySelector('.dialog-body');
          const ready=async()=>{
            await wait();
            for(let i=0;i<4&&dialog.querySelector('[aria-busy="true"]');++i)await wait();
          };
          get('history').click();
          document.querySelector('[data-dose="'+id+'"]').click();
          await ready();
          check(dialog.open&&get('rawLeftCount').textContent.includes('1 / 2'),get('rawStatus').textContent||'count');
          check(get('rawPeer').length===4,'filter spectrum');
          check(body.scrollWidth<=body.clientWidth+1,'viewer overflow '+body.scrollWidth+'/'+body.clientWidth);
          get('rawOutline').click();
          check(color('rawLeft',150)!==color('rawRight',150),'CT backdrop');
          get('rawZero').click();
          check(color('rawLeft',150)==='255,57,198,255'&&color('rawLeft',151)!=='255,57,198,255','target marking');
          check(color('rawLeft',149)!=='255,57,198,255','outside target');
          value('rawPeer','2');await ready();
          check(get('rawRightCount').textContent.includes('0 / 2')&&
                color('rawRight',150)!=='255,57,198,255','pair CPU volume');
          value('rawMax','0.05');
          check(get('rawPeak').textContent==='0.05'&&color('rawRight',150)==='197,32,30,255','shared scale');
          value('rawAxis','xz');await ready();
          check(reads.slice(-2).every(u=>u.endsWith('/plane/xz/'+get('rawSlice').value)),'synchronized plane');
          get('rawForward').click();await ready();
          const coord=get('rawValue').textContent.split(' mm')[0];
          value('rawAxis','yz');await ready();
          check(get('rawValue').textContent.split(' mm')[0]===coord&&get('rawSite').value==='-1','free point');
          value('rawPeer','3');await ready();
          check(!get('rawLeftCount').textContent&&get('rawStatus').textContent.includes('未能核对'),'CT mismatch');
          dialog.close();
          check(!pressed.length,'no simulation requests');
        """
        for width in (320,1366):
            with self.subTest(width=width):
                self.check_page(page,exercise,width)

    def test_native_raw_viewer(self):
        with tempfile.TemporaryDirectory(prefix="lattice-ui-") as temp:
            fixture = build_native_fixture(temp)
            shape = fixture["shape"]
            planes = {}
            for axis, normal in (("xy", 2), ("xz", 1), ("yz", 0)):
                for cell in range(shape[normal]):
                    planes[f"{axis}/{cell}"] = base64.b64encode(fixture["images"].bytes(axis, cell)).decode()
            close_fixture(fixture)
            entry = native_case_entry("ct00", fixture["geometry"], fixture["points"],
                                      z_mm=0.0, z_index=1, gtv_ml=1.5, title="原生模型")
            job_config = dict(st.BASE, phantom="case", case_id="ct00", layout="custom",
                              points=fixture["points"], engine="pair", spectrum="6mv",
                              packets=400, adaptive=False, flight="standard")
            done = dict(id="20261201-120000-12345678", started="2026-12-01 12:00:00",
                        state="complete", version="test", config=job_config, report="report.html")
            mock = native_state_mock([entry], dict(st.BASE), history=[done], planes=planes)
            page = self.workbench_page(mock)
            exercise = """
              const value=(name,v)=>{get(name).value=v;get(name).dispatchEvent(new Event('change'))};
              const dialog=get('rawDialog'),body=dialog.querySelector('.dialog-body');
              const ready=async()=>{await wait();for(let i=0;i<5&&dialog.querySelector('[aria-busy="true"]');++i)await wait();};
              get('history').click();
              document.querySelector('[data-dose="'+id+'"]').click();
              await ready();
              check(dialog.open,'raw dialog');
              check(get('rawLeft').width===7&&get('rawLeft').height===5,'xy dims '+get('rawLeft').width+'x'+get('rawLeft').height);
              check(get('rawLeft').style.aspectRatio.replace(/\\s+/g,'')==='7/5','xy aspect '+get('rawLeft').style.aspectRatio);
              {const r=get('rawLeft').getBoundingClientRect();check(Math.abs(r.width/r.height-7/5)<0.08,'xy box aspect '+r.width+'/'+r.height);}
              check(get('rawSlice').max==='2'&&get('rawSlice').value==='1','xy slice '+get('rawSlice').max+'/'+get('rawSlice').value);
              check(get('rawCoord').textContent==='Z = 0 mm','xy coord '+get('rawCoord').textContent);
              check(get('rawLeftCount').textContent.includes('4 格'),'targets '+get('rawLeftCount').textContent);
              check(get('rawValue').textContent.includes('(-6, 0, 0) mm'),'voxel centre '+get('rawValue').textContent);
              check(get('rawValue').textContent.includes('0.370000'),'gpu value '+get('rawValue').textContent);
              check(get('rawNote').textContent.includes('原始体素读数（6 × 8 × 10 毫米）'),'note '+get('rawNote').textContent);
              value('rawPeer','1');await ready();
              check(get('rawValue').textContent.includes('1.37000'),'cpu offset '+get('rawValue').textContent);
              get('rawLeft').dispatchEvent(new KeyboardEvent('keydown',{key:'ArrowRight'}));
              check(get('rawValue').textContent.includes('(0, 0, 0) mm'),'x step '+get('rawValue').textContent);
              check(get('rawValue').textContent.includes('0.520000')&&get('rawValue').textContent.includes('1.52000'),
                    'column step '+get('rawValue').textContent);
              value('rawAxis','xz');await ready();
              check(get('rawLeft').width===7&&get('rawLeft').height===3,'xz dims '+get('rawLeft').width+'x'+get('rawLeft').height);
              check(get('rawSlice').max==='4','xz slice max '+get('rawSlice').max);
              check(get('rawCoord').textContent==='Y = 0 mm','xz coord '+get('rawCoord').textContent);
              value('rawAxis','yz');await ready();
              check(get('rawLeft').width===5&&get('rawLeft').height===3,'yz dims '+get('rawLeft').width+'x'+get('rawLeft').height);
              check(get('rawSlice').max==='6','yz slice max '+get('rawSlice').max);
              check(get('rawCoord').textContent==='X = -6 mm','yz coord '+get('rawCoord').textContent);
              check(body.scrollWidth<=body.clientWidth+1,'viewer overflow '+body.scrollWidth+'/'+body.clientWidth);
              dialog.close();
              check(!pressed.length,'no simulation requests');
            """
            for width in (320, 1366):
                with self.subTest(width=width):
                    self.check_page(page, exercise, width)

    def test_report(self):
        n=st.MAX_PACKETS
        stats = {'gpu':dict(mean=1,rse=.01,blocks=[1]*(n//50))}
        device = dict(device='synthetic',packets=n,photons=st.photons_per_packet(st.SEVEN)*n,
                      blocks=n//50,met=False,steps=912345678901,iterations=10,
                      source_hash='demo',interactions=[0],material_mev=[0.])
        m = dict(config=dict(st.BASE,packets=n,long_run=True,adaptive=True),
                 labels=['水'],density_g_cm3=[1],material_voxels=[300**3],devices={'gpu':device},
                 long_run=dict(segments=141,worst_rse=.09,region_rse=.02),
                 locations=[dict(label='核心 1',center=[0,0,0],kind=0,voxels=1,
                                 gpu={'dose':1,'rse':.01})],
                 summaries=[dict(label=label,n=1,gpu=1) for label in ['核心','内壳','外壳','中点']],
                 statistics=dict(paired=False,block_packets=50,regions=[stats]*4,core_mid_ratio=stats))
        slices = dict(initial=0,indices={'xz':[150]},data={'xz/150':base64.b64encode(
            zlib.compress(bytes(300*300*8))).decode()})
        page = source('result.html').replace('@@CSS@@',source('inspect.css')).replace('@@JS@@',source('inspect.js'))
        page = page.replace('@@MEASUREMENT@@',json.dumps(m)).replace('@@SECTIONS@@',json.dumps(slices))
        self.check_page(page, """
          check(get('failure').hidden,'report');
          check(get('caption').textContent.includes('未全部达成'),'unmet status');
          check(get('accumulation').textContent.includes('9.00%'),'RSE');
          check(get('batchValue').textContent.includes('10,718,400,000'),'64-bit photon count');
          get('cumulative').value=1;get('cumulative').dispatchEvent(new Event('input'));
          check(get('batchValue').textContent.includes('487,200'),'batch selector');
          check(get('doseModeBox').hidden,'CT-only controls');
        """)
        m['config'].update(phantom='case',case_id='ct00',flight='woodcock')
        m['devices']['gpu']['flight']=dict(mode='woodcock',real=123456,exits=123,nulls=234)
        m['case']=dict(grid_mm=3,model_shape=[300]*3,contours=1,gtv_ml=.002,overlay_ml=.002,
                       ct_cells=100**3,cuts=[-800,-200,40,150],unit='HU')
        m['precision_review']=[dict(label='核心',count=2,goal=.01,gpu=dict(passed=1,missing=1,worst=.008))]
        m['devices']['gpu']['gtv']=dict(mean=1)
        m['locations'][0]['in_gtv']=1
        m['statistics']['gtv']=stats
        slices=dict(initial=0,indices={'xy':[150]},data={'xy/150':example_plane()})
        page = source('result.html').replace('@@CSS@@',source('inspect.css')).replace('@@JS@@',source('inspect.js'))
        page = page.replace('@@MEASUREMENT@@',json.dumps(m)).replace('@@SECTIONS@@',json.dumps(slices))
        self.check_page(page, """
          const mode=v=>{get('doseMode').value=v;get('doseMode').dispatchEvent(new Event('change'))};
          const rgb=x=>document.querySelector('.slice').getContext('2d').getImageData(x,150,1,1).data.join(',');
          await wait();
          check(get('failure').hidden&&!get('doseModeBox').hidden,'CT controls '+get('failure').textContent);
          check(get('caption').textContent.includes('Woodcock')&&document.body.innerText.includes('123,456'),'Woodcock marker and real count');
          check(!get('precisionReview').hidden&&get('precisionRows').textContent.includes('未定 1 处'),'precision table');
          mode('zeros');
          check(get('pitch').value==='1'&&get('pitch').disabled,'raw pitch');
          check(get('zeroInfo').textContent.includes('GPU 零值 1 格'),'counter '+get('zeroInfo').textContent);
          check(rgb(150)==='255,57,198,255'&&rgb(151)!=='255,57,198,255','exact zero only');
          document.querySelector('.overlay').dispatchEvent(new KeyboardEvent('keydown',{key:'ArrowRight'}));
          check(get('readout').textContent.includes('e-9'),'tiny positive');
          mode('pure');
          check(get('pitch').value==='3'&&!get('pitch').disabled&&get('mix').disabled,'restore display size');
          mode('ct');
          check(!get('mix').disabled&&get('zeroInfo').hidden,'restore overlay');
        """)

    def test_independent_report(self):
        with tempfile.TemporaryDirectory() as temp:
            fixture = build_native_fixture(temp)
            measurement = fixture["measurement"]
            sections = fixture["images"].embedded()
            close_fixture(fixture)
            measurement["independent_grid"] = dict(grid=fixture["geometry"], grams=1.,
                coverage=dict(state="partial", fraction=.625), target_grams=.1,
                arms=dict(cpu=dict(mev=0., unscored_mev=32., target_mean=0.),
                          gpu=dict(mev=0., unscored_mev=63., target_mean=0.)))
            for arm in ("cpu", "gpu"):
                folder = fixture["root"]/arm
                folder.mkdir()
                fixture[arm].tofile(folder/"dose-grid.f32")
            sections["independent_grid"] = display.independent_slices(fixture["root"], measurement)
            exercise = """
              check(get('failure').hidden,'report '+get('failure').textContent);
              check(!get('independent').hidden&&get('independentCoverage').textContent.includes('62.500%'),'coverage');
              check(get('independentTable').textContent.includes('0.000000'),'zero dose');
              for (const plane of ['xy','xz','yz']){
                get('independentAxis').value=plane;get('independentAxis').dispatchEvent(new Event('change'));
                check(get('independentPlots').querySelectorAll('canvas').length===2,'maps '+plane);
                const output=get('independentReadout').textContent;
                check(output.includes('0.520000')&&output.includes('1.520000'),plane+' dose '+output);
              }
            """
            self.check_page(self.report_page(measurement, sections), exercise)
            measurement["independent_grid"]["coverage"] = dict(state="unscored", fraction=0.)
            for arm in ("cpu", "gpu"):
                measurement["independent_grid"]["arms"][arm]["target_mean"] = None
            self.check_page(self.report_page(measurement, sections), """
              check(get('independentCoverage').textContent.includes('GTV 未计分'),'unscored message');
              check(get('independentTable').textContent.includes('未计分'),'unscored table');
            """, 375)

    def test_structure_report(self):
        import structures
        with tempfile.TemporaryDirectory() as temp:
            f = build_native_fixture(temp)
            m, frames = f["measurement"], f["images"].embedded()
            close_fixture(f)
            m["config"]["point_targets"] = [0,1]
            m["locations"][0]["target_index"] = 0
            arm = dict(mean=3.,rse=.03,blocks=[2.,4.,2.,4.])
            stats = dict(cpu=arm,gpu=arm,difference=None)
            m["statistics"] = dict(paired=True,common_packets=400,block_packets=50,
                regions=[stats,stats,stats,None],core_mid_ratio=None,gtv=stats,
                targets=[dict(index=i,points=[i+1],midpoints=0,
                              statistics=dict(regions=[stats,stats,stats,None],core_mid_ratio=None))
                         for i in range(2)])
            m["structures"] = []
            values = structures.dose_stats([1,2,3,4],[1]*4)
            for i,name in enumerate(["First","Second","Lung <b>test</b>"]):
                native = dict(fraction=1.,state="full",covered_ml=1.,arms=dict(cpu=values,gpu=values))
                if i==2:
                    native = dict(fraction=0.,state="unscored",covered_ml=0.,arms=dict(cpu=None,gpu=None))
                m["structures"].append(dict(name=name,index=i,role="GTV" if i<2 else "OAR",
                    original_ml=1.,native=native))
            page = self.report_page(m, frames)
            exercise = """
              check(get('failure').hidden,'report '+get('failure').textContent);
              check(!get('roiSection').hidden&&get('roiDose').textContent.includes('未计分'),'availability');
              check(!get('roiDose').querySelector('b')&&get('roiDose').textContent.includes('<b>'),'label');
              check(get('roiSites').tBodies[0].rows.length===4,'target rows');
              check(get('roiReadout').textContent.includes('D95 1.000000'),'D95 '+get('roiReadout').textContent);
              check(get('trendKind').options.length===4,'missing midpoint');
              get('roiSelector').value='2';get('roiSelector').dispatchEvent(new Event('change'));
              check(get('roiChart').hidden&&get('roiReadout').textContent.includes('未计分'),'unavailable DVH');
              get('types').children[3].click();
              check(get('aggregate').textContent.includes('不可用'),'no edges');
            """
            for width in (375,1366):
                self.check_page(page,exercise,width)

    def test_native_report(self):
        with tempfile.TemporaryDirectory(prefix="lattice-ui-") as temp:
            fixture = build_native_fixture(temp)
            measurement = fixture["measurement"]
            sections = fixture["images"].embedded()
            self.assertEqual(sections["dims"], {"xy": [7, 5], "xz": [7, 3], "yz": [5, 3]})
            self.assertEqual(sections["voxel_mm"], [6.0, 8.0, 10.0])
            close_fixture(fixture)
            material_volume = f"{fixture['counts'][2] * 480 / 1000:.3f}"
            page = self.report_page(measurement, sections)
            exercise = """
              const mode=v=>{get('doseMode').value=v;get('doseMode').dispatchEvent(new Event('change'))};
              const frames=()=>[...document.querySelectorAll('.slice')];
              await wait();
              check(get('failure').hidden,'report '+get('failure').textContent);
              check(get('pitch').value==='1'&&get('pitch').disabled&&get('pitch').options.length===1,'native pitch');
              check(get('pitch').selectedOptions[0].textContent.includes('6 × 8 × 10'),'pitch wording '+get('pitch').selectedOptions[0].textContent);
              check(frames().length===3&&frames().every(c=>c.width===7&&c.height===5),'xy frames '+frames().map(c=>c.width+'x'+c.height));
              check(frames().every(c=>c.nextElementSibling.width===21&&c.nextElementSibling.height===15),'xy overlay');
              {const r=frames()[0].getBoundingClientRect();check(Math.abs(r.width/r.height-7/5)<0.06,'xy display aspect '+r.width+'/'+r.height);}
              check(get('coord').textContent==='Z = 0 mm','coord '+get('coord').textContent);
              check(get('readout').textContent.includes('52 HU'),'ct '+get('readout').textContent);
              check(get('readout').textContent.includes('0.520000')&&get('readout').textContent.includes('1.520000'),'dose '+get('readout').textContent);
              check(get('readout').textContent.includes('靶内'),'target flag '+get('readout').textContent);
              check(get('sites').textContent.includes('1.440'),'site volume '+get('sites').textContent);
              check(get('materials').textContent.includes('__MATVOL__'),'material volume '+get('materials').textContent);
              check(get('basis').textContent.includes('原生 CT 网格 7 × 5 × 3')&&get('basis').textContent.includes('6 × 8 × 10'),'basis '+get('basis').textContent);
              check(!get('basis').textContent.includes('300'),'native basis');
              check(get('description').textContent.includes('原生网格')&&get('description').textContent.includes('在原生网格上为'),'desc '+get('description').textContent);
              check(!get('description').textContent.includes('300')&&!get('description').textContent.includes('重采样至 1 毫米计分网格后为'),'native desc');
              check(get('classification').textContent.includes('原生体素（6 × 8 × 10 毫米）'),'classification '+get('classification').textContent);
              check(get('legendNote').textContent.includes('原始体素（6 × 8 × 10 毫米）'),'legend '+get('legendNote').textContent);
              mode('pure');
              check(get('pitch').disabled&&get('pitch').value==='1','native pitch stays locked');
              get('axes').querySelector('[data-plane="xz"]').click();await wait();
              check(frames().every(c=>c.width===7&&c.height===3),'xz frames '+frames().map(c=>c.width+'x'+c.height));
              {const r=frames()[0].getBoundingClientRect();check(Math.abs(r.width/r.height-7/3)<0.06,'xz display aspect '+r.width+'/'+r.height);}
              check(get('coord').textContent==='Y = 0 mm','xz coord '+get('coord').textContent);
              check(get('traceTitle').textContent.includes('Z = 0 mm'),'xz trace '+get('traceTitle').textContent);
              check(get('hint').textContent.includes('5 个位置'),'xz hint '+get('hint').textContent);
              get('axes').querySelector('[data-plane="yz"]').click();await wait();
              check(frames().every(c=>c.width===5&&c.height===3),'yz frames '+frames().map(c=>c.width+'x'+c.height));
              check(get('coord').textContent==='X = 0 mm','yz coord '+get('coord').textContent);
              check(get('hint').textContent.includes('7 个位置'),'yz hint '+get('hint').textContent);
            """.replace('__MATVOL__', material_volume)
            for width in (375, 1366):
                with self.subTest(width=width):
                    self.check_page(page, exercise, width)


class StaticChecks(unittest.TestCase):
    """Unit checks that run without a browser (node syntax + display geometry)."""

    def test_js_syntax(self):
        node = shutil.which('node')
        if not node:
            self.skipTest('node is not available for --check')
        for path in ui.FILES.values():
            if path.suffix != '.js':
                continue
            proc = subprocess.run([node, '--check', str(path)],
                                  capture_output=True, text=True, timeout=60)
            self.assertEqual(proc.returncode, 0, proc.stderr or proc.stdout)

    def test_geometry_fallback(self):
        legacy, has = display.case_geometry({'grid_mm': 3, 'ct': [61, 45, 39]})
        self.assertFalse(has)
        self.assertEqual(legacy['kind'], 'legacy-cube-300')
        self.assertEqual(legacy['shape'], [300, 300, 300])
        self.assertEqual(legacy['material']['repeat'], [3, 3, 3])
        one, has = display.case_geometry({'geometry': geo.make_legacy(1, [61, 45, 39])})
        self.assertTrue(has)
        self.assertEqual(one['material']['shape'], [300, 300, 300])
        native, has = display.case_geometry({'geometry': native_geometry()})
        self.assertTrue(has)
        self.assertEqual(native['shape'], [7, 5, 3])
        self.assertEqual(native['half_mm'], [21.0, 20.0, 15.0])

    def test_native_slices_and_budget(self):
        with tempfile.TemporaryDirectory(prefix='lattice-ui-', ignore_cleanup_errors=True) as temp:
            fx = build_native_fixture(temp)
            g = fx['geometry']
            shape = fx['shape']
            images = fx['images']
            scan = fx['scan']
            mat = fx['mat']
            gpu = fx['gpu']
            cpu = fx['cpu']
            mask = fx['mask']
            for axis, dims, normal in (('xy', (7, 5), 2), ('xz', (7, 3), 1), ('yz', (5, 3), 0)):
                for cell in range(shape[normal]):
                    raw = zlib.decompress(images.bytes(axis, cell))
                    width, height = dims
                    P = width * height
                    self.assertEqual(len(raw), P * (4 + 4 * 2))
                    flat_scan = scan.reshape(-1)
                    if axis == 'xy':
                        ref = [flat_scan[(x * 5 + y) * 3 + cell] for y in range(5) for x in range(7)]
                    elif axis == 'xz':
                        ref = [flat_scan[(x * 5 + cell) * 3 + z] for z in range(2, -1, -1) for x in range(7)]
                    else:
                        ref = [flat_scan[(cell * 5 + y) * 3 + z] for z in range(2, -1, -1) for y in range(5)]
                    self.assertEqual(list(struct.unpack_from('<' + str(P) + 'h', raw, 0)), ref,
                                     f'{axis}/{cell} CT orientation')
                    self.assertEqual(raw[2 * P:3 * P], bytes(geo.slice_values(mat, g, axis, cell).reshape(-1)))
                    target = ((fx['bits'][geo.slice_pixels(g, axis, cell) >> 3]
                               >> (geo.slice_pixels(g, axis, cell) & 7)) & 1).astype('u1').tobytes()
                    self.assertEqual(raw[3 * P:4 * P], target)
                    if axis == 'xy' and cell == 1:
                        gv = struct.unpack_from('<f', raw, 4 * P + 16 * 4)[0]
                        cv = struct.unpack_from('<f', raw, 8 * P + 16 * 4)[0]
                        self.assertAlmostEqual(gv, 0.37, places=6)
                        self.assertAlmostEqual(cv, 1.37, places=6)
            sections = images.embedded()
            self.assertEqual(sections['dims'], {'xy': [7, 5], 'xz': [7, 3], 'yz': [5, 3]})
            self.assertEqual(sections['voxel_mm'], [6.0, 8.0, 10.0])
            self.assertIn('xy/1', sections['data'])
            self.assertEqual(sections['initial'], 0)
            # A tiny budget still keeps the anchor of the default plane only.
            tiny = images.embedded(budget=0)
            self.assertEqual(set(tiny['data']), {'xy/1'})
            self.assertEqual(tiny['indices']['xy'], [1])
            self.assertEqual(tiny['indices']['xz'], [])
            self.assertEqual(tiny['indices']['yz'], [])
            self.assertIn('dims', tiny)
            close_fixture(fx)

    def test_preview_native_axial(self):
        from PIL import Image
        import io
        g = native_geometry((7, 5, 3), (6, 8, 10))
        preview = display.Preview.__new__(display.Preview)
        preview.geom = g
        preview.has_geometry = True
        preview.record = {'points': NATIVE_POINTS}
        preview.scan = np.arange(105, dtype='<i2').reshape(7, 5, 3)
        mask = np.zeros((7, 5, 3), dtype=bool)
        mask[2:4, 1:3, 1] = True
        preview.bits = np.packbits(mask.reshape(-1), bitorder='little')
        for cell in (0, 1, 2):
            image = Image.open(io.BytesIO(preview.render(cell)))
            self.assertEqual(image.size, (900, 857))  # 42 x 40 mm physical aspect
        with self.assertRaises(ValueError):
            preview.render(3)
        with self.assertRaises(ValueError):
            preview.render(-1)

    def test_legacy_300_slice_bytes_unchanged(self):
        """Legacy 300^3 slices must stay byte-identical to the previous layout."""
        rng = np.random.default_rng(11)
        n = 300 ** 3
        scan = rng.integers(-230, 301, size=n, dtype=np.int16).reshape(300, 300, 300)
        material = rng.integers(0, 5, size=n, dtype=np.uint8).reshape(300, 300, 300)
        target = rng.integers(0, 256, size=(n + 7) // 8, dtype=np.uint8)
        dose = rng.random(n, dtype=np.float32).reshape(300, 300, 300)

        def face(arr, axis, cell):
            if axis == 'xy':
                return arr[:, :, cell].T
            if axis == 'xz':
                return arr[:, cell, :].T[::-1]
            return arr[cell, :, :].T[::-1]

        def old_bytes(mat, axis, cell, pitch):
            mat = face(mat, axis, cell // pitch)
            if pitch != 1:
                mat = mat.repeat(pitch, 0).repeat(pitch, 1)
            ct = face(scan, axis, cell)
            row, col = np.ogrid[:300, :300]
            offset = (col * 90000 + row * 300 + cell if axis == 'xy' else
                      col * 90000 + cell * 300 + (299 - row) if axis == 'xz' else
                      cell * 90000 + col * 300 + (299 - row))
            tumor = ((target[offset >> 3] >> (offset & 7)) & 1).astype('u1')
            segments = [ct.tobytes(), mat.tobytes(), tumor.tobytes(), face(dose, axis, cell).tobytes()]
            return zlib.compress(b''.join(segments), level=2)

        for pitch in (1, 3, 6):
            g = geo.make_legacy(pitch)
            inst = display.Images.__new__(display.Images)
            inst.geom = g
            inst.material_geom = {'shape': list(g['material']['shape'])}
            inst.material = material if pitch == 1 else material[::pitch, ::pitch, ::pitch].copy()
            inst.scan = scan
            inst.target = target
            inst.dose = {'gpu': dose}
            inst.dims = {axis: tuple(geo.slice_dims(g, axis)) for axis in ('xy', 'xz', 'yz')}
            for axis, cell in (('xy', 150), ('xz', 1), ('yz', 298)):
                expected = old_bytes(inst.material, axis, cell, pitch)
                self.assertEqual(inst.bytes(axis, cell), expected,
                                 f'legacy pitch={pitch} {axis}/{cell} differs from old bytes')

if __name__=='__main__':
    unittest.main()
