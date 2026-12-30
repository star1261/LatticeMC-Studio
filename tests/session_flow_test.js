'use strict';
const assert = require('node:assert/strict');
const test = require('node:test');
const {initial,summary,sameRequest,resumeCandidate,progressText} = require('../ui/home/session-flow.js');

function fixture() {
  // Synthetic geometry. Exercise the exact packet size and rounding used by
  // the 7-site, 10^9-photon preset, without access to a saved patient.
  const points = Array.from({length:7}, (_,i)=>[0,30*(i-3),0]);
  const cfg = {
    phantom:'case',case_id:'ct02',layout:'custom',points,point_targets:points.map(()=>0),
    engine:'gpu',flight:'grouped',threads:4,packets:102650,spectrum:'6mv',seed:11,
    save_grid:false,long_run:true,adaptive:false,
    plan_sha256:'a'.repeat(64),
    plan:{case_id:'ct02',case_sha256:'b'.repeat(64),revision:1,
      spheres:points.map(center_mm=>({target:0,center_mm})),beam:{arcs:[['XY',0,360,0,0,1]]}},
    scoring:{grid:{spacing_mm:'native'},margin_mm:10,storage:'standard'}
  };
  const version='test-version';
  const defaults={phantom:'case',case_id:'ct01',points:[],packets:200};
  const cases=[{id:'ct01',points:[],read_only:true},{id:'ct02',digest:cfg.plan.case_sha256,points:[]}];
  const paused={id:'20260312-163510-a1234567',state:'paused',config:cfg,progress:0,
    live:{photons:4872000,packets:500},resumable:true,version};
  const id='20260312-101020-01234567';
  const done={id,state:'complete',config:structuredClone(cfg),report:'results/'+id+'/report.html',version};
  const state={version,cases,defaults,history:[paused,done],environment:{state:'ready'}};
  return {state,paused,done,draft:structuredClone(cfg),ct:cases[1]};
}

test('an active task wins, explicit views win over automatic choices', ()=>{
  const {state,paused,done}=fixture();
  const view='#view='+done.id;
  assert.deepEqual(initial(state),{job:paused,kind:'paused',config:paused.config});
  assert.deepEqual(initial(state,view),{job:done,kind:'view',config:done.config});
  for (const link of ['#evaluate/'+done.id,'#evaluate/'+done.id+'/1-2-3'])
    assert.deepEqual(initial(state,link),{job:done,kind:'view',config:done.config});
  for (const hash of ['#evaluate/'+paused.id,'#evaluate/'+done.id+'/x','#history',
    '#hospital','#cases','#view=unknown','#view=../','#!']) {
    assert.deepEqual(initial(state,hash),{job:null,kind:'default',config:state.defaults});
  }
  state.running={...done,state:'running'};
  for(const hash of ['',view,'#hospital','#evaluate/'+done.id]){
    assert.deepEqual(initial(state,hash),{job:state.running,config:state.running.config,kind:'running'});
  }
});

test('only a non-batch paused long task with a compatible version can return directly', ()=>{
  for(const patch of [{experiment:'batch'},{state:'error'},{state:'cancelled'},
    {resumable:false},{resumable:null},{config:null},{id:'bad-id'},{version:'outdated'}]){
    const {state,paused,done,draft}=fixture();
    Object.assign(paused,patch);
    assert.equal(initial(state).job,done);
    assert.equal(summary(state,draft).paused,null);
    assert.equal(summary(state,draft).canResume,false);
  }
  const {state,paused,done}=fixture();
  state.history.unshift(null,{config:null,state:'error'});
  assert.equal(initial(state).job,paused);
  paused.experiment='batch';done.experiment='batch';
  assert.equal(initial(state).kind,'default');
  assert.equal(summary(state,done.config).result,null);
});

test('never rebind a missing, read-only, or changed CT to stale task coordinates', ()=>{
  for(const mutate of [
    s=>s.cases.pop(),
    s=>s.cases[1].read_only=true,
    s=>s.cases[1].digest='d'.repeat(64),
    s=>s.history.forEach(j=>j.config.plan.case_id='ct01'),
    s=>s.history.forEach(j=>j.config.plan.spheres[0].center_mm=[1,1,1]),
    s=>s.history.forEach(j=>j.config.point_targets[0]=1),
    s=>s.history.forEach(j=>delete j.config.plan_sha256)
  ]){
    const {state,draft,done}=fixture();mutate(state);
    assert.equal(initial(state).kind,'default');
    assert.equal(initial(state,'#view='+done.id).job,null);
    assert.deepEqual(summary(state,draft),{paused:null,result:null,progress:null,canResume:false});
  }
});

test('non-planned CT jobs match both their original points and owner map', ()=>{
  const {state,ct,paused}=fixture();state.history=[paused];
  const cfg=paused.config;
  delete cfg.plan;delete cfg.plan_sha256;
  ct.points=structuredClone(cfg.points);ct.point_targets=structuredClone(cfg.point_targets);
  assert.equal(initial(state).job,paused);
  ct.point_targets[0]=1;
  assert.equal(initial(state).job,null);
  delete ct.point_targets;delete cfg.point_targets;
  assert.equal(initial(state).job,paused);
  ct.points.reverse();
  assert.equal(initial(state).job,null);
});

test('a same-case report for a different plan, seed, engine, grid, or target is never suggested', ()=>{
  for(const change of [
    d=>d.case_id='ct01',d=>d.plan.revision++,d=>d.plan_sha256='c'.repeat(64),
    d=>d.seed++,d=>d.engine='cpu',d=>d.flight='hybrid',d=>d.plan.beam.arcs[0][2]=180,
    d=>d.points.reverse(),d=>d.scoring.grid.spacing_mm=2,d=>d.save_grid=true,
    d=>d.packets+=50,d=>d.threads++,d=>d.adaptive=true,d=>d.spectrum='6fff'
  ]){
    const {state,draft}=fixture();change(draft);
    assert.deepEqual(summary(state,draft),{paused:null,result:null,progress:null,canResume:false});
  }
});

test('result requires a complete CT archive with matching report path', ()=>{
  const {state,draft,done,paused}=fixture();
  state.history=[done];
  assert.equal(initial(state).kind,'recent');
  assert.equal(summary(state,draft).result,done);
  for(const report of ['', 'https://invalid.invalid/', 'results/'+paused.id+'/report.html']){
    done.report=report;
    assert.equal(initial(state).job,null);
    assert.equal(summary(state,draft).result,null);
  }
});

test('live progress uses verified photons, not rounded phase progress', ()=>{
  const {state,draft,paused,done}=fixture();
  const before=structuredClone(state);
  draft.scoring={storage:'standard',margin_mm:10,grid:{spacing_mm:'native'}};
  const out=summary(state,draft);
  assert.equal(out.paused,paused); assert.equal(out.result,done); assert.equal(out.canResume,true);
  assert.equal(out.progress.total,1000221600);
  assert.equal(out.progress.photons,4872000);
  assert.ok(Math.abs(out.progress.percent-0.48709206)<1e-7);
  assert.match(out.progress.label,/0\.49%.*487\.2 万.*10\.002 亿/);
  assert.equal(progressText(100*500/102650),out.progress.label.split(' · ')[0]);
  assert.equal(progressText(.001),'<0.01%');
  assert.equal(progressText(99.999),'>99.99%');
  assert.equal(progressText(100),'100%');
  assert.equal(progressText(NaN),'—');
  assert.match(out.progress.detail,/4,872,000.*1,000,221,600/);
  assert.deepEqual(state,before);
  delete paused.live.photons;
  assert.equal(summary(state,draft).progress.photons,4872000);
  state.history=[done];
  assert.equal(summary(state,draft).canResume,false);
});

test('nothing authorizes a resume during an active operation or before environment readiness', ()=>{
  const {state,draft}=fixture();
  for(const lock of [{running:{state:'running'}},{experiment:{}},{influence:{}},{linac:{}},
    {picker:{state:'open'}},{environment:{state:'checking'}},{environment:{state:'error'}},{environment:null}]){
    assert.equal(summary({...state,...lock},draft).canResume,false);
  }
  assert.equal(summary({...state,picker:{state:'idle'}},draft).canResume,true);
  assert.equal(summary(null,draft).canResume,false);
  assert.equal(summary(state,null).canResume,false);
});

test('progress never invents a saved count, overshoots, or hides adaptive and paired units', ()=>{
  const {state,paused}=fixture();
  const cfg=paused.config;
  cfg.engine='pair';cfg.adaptive=true;
  const progress=()=>summary(state,cfg).progress;
  for(const live of [null,{}, {photons:7,packets:500},{packets:-1},{packets:cfg.packets+1}]){
    paused.live=live;assert.equal(progress(),null);
  }
  paused.live={packets:0};assert.equal(progress().percent,0);
  assert.match(progress().label,/每端.*上限/);
  paused.live={packets:1};assert.match(progress().label,/^<0\.01%/);
  paused.live={packets:cfg.packets-1};assert.match(progress().label,/^>99\.99%/);
  paused.live={packets:cfg.packets};assert.equal(progress().percent,100);
});

test('water and layered phantoms support independent resumes but not CT evaluation', ()=>{
  for(const phantom of ['water','layers']){
    const {state,paused}=fixture(); state.history=[paused];
    paused.config={phantom,points:[[0,0,0],[30,0,0]],packets:200,long_run:true};
    assert.equal(initial(state).job,paused);
    assert.equal(summary(state,paused.config).canResume,true);
    delete paused.config.long_run;
    assert.equal(initial(state).job,null);
    paused.config.packets=8100;
    assert.equal(initial(state).job,paused);
  }
});

test('browser script exposes only projection functions and executes no actions', ()=>{
  const fs = require('node:fs'),vm = require('node:vm');
  const sandbox = {window:{},URLSearchParams};
  vm.runInNewContext(fs.readFileSync(require.resolve('../ui/home/session-flow.js'),'utf8'),sandbox);
  const api = sandbox.window.LatticeSession;
  assert.ok(Object.isFrozen(api));
  assert.deepEqual(Object.keys(api),['initial','summary','sameRequest','resumeCandidate','progressText']);
  const {state,draft,paused}=fixture();
  const before=structuredClone(draft);
  assert.equal(api.initial(state).job,paused);
  for(let i=0;i<3;i++)assert.equal(api.summary(state,draft).paused,paused);
  assert.deepEqual(draft,before);
});

test('sameRequest checks the entire snapshot independently of object key order', ()=>{
  const {draft,paused}=fixture(), a=paused.config;
  assert.equal(sameRequest(a,draft),true);
  draft.scoring={margin_mm:10,storage:'standard',grid:{spacing_mm:'native'}};
  assert.equal(sameRequest(a,Object.fromEntries(Object.entries(draft).reverse())),true);
  for (const change of [d=>d.seed++,d=>d.plan.revision++,d=>d.plan.beam.arcs[0][2]=90,
    d=>d.scoring.grid.spacing_mm=2,d=>delete d.flight,d=>d.points.reverse()]){
    const b=structuredClone(draft);change(b);
    assert.equal(sameRequest(a,b),false);
    assert.equal(sameRequest(b,a),false);
  }
  for (const bad of [null,undefined,'invalid',[]])assert.equal(sameRequest(bad,bad),false);
});

test('an explicit checkpoint selection cannot silently resume its identical newer neighbour', ()=>{
  const {state,draft,paused,done}=fixture();
  const earlier=structuredClone(paused);
  earlier.id='20260312-103000-dcba9999';
  earlier.live={packets:100,photons:974400};
  state.history.splice(1,0,earlier);
  assert.equal(summary(state,draft).paused,paused);
  const choice=summary(state,draft,earlier.id);
  assert.equal(choice.paused,earlier);
  assert.equal(choice.result,done);
  assert.equal(choice.progress.photons,974400);
  assert.equal(resumeCandidate(state,structuredClone(earlier)),earlier);
  state.history.splice(1,1);
  for (const id of [earlier.id,'',done.id,'../bad']){
    const missing=summary(state,draft,id);
    assert.equal(missing.paused,null);
    assert.equal(missing.canResume,false);
    assert.equal(missing.progress,null);
    assert.equal(missing.result,done);
  }
  assert.equal(resumeCandidate(state,earlier),null);
  assert.equal(summary(state,draft,null).paused,paused);
});

test('polling a changed status cannot promote a paused selection to error recovery', ()=>{
  const {state,draft,paused}=fixture();
  for(const next of ['error','cancelled']){
    const changed={...paused,state:next};
    state.history=[changed];
    assert.equal(summary(state,draft,paused.id,'paused').paused,null);
    assert.equal(summary(state,draft,paused.id,'paused').canResume,false);
    assert.equal(summary(state,draft,paused.id,next).paused,changed);
    assert.equal(summary(state,draft,paused.id,next).canResume,true);
  }
});

test('only a pinned failed or cancelled checkpoint wins over an identical pause', ()=>{
  for(const status of ['cancelled','error']){
    const {state,draft,paused,done}=fixture();
    const saved={...paused,id:done.id,state:status,live:{packets:100}};
    state.history=[paused,saved];
    assert.equal(summary(state,draft).paused,paused);
    const match=summary(state,draft,saved.id);
    assert.equal(match.paused,saved);
    assert.equal(match.progress.photons,974400);
    assert.equal(match.canResume,true);
    for(const patch of [{version:'other'},{resumable:false},{experiment:'batch'},{state:'complete'}]){
      state.history=[paused,{...saved,...patch}];
      assert.equal(summary(state,draft,saved.id).paused,null);
    }
    state.history=[paused];
    assert.equal(summary(state,draft,saved.id).paused,null);
  }
});

test('resumeCandidate resolves the latest job by id for paused, cancelled and error history', ()=>{
  for(const status of ['paused','cancelled','error']){
    const {state,draft,paused}=fixture();
    paused.state=status;
    const selection=structuredClone(paused);
    paused.live={packets:600,photons:5846400};
    assert.equal(resumeCandidate(state,selection),paused);
    assert.equal(summary(state,draft).canResume,status==='paused');
    assert.equal(initial(state).kind,status==='paused'?'paused':'recent');
  }
});

test('confirmation cannot recover a missing, stale, busy, cross-case or non-resumable record', ()=>{
  for(const mutate of [
    s=>s.history.shift(),s=>s.history[0].id='invalid',s=>s.history[0].version='another',
    s=>s.history[0].state='cancelled',s=>s.history[0].state='complete',
    s=>s.history[0].resumable=false,s=>s.history[0].experiment='batch',
    s=>s.history[0].config.seed++,s=>s.history[0].config.plan_sha256='new',
    s=>s.history[0].config.plan.beam.arcs[0][2]=90,s=>s.history[0].config=null,
    s=>s.version='new',s=>delete s.version,s=>s.environment=null,s=>s.environment.state='checking',
    s=>s.running={state:'running'},s=>s.experiment={},s=>s.influence={},s=>s.linac={},
    s=>s.picker={state:'open'},s=>s.cases[1].digest='changed',s=>s.cases[1].read_only=true,
    s=>s.cases.pop(),s=>s.cases=null
  ]){
    const {state,paused}=fixture();
    const original=structuredClone(paused);
    mutate(state);
    assert.equal(resumeCandidate(state,original),null,String(mutate));
  }
  const {state,paused}=fixture();
  assert.equal(resumeCandidate(state,null),null);
  assert.equal(resumeCandidate(null,paused),null);
  for (const patch of [{experiment:'batch'},{version:'other'},{resumable:false},{state:'error'}])
    assert.equal(resumeCandidate(state,{...paused,...patch}),null);
});

test('history confirmation works for unplanned native CT and standalone phantoms', ()=>{
  const {state,paused,ct}=fixture();
  const cfg=paused.config;
  delete cfg.plan;delete cfg.plan_sha256;
  ct.points=structuredClone(cfg.points);ct.point_targets=structuredClone(cfg.point_targets);
  const original=structuredClone(paused);
  assert.equal(resumeCandidate(state,original),paused);
  ct.point_targets[0]=1;
  assert.equal(resumeCandidate(state,original),null);
  delete ct.point_targets;delete cfg.point_targets;
  assert.equal(resumeCandidate(state,structuredClone(paused)),paused);
  for (const phantom of ['water','layers']){
    paused.config={phantom,points:[[0,0,0],[30,0,0]],packets:1000,long_run:true};
    assert.equal(resumeCandidate(state,structuredClone(paused)),paused);
    delete paused.config.long_run;
    assert.equal(resumeCandidate(state,structuredClone(paused)),null);
  }
});
