'use strict';
// Synthetic records only. Exercise the browser scripts without starting the service.
const test=require('node:test');
const assert=require('node:assert/strict');
const {readFileSync,existsSync}=require('node:fs');
const path=require('node:path');
const vm=require('node:vm');
const {createHash,webcrypto}=require('node:crypto');

const ui=path.resolve(__dirname,existsSync(path.resolve(__dirname,'../ui'))?'../ui':'../frontend');
const script=file=>readFileSync(path.join(ui,file+'.js'),'utf8');
function page(){
  const nodes=new Map(),downloads=[];
  class Element{
    constructor(text='',value=''){
      this.textContent=text;this.value=String(value);this.children=[];this.dataset={};
    }
    get firstElementChild(){return this.children[0]}
    get options(){return this.children}
    replaceChildren(...items){this.children=[];this.append(...items);this.value=items[0]?.value||''}
    append(...items){for(const item of items)this.appendChild(typeof item==='string'?new Element(item):item)}
    appendChild(item){this.children.push(item);item.parent=this;return item}
    replaceWith(node){node.parent=this.parent;this.parent.children[this.parent.children.indexOf(this)]=node}
    addEventListener(type,fn){this['on'+type]=fn}
    click(){if(this.download)downloads.push(this);return this.onclick?.()}
    setAttribute(){}
    querySelectorAll(){return []}
    getContext(){return {clearRect(){}}}
    createTHead(){return {insertRow:()=>new Element()}}
    createTBody(){return new Element()}
  }
  function get(id){
    if(!nodes.has(id))nodes.set(id,new Element());
    return nodes.get(id);
  }
  const ctx=vm.createContext({document:{getElementById:get,createElement:()=>new Element()},
    window:new Element(),Option:Element,Blob,URL:{createObjectURL:blob=>blob},crypto:webcrypto,
    setTimeout(){},cancelAnimationFrame(){},devicePixelRatio:1});
  return {ctx,get,downloads};
}
function pending(){
  let resolve,reject;
  const promise=new Promise((yes,no)=>{resolve=yes;reject=no});
  return {promise,resolve,reject};
}

const A='20261231-123456-11111111',B='20261231-123456-22222222';
const raw=new Float64Array([2]).buffer;
function report(id){
  const gpu={grid_sha256:createHash('sha256').update(new Uint8Array(raw)).digest('hex'),
    peak_mev:2,deposit_mev:3,kev_per_transmitted:4,total_rse:.1,transport_s:1};
  return {report:{id,identity:{demo:true},delivery:{group:1,beam:1,segments:[]},grid:{n:1},
    request:{spectrum:'6mv',photons:96000},results:{gpu,cpu:{...gpu}}}};
}
function lab(){
  const p=page();
  p.get('waterLab').open=true;
  const s=vm.runInContext(script('hospital/water-lab').replace('return {open,bind};',
    'return session=new Session();'),p.ctx);
  s.drawSlices=()=>{};
  s.api=async(action,{id})=>action==='report'?report(id):raw;
  return {...p,s};
}
test('water selection clears the old grid and blocks exports before a failed report returns',async()=>{
  const {s,get,downloads}=lab();
  await s.result(A);
  s.export('grid');
  assert.equal(downloads.pop().download,'water-'+A+'-gpu-MeV.f64');
  const next=pending();
  s.api=()=>next.promise;
  const loading=s.result(B);
  assert.equal(s.row,null);
  assert.equal(s.map,null);
  for(const k of ['Arm','Grid','Json','Csv','Profiles'])assert.equal(get('wl'+k).disabled,true);
  await s.volume(); // an already queued engine change must not cancel the report
  for(const kind of ['grid','json','csv'])s.export(kind);
  next.reject(Error('unavailable'));
  await assert.rejects(loading,/unavailable/);
  assert.equal(get('wlHistory').value,'');
  assert.equal(get('wlResults').hidden,true);
  s.export('json');
  assert.deepEqual(downloads,[]);
});
test('water ignores stale failures, verifies record IDs and binds grids to their engine',async()=>{
  const {s,get,downloads}=lab();
  const next=pending(),normal=s.api;
  s.api=(action,data)=>action==='report'&&data.id===A?next.promise:normal(action,data);
  const first=s.result(A);
  await s.result(B);
  next.reject(Error('stale'));
  await first;
  s.export('json');
  assert.equal(downloads.pop().download,'water-'+B+'.json');
  get('wlArm').value='cpu';s.export('grid');
  assert.equal(downloads.length,0);
  await s.volume();s.export('grid');
  assert.equal(downloads.pop().download,'water-'+B+'-cpu-MeV.f64');
  s.api=async()=>report(B);
  await assert.rejects(s.result(A),/不一致/);
  assert.equal(s.row,null);
});
test('water ignores old volume errors and late reports after returning to source',async()=>{
  const {s,get}=lab();
  const old=pending(),started=pending(),normal=s.api;
  s.api=(action,data)=>{
    if(action==='volume'&&data.id===A){started.resolve();return old.promise}
    return normal(action,data);
  };
  const first=s.result(A);
  await started.promise;
  await s.result(B);
  old.reject(Error('stale grid'));await first;
  assert.equal(s.row.id,B);assert.equal(s.map[0],2);
  const late=pending();
  s.api=()=>late.promise;
  const load=s.result(A);
  s.tab(false);
  late.resolve(report(A));await load;
  assert.equal(s.row,null);assert.equal(get('wlResults').hidden,true);
});

function batches(){
  const p=page(),{ctx}=p;
  ctx.location={hash:'#'+A};
  ctx.history={replaceState(a,b,hash){ctx.location.hash=hash}};
  const code=script('experiments/experiments').replace('invalidate();monitor();','');
  vm.runInContext(code,ctx);
  const calls=[],queue=[{id:A,state:'invalid'},{id:B,state:'ready',name:'B',done:0,total:1}];
  ctx.api=async(action,{id}={})=>{
    calls.push([action,id]);
    if(action==='list')return {cases:[],queue,status:{ready:true}};
    return {...queue.find(b=>b.id===id),tasks:[],spec:{engine:'cpu',seeds:[1]},cost:{disk_bytes:1}};
  };
  return {...p,calls,queue};
}
test('an invalid or missing experiment link never falls back to another batch',async()=>{
  const {ctx,get,calls,queue}=batches();
  for(const state of ['ready','running']){
    queue.at(-1).state=state;
    await ctx.refresh();
    assert.equal(get('detailCard').hidden,true);
    assert.ok(get('queue').firstElementChild.textContent.includes(A));
    assert.equal(get('controls').children.length,0);
    queue.splice(0,queue.length-1);
  }
  assert.deepEqual(calls.map(c=>c[0]),['list','list']);
  await ctx.select(B);
  assert.equal(ctx.location.hash,'#'+B);
  assert.equal(get('batchTitle').textContent,'B');
  assert.equal(get('controls').children.length,1);
  const oldButton=get('controls').firstElementChild;
  ctx.location.hash='#'+A;
  await ctx.window.onhashchange();
  await oldButton.click();
  assert.equal(get('detailCard').hidden,true);
  assert.equal(calls.some(c=>c[0]==='pause'),false);
});
test('automatic experiment choice remains available without a hash, details must match',async()=>{
  const {ctx,get}=batches();
  ctx.location.hash='';
  await ctx.refresh();
  assert.equal(get('batchTitle').textContent,'B');
  const original=ctx.api;
  ctx.api=(action,data)=>action==='detail'?{id:A}:original(action,data);
  await ctx.select(B);
  assert.equal(get('detailCard').hidden,true);
  assert.equal(get('controls').children.length,0);
  assert.match(get('error').textContent,/不一致/);
});

test('single-curve CSV units follow the active dose, including zero-peak hospital references',async()=>{
  const {ctx,get,downloads}=page();
  vm.runInContext(script('hospital/rt-chart'),ctx);
  get('rtDirection').value='0';
  const zeros=[0,0,0],g={center_mm:zeros,first_center_mm:zeros,spacing_mm:[1],shape:[2]};
  const study={unit:'µGy/10⁶',peak:3,sample:()=>3};
  const hospital={unit:'Gy',peak:0,sample:()=>0};
  async function save(dose){
    const h=Object.create(ctx.window.HospitalChart.prototype);
    Object.assign(h,{line:true,session:{view:{g,cross:zeros},hospital,study,dose},draw(){}});
    h.profile();h.save();
    return downloads.pop().href.text();
  }
  assert.match(await save(study),/^LPS_axis_mm,Dose_uGy_per_1e6,[^\r]+\r\n0,3,/);
  assert.match(get('rtCoverage').textContent,/仅显示模拟/);
  assert.match(await save(hospital),/^LPS_axis_mm,Dose_Gy,/);
  hospital.unit='相对值';
  assert.match(await save(hospital),/^LPS_axis_mm,Dose_relative,/);
  hospital.peak=2;
  assert.match(await save(study),/^LPS_axis_mm,RTDOSE_pct,Simulation_pct,.*Simulation_uGy_per_1e6/);
});
test('same-second simulation results have distinguishable hospital options',async()=>{
  const {ctx,get}=page();
  vm.runInContext(script('hospital/hospital').replace('installReviewNav();','')
    .replace('const clearExpanded=installExpandedReview();','')
    .replace('window.HospitalReview={bind,close,active:()=>!!session};','window.Session=Session;'),ctx);
  const studies=[A,B].map((id,i)=>({id,arm:'gpu',balls:7,name:'P',seed:i+1,grid:[1,2,3],revision:1}));
  await ctx.window.Session.prototype.start.call({api:async()=>({studies,plans:[]}),load(){}});
  const [,a,b]=get('rtStudy').options;
  assert.notEqual(a.textContent,b.textContent);
  assert.match(a.textContent,/#11111111.*种子 1.*1×2×3/);
  assert.match(b.textContent,/#22222222.*种子 2/);
});
test('progress updates preserve saved rows and their controls, final states refresh the list',()=>{
  const {ctx,get}=page();
  const code=script('home/workbench');
  const begin=code.indexOf('function refreshCompared()'),end=code.indexOf('const {showLive, savedLabel}');
  assert.ok(begin>0&&end>begin);
  const saved={id:A,state:'complete',config:{},version:'v'};
  const job={id:B,state:'running',phase:'phase 1',config:{},live:{packets:1,photons:5}};
  const noop=()=>{};
  Object.assign(ctx,{$:get,state:{version:'v',history:[saved]},active:job,jobStates:{},compared:new Set(),
    make:(tag,label)=>new ctx.Option(label),workspace:{filterHistory:noop},visible:noop,text:noop,refreshButtons:noop,
    eligibleJob:()=>false,safeLocal:()=>'',cfgLabel:()=>'',longConfig:()=>true,savedLabel:j=>j.live.packets,
    rowButton:noop});
  get('historyDialog').open=true;
  get('compareLink').removeAttribute=noop;
  vm.runInContext("let listFingerprint='',liveRowFingerprint='';"+code.slice(begin,end),ctx);
  ctx.renderHistory();
  const [live,done]=get('records').children;
  job.live.eta_s=90;ctx.renderHistory();
  assert.equal(get('records').children[0],live);
  job.phase='phase 2';ctx.renderHistory();
  assert.notEqual(get('records').children[0],live);
  assert.equal(get('records').children[1],done);
  ctx.active=null;
  ctx.state.history=[{...job,state:'complete'},saved];ctx.renderHistory();
  assert.equal(get('records').firstElementChild.dataset.state,'complete');
});
