// Synthetic records only. No browser, server, transport, or patient files.
'use strict';
const assert=require('node:assert/strict');
const api=require('../ui/eval/analysis.js');
const {indexStudy,ballRows,pairRows,pairTrace,reading,lineTrace,lineEnds,dvhTrace,nearest,
  outliers,ordered,encode,create}=api;
const centre=[100,-15,8],relative=x=>[x,0,0],lps=x=>[centre[0]+x,centre[1],centre[2]];
const axes=[[-2,-1,0,1,2],[-1,0,1],[-1,0,1]];
const geometry={center_mm:centre};
function study(arm,means,owners=[],order=means.map((_,i)=>i)){
  const points=order.map(i=>relative(4*i));
  const locations=order.map((original,i)=>({
    index:i,role:'site',kind:'core',owner:owners[original]??0,a:i+1,b:null,center:points[i],rmax_mm:.5,
    state:'full',cells:5,stats:{[arm]:{mean:means[original],rse:.02,se:.01}}
  }));
  locations.push({role:'GTV',owner:0,label:'GTV 1'},{role:'GTV',owner:1,label:'GTV 2'});
  const reverse=order[0]===1,dose=reverse?[7,6,5,4,3,5,7,7,9]:[8,5,2,4,6];
  const n=dose.length-1,at=i=>({index:i,lps_mm:lps(4*(reverse?1-i/n:i/n)),s_mm:4*i/n,dose:dose[i]});
  const v={dose,peak_a:at(0),peak_b:at(n),peak_mean:(dose[0]+dose[n])/2,valley:at(n/2),mid:at(n/2),
    pvdr:(dose[0]+dose[n])/2/dose[n/2],error:reverse?null:{pvdr:.13},uncertainty:reverse?'no_blocks':null};
  const pair={a:1,b:2,owner:0,samples:n+1,step_mm:4/n,length_mm:4,
    a_lps_mm:at(0).lps_mm,b_lps_mm:at(n).lps_mm,radii_mm:[.5,.5],search_mm:[.5,3.5],
    state:'full',arms:{[arm]:v}};
  return {id:arm+'-synthetic',arm,axes,spacing_mm:[1,1,1],record:{locations,config:{points},
    profiles:{pairs:[pair]},ratios:[{owner:0,complete:true,stats:{[arm]:{mean:4}}}]}};
}
const means=[1,1,1,2,2,2,3,9],a=study('gpu',means);
const b=study('cpu',means.map(x=>x+.5),[],[1,0,2,3,4,5,6,7]);
const dvh=Array.from({length:101},(_,i)=>100-i);
const preset=(id,state)=>({index:id,label:id===0?'GTV':'  =SUM(2,3)',role:'GTV',items:[
  {state:'full',coverage:1,volume_ml:2,cells:5,values:{dvh,mean:51,d2:98,d50:50,d95:5,d98:2,rse:.03}},
  {state,coverage:state==='full'?1:.99999,values:{dvh:dvh.map(x=>2*x),mean:102,d2:196,d50:100,d95:10,d98:4}} ],
  delta:state==='full'?{mean:51,d2:98,d50:50,d95:5,d98:2}:null});
let samples=0;
const data={geometry,studies:[a,b],presets:[preset(0,'full'),preset(3,'partial')],
  sample(p,source,linear){
    assert.equal(linear,true);
    samples++;
    const x=p[0];
    if(x<-.5&&source==='A')return NaN;
    return (source==='A'?1:2)*x*x;
  }};
const model=data.studies.map(indexStudy);
{
  const {summary:[s],rows}=ballRows(model,0,0);
  assert.equal(s.mean,21/8);
  const expected=Math.sqrt(means.reduce((total,v)=>total+(v-21/8)**2,0)/8);
  assert.equal(s.sd,expected);assert.equal(s.cv,expected/s.mean);
  assert.equal(s.regionRatio,4);assert.equal(s.total,8);assert.equal(s.n,8);
  assert.equal(rows[0].b.i,1);assert.equal(rows[0].delta,.5);
  assert.equal(ballRows(model,1,0).rows[0].delta,.5);
  assert.equal(rows[0].deviation,(1-s.mean)/s.mean);
  const sorted=ordered(rows,r=>Math.abs(r.deviation),true);
  assert.equal(sorted[0].core.i,7);assert.equal(rows[0].core.i,0);
  assert.deepEqual(ordered([null,3,1,0,NaN],x=>x,false),[0,1,3,null,NaN]);
  const mismatch=structuredClone(b);mismatch.record.locations[1].rmax_mm=1;
  const altered=[model[0],indexStudy(mismatch)];
  assert.equal(ballRows(altered,0,null).rows[0].delta,null);
  assert.equal(pairRows(altered,0,null)[0].b,null);
  const absent=structuredClone(b);absent.record.locations[1].state='partial';
  const other=ballRows([model[0],indexStudy(absent)],0,null);
  assert.equal(other.summary[1].n,7);assert.equal(other.rows[0].delta,null);
  const single=ballRows([indexStudy(study('cpu',[0]))],0,null);
  assert.equal(single.summary[0].mean,0);assert.equal(single.summary[0].cv,null);
  assert.equal(single.summary[0].sd,null);assert.equal(single.rows[0].deviation,null);
  const csv=api.ballsCSV(data,{summary:ballRows(model,0,null).summary,rows},0,null);
  assert(csv.every(row=>row.length===csv[0].length));
  assert.equal(csv.find(row=>row[4]===8)[csv[0].indexOf('screen_status')],'high');
}
{
  assert.deepEqual([...outliers(a)],[7]);
  assert.equal(outliers(a),outliers(a));
  assert.deepEqual([...outliers(study('gpu',[1,9,9,9,9,9,9,9]))],[0]); // collapsed IQR
  assert.deepEqual([...outliers(study('gpu',[1,2,2,2,3,4,4,7]))],[]); // equality to fence
  assert.deepEqual([...outliers(study('gpu',[1,1,1,1,1,1,99]))],[]);
  const two=study('gpu',[...means,700,700,700,700,700,700,700,700,700],
    [0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1]);
  assert.deepEqual([...outliers(two)],[7]);
  const incomplete=structuredClone(a);
  incomplete.record.locations[0].state='partial';
  incomplete.record.locations[1].stats=null;
  const g=ballRows([indexStudy(incomplete)],0,null);
  assert.equal(g.summary[0].n,6);assert.equal(g.rows[1].core.mean,undefined);
  assert.equal(g.rows[0].deviation,null);assert.equal(g.rows[7].core.flag,null);
  assert.deepEqual([...outliers(incomplete)],[]);
}
{
  const pa=pairRows(model,0,null),pb=pairRows(model,1,null);
  assert.equal(pa[0].delta,8/3-3.5);assert.equal(pb[0].delta,pa[0].delta);
  const q=pairTrace(data,pa[0],0),r=pairTrace(data,pb[0],1);
  assert.deepEqual(reading(q,0),[8,9]);assert.deepEqual(reading(q,4),[6,7]);
  assert.deepEqual(reading(r,1),[null,6]); // no manufactured common sample
  assert.deepEqual(reading(r,4),[2,3]);assert.deepEqual(r.point(0),relative(4));
  assert.deepEqual(q.point(0),relative(0));assert.deepEqual(r.point(5),relative(1.5));
  assert.equal(nearest(q,relative(2)),2);
  assert.equal(b.record.profiles.pairs[0].arms.cpu.dose[0],7); // archive untouched
  const outside=structuredClone(a),row=outside.record.profiles.pairs[0];
  Object.assign(row,{state:'outside',samples:0,step_mm:null,arms:{gpu:{dose:[],reason:'outside',pvdr:null}}});
  const p=pairTrace(data,pairRows([indexStudy(outside),model[1]],0,null)[0],0);
  assert.equal(p.n,0);assert.equal(p.point(0),null);assert(p.traces.every(x=>x==null));
  assert.equal(api.pairSamplesCSV(data,pa[0]).length,15);
  const csv=api.pairsCSV(data,pa,0);assert.equal(csv.length,3);
  assert(csv.every(row=>row.length===csv[0].length));assert.equal(csv[2][csv[0].indexOf('PVDR_SE_fixed_sites')],undefined);
}
{
  const s={p:[0,.25,-.2],line:[],drawing:false};
  assert.deepEqual(lineEnds(data,s,0),[[-2,.25,-.2],[2,.25,-.2]]);
  assert.equal(lineEnds(data,{...s,drawing:true},1),null);
  const line=[relative(-2),relative(2)];
  assert.equal(lineEnds(data,{...s,line},1),line);
  const trace=lineTrace(data,line);
  assert.equal(trace.n%2,0);assert.equal(trace.n,16);assert.equal(trace.step,.25);
  assert.deepEqual(trace.point(0),line[0]);assert.deepEqual(trace.point(16),line[1]);
  assert(Number.isNaN(reading(trace,0)[0]));assert.deepEqual(reading(trace,8),[0,0]);
  assert.equal(trace.stats[0].count,11);assert.equal(trace.stats[0].min.dose,0);
  assert.equal(trace.stats[1].max.dose,8);
  assert.equal(lineTrace(data,[line[0],line[0]]).n,undefined);
  const gap=lineTrace({...data,sample:p=>p[0]===0?NaN:p[0]<0?0:100},line);
  assert.equal(gap.stats[0].slope.rate,0);
  const csv=api.lineCSV(data,trace);assert.equal(csv[1][6],null);assert.equal(csv[9][6],0);
  assert(csv.every(row=>row.length===csv[0].length));
  assert.deepEqual(reading(dvhTrace(data.presets[0].items),95),[5,10]);
  assert.equal(dvhTrace(data.presets[1].items).full,false);
  const output=encode(api.dvhCSV(data));assert(output.includes("'  =SUM(2,3)"));
  assert.equal(encode([[null,NaN,0,'x"y',-2]]),'\ufeff,,0,"x""y",-2\r\n');
}
console.log('PASS archived DVH, anatomical matching, bidirectional PVDR, physical sampling, CSV and Tukey screening');

// A small in-memory DOM exercises public draw/change wiring. No real canvas,
// browser, GPU or filesystem access is needed for these event-path checks.
let disconnected=false;
class Element {
  constructor(tag){
    this.tag=tag;this.children=[];this.dataset={};this.attrs={};this.title='';this.className='';
    this.classList={add:cls=>this.className=cls,remove:()=>this.className=''};
    this.clientWidth=396;this.clientHeight=129;this.offsetTop=10;this.offsetHeight=21;
    this.scrollTop=0;this._text='';this.hidden=false;this.disabled=false;
  }
  set textContent(v){this.children=[];this._text=String(v);}
  get textContent(){return this._text+this.children.map(c=>c.textContent).join('');}
  setAttribute(name,v){this.attrs[name]=String(v);}
  removeAttribute(name){delete this.attrs[name];}
  append(...items){for(const child of items){child.parent=this;this.children.push(child);}}
  prepend(item){this.children.unshift(item);item.parent=this;}
  replaceChildren(...items){this._text='';this.children=[];this.append(...items);}
  get firstElementChild(){return this.children[0];}
  get lastElementChild(){return this.children.at(-1);}
  get tHead(){return this.children[0];}
  closest(tag){return this.tag===tag?this:this.parent.closest(tag);}
  getContext(){
    return new Proxy({measureText:s=>({width:6*s.length})},{get:(t,k)=>t[k]||(()=>{})});
  }
  getBoundingClientRect(){return {left:0,top:0};}
  flatten(){return [this,...this.children.flatMap(c=>c.flatten())];}
}
global.window={devicePixelRatio:1.25};
global.document={createElement:tag=>new Element(tag),createElementNS:(_,tag)=>new Element(tag)};
global.ResizeObserver=class {observe(){} disconnect(){disconnected=true;}};
const host=new Element('div');
let state={tab:'dvh',source:'A',roi:0,p:relative(0),pair:-1,ball:-1,line:[],drawing:false};
const patch=p=>{Object.assign(state,p);panel.draw(data,state);};
const panel=create(host,patch);
const find=fn=>host.flatten().find(fn),button=label=>find(e=>e.tag==='button'&&e.textContent===label);
const cls=key=>find(e=>e.className===key);
const select=id=>find(e=>e.dataset.tab===id).onclick();
panel.draw(data,state);
assert(host.textContent.includes('D95'));assert(host.textContent.includes('B−A'));
const roi=find(e=>e.tag==='select');roi.value='3';roi.onchange();
assert.equal(state.roi,3);assert(host.textContent.includes('局部 99.99%'));
assert.equal(find(e=>e.tag==='select'),roi);
select('line');
const toggle=button('画线'),previous=samples;
patch({p:relative(1)});
assert.equal(samples,previous);
toggle.onclick();assert(state.drawing);assert.equal(button('取消'),toggle);
patch({line:[relative(-1)],p:relative(-1)});assert(host.textContent.includes('终点'));
patch({line:[relative(-1),relative(1)],drawing:false,p:relative(1)});
assert.equal(button('画线'),toggle);button('起点').onclick();assert.deepEqual(state.p,relative(-1));
select('pairs');button('谷 2').onclick();
assert.deepEqual(state.p,relative(2));assert.equal(state.pair,0);assert.equal(state.ball,-1);
patch({source:'B'});button('峰 1 7').onclick();assert.deepEqual(state.p,relative(4));
button('转剖面').onclick();assert.equal(state.tab,'line');assert.deepEqual(state.line,[relative(4),relative(0)]);
select('balls');assert(host.textContent.includes('偏高'));
button('筛查').onclick();
const row=cls('eva-grid').children[0].children[1].children[0];
row.onclick();assert.equal(state.ball,7);assert.equal(state.pair,-1);assert.deepEqual(state.p,relative(28));
assert.equal(row.attrs['aria-selected'],'true');
find(e=>e.title==='扩展分析面板').onclick();assert.equal(state.large,true);
find(e=>e.title==='折叠分析面板').onclick();assert.equal(state.collapsed,true);assert.equal(host.inert,true);
patch({collapsed:false,tab:'dvh'});assert.equal(host.inert,false);assert(cls('eva-reading').textContent.includes('D95'));
panel.draw(null,null);assert(!host.textContent.includes('GTV 1'));assert.equal(cls('eva-reading').textContent,'');
const next={...data,studies:[a],presets:[]};
panel.draw(next,{...state,tab:'dvh',source:'A'});assert(host.textContent.includes('未记录结构'));
panel.destroy();assert(disconnected);assert.equal(host.children.length,0);
console.log('PASS isolated panel changes, stable controls, archived locations, sorting, clearing and destruction');
