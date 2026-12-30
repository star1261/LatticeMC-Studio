// Browser-independent grid and renderer agreement, including a cropped tail.
'use strict';
const assert=require('node:assert/strict');
global.window=global;
require('../ui/shared/beam-paths.js');
require('../ui/eval/eval-model.js');
require('../ui/eval/dose-scene.js');
const m=window.LmcEvalModel,scene=window.LmcDoseScene;
const close=(a,b)=>assert.ok(Math.abs(a-b)<1.e-6,[a,b].join(' vs '));
const shape=[3,2,1],spacing_mm=[2,3,7];
const edges=[[-4,-2,0,.75],[-3,0,2],[-1,1]],axes=[[-3,-1,.375],[-1.5,1],[0]];
const values=new Float32Array([1,2,3,4,5,6]);
const f={shape,spacing_mm,edges,axes,values,record:{config:{points:[[0,0,0]]}}};
const geometry={shape:[10,6,2],spacing_mm:[1,1,1],half_mm:[5,3,1],center_mm:[51,22,106]};
const scan=new Int16Array(120);
const b={...f,values:new Float32Array([0,0,0,6,6,6])};
const data=m.init({geometry,studies:[f,b],same_grid:true},scan);
assert.equal(data.sample([-4,-3,-1]),1);
assert.equal(data.sample([0,0,0]),6);
assert.equal(data.sample([-.4,-.7,0]),3);
for(const p of [[-4.01,0,0],[.75,-1,0],[0,2,0],[0,0,1]])assert.ok(Number.isNaN(data.sample(p)));
assert.deepEqual(m.ctIndex(geometry,m.ctPoint(geometry,[3,1,0])),[3,1,0]);
assert.deepEqual(m.profilePoint(geometry,{lps_mm:[50,20,106]}),[-1,-2,0]);
const render=scene.sampler(f,false);
for(let i=0;i<59;i++)for(let j=0;j<31;j++){
  const p=[-4+i/59*4.75,-3+j/31*5,.1];
  close(render(...p),data.sample(p,'A',true));
}
assert.deepEqual(Array.from(data.difference().values),[-1,-2,-3,2,1,0]);
assert.deepEqual(Array.from(values),[1,2,3,4,5,6]);
assert.throws(()=>m.init({geometry,studies:[f,{...b,edges:[[-4,-2,0,.8],...edges.slice(1)]}],
                         same_grid:true},scan).difference());
assert.throws(()=>m.init({geometry,studies:[f,b],same_grid:false},scan).difference());
data.attach('rse',new Float32Array([NaN,0,3,4,NaN,12]));
assert.equal(data.sample([-3,1,0],'rse',true),0);
assert.ok(Number.isNaN(data.sample([-3,-1.5,0],'rse')));
assert.ok(Number.isNaN(data.sample([-3,-.25,0],'rse',true)));
assert.equal(scene.sampler(data.field('rse'),true)(0,1,.9),12);
assert.equal(data.extrema('rse').n,4);
assert.deepEqual(data.extrema('A').max,[.375,1,0]);
const bits=new Uint8Array(15);
assert.equal(data.extrema('A',bits),null);
const single=new Uint8Array(15),offset=m.off(geometry.shape,...m.ctIndex(geometry,[-1,1,0]));
single[offset>>3]|=1<<(offset&7);
assert.equal(data.extrema('A',single).high,4);
const st={...m.defaults(),p:[0,0,0],ref:6};
assert.equal(m.color(NaN,st),-1);
assert.notEqual(m.color(.002,st),-1);
assert.equal(m.color(.2,{...st,cut:5}),-1);
assert.equal(m.color(0,{...st,style:'hotcold'}),0x1888ff);
assert.equal(m.color(1,{...st,style:'hotcold'}),-1);
assert.equal(m.color(5,{...st,style:'hotcold'}),0xff412d);
assert.equal(m.color(6,{...st,style:'lines'}),-1);
assert.equal(m.color(6,{...st,hideUpper:true,upper:90}),-1);
assert.equal(m.color(6,{...st,style:'fill'}),m.packed(st.levels[0].color));
assert.equal(m.color(4.8,{...st,style:'fill'}),m.packed(st.levels[2].color));
assert.equal(m.color(4.2,{...st,style:'bands'}),-1);
assert.equal(m.color(0,{...st,source:'delta'}),-1);
assert.notEqual(m.color(0,{...st,source:'rse'}),-1);
const cam={theta:0,elev:0,zoom:1,radius:8,focus:[0,0,0]};
const frame=scene.frame(cam,data,st,500,300);
assert.deepEqual(frame.max,[.75,2,1]);assert.equal(frame.levelMax,6);
assert.deepEqual(scene.intersect(frame,[0,0,0],[0,1,0]),[-3,2]);
assert.equal(scene.intersect(frame,[1,0,0],[0,1,0]),null);
assert.ok(scene.pick(frame,250,150));
for(const side of [1,-1]){
 const cut=scene.frame(cam,data,{...st,clip:'oblique',az:90,el:0,side},500,300);
 const hit=scene.intersect(cut,[0,0,0],[0,1,0]);
 close(hit[0],side===1?0:-3);close(hit[1],side===1?2:0);
}
const beam={mode:'sweep',arcs:[['XY',0,360,0,0,1]],linked:true,diameter_mm:10};
const study={record:{config:{plan:{beam,spheres:[{beam_mm:8}]},points:[[1,2,3]]}},balls:[]};
const ray=m.ray(study,{...st,beamOn:true,ball:0,azimuth:25},m.paths(study));
assert.equal(ray.radius,4);close(ray.direction[0],1);close(ray.direction[1],0);
assert.deepEqual(ray.center,[1,2,3]);
console.log('PASS physical sampling, crop, ROI, missing RSE, signed difference, thresholds, beam and 3D picking');

async function slicedFields(){
  const x=m.init({geometry,studies:[f,b],same_grid:true},scan);
  const stop=new AbortController();stop.abort();
  await assert.rejects(x.differenceAsync(stop.signal),{name:'AbortError'});
  assert.equal(x.field('delta'),undefined);
  const ok=new AbortController().signal;
  assert.deepEqual((await x.differenceAsync(ok)).values,data.difference().values);
  assert.deepEqual(await x.extremaAsync('delta',null,ok),data.extrema('delta'));
  assert.deepEqual(await x.extremaAsync('A',single,ok),data.extrema('A',single));
  x.attach('rse',new Float32Array(6).fill(1));
  assert.equal(x.extrema('rse').high,1);
  x.attach('rse',new Float32Array(6).fill(9));
  assert.equal(x.extrema('rse').high,9);
  const dims=[129,128,64],n=dims.reduce((a,b)=>a*b);
  const grid={shape:dims,axes:dims.map(n=>Array.from({length:n},(_,i)=>i)),
    edges:dims.map(n=>Array.from({length:n+1},(_,i)=>i-.5)),values:new Float32Array(n)};
  const other={...grid,values:new Float32Array(n).fill(42)};
  other.values[n-1]=-3;
  const y=m.init({geometry:{shape:dims},studies:[grid,other],same_grid:true},new Int16Array(n));
  const cancel=new AbortController(),aborted=y.differenceAsync(cancel.signal);
  cancel.abort();await assert.rejects(aborted,{name:'AbortError'});
  assert.equal(y.field('delta'),undefined);
  await y.differenceAsync(ok);
  const range=await y.extremaAsync('delta',null,ok);
  assert.deepEqual(range,{n,low:-3,high:42,min:[128,127,63],max:[0,0,0]});
}
slicedFields().catch(e=>{console.error(e);process.exitCode=1});
