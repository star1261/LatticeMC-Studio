'use strict';

// Exercise the public renderer and input hooks with small synthetic grids.
// Capture canvas commands and pixels only. No browser, archive or GPU needed.
const assert=require('node:assert/strict');
const vm=require('node:vm'),path=require('node:path'),fs=require('node:fs');

class Trace {
  constructor(){this.ops=[]}
  rect(...p){this.ops.push(['rect',...p])}
  moveTo(...p){this.ops.push(['move',...p])}
  lineTo(...p){this.ops.push(['line',...p])}
}
class Context extends Trace {
  constructor(){super();this.stack=[];this.globalCompositeOperation='source-over'}
  createImageData(w,h){return {width:w,height:h,data:new Uint8ClampedArray(w*h*4)}}
  putImageData(image){this.image=image}
  setTransform(...m){this.ops.push(['matrix',...m])}
  save(){
    this.stack.push({globalCompositeOperation:this.globalCompositeOperation,strokeStyle:this.strokeStyle,
      globalAlpha:this.globalAlpha,lineWidth:this.lineWidth});
  }
  restore(){assert.ok(this.stack.length);Object.assign(this,this.stack.pop())}
  beginPath(){this.path=new Trace()}
  moveTo(...p){this.path.moveTo(...p)}
  lineTo(...p){this.path.lineTo(...p)}
  rect(...p){this.path.rect(...p)}
  arc(...p){this.ops.push(['circle',...p])}
  ellipse(...p){this.ops.push(['ellipse',...p])}
  clip(arg){this.ops.push(['clip',arg])}
  translate(...p){this.ops.push(['translate',...p])}
  scale(...p){this.ops.push(['scale',...p])}
  drawImage(canvas,...p){this.ops.push(['image',canvas.ctx.image,...p])}
  stroke(path=this.path){this.ops.push(['stroke',this.strokeStyle,path?.ops,this.globalCompositeOperation])}
  fillText(...p){this.ops.push(['text',...p])}
  clearRect(){this.ops=[]}
  fill(){this.ops.push(['fill',this.fillStyle])}
  strokeText(){}strokeRect(){}setLineDash(){}rotate(){}
}
class Canvas extends EventTarget {
  constructor(){
    super();this.style={};this.ctx=new Context();this.clientWidth=206;this.clientHeight=156;
  }
  getContext(){return this.ctx}
  getBoundingClientRect(){return {left:7,top:11,width:this.clientWidth,height:this.clientHeight}}
  focus(){this.focused=true}
  send(type,params={}){
    const e=new Event(type,{cancelable:true});
    Object.assign(e,{clientX:110,clientY:89,button:0,pointerId:1,isPrimary:true},params);
    this.dispatchEvent(e);
    return e;
  }
  click(params={}){this.send('pointerdown',params);this.send('pointerup',params)}
  all(op){return this.ctx.ops.filter(item=>item[0]===op)}
  labels(){return this.all('text').map(v=>v[1])}
}
const sandbox=vm.createContext({window:{devicePixelRatio:1.5},document:{createElement:()=>new Canvas()},
  Path2D:Trace,AbortController});
for(const name of ['shared/dose-overlay','eval/eval-model','eval/planes']){
  const file=path.join(__dirname,'../ui',name+'.js');
  vm.runInContext(fs.readFileSync(file,'utf8'),sandbox,{filename:file});
}
const {LmcPlanes,LmcEvalModel:M}=sandbox.window;
const geometry={shape:[4,3,3],half_mm:[4,3,4.5],spacing_mm:[2,2,3],center_mm:[100,200,300]};
const edges=[[-3,-1,1,2],[-2,0,2],[-1.5,.5,2.5]];
const axes=edges.map(e=>e.slice(1).map((n,j)=>(n+e[j])/2));
const points=[[0,0,.6],[-2,0,-3],[2,0,3]];
function study(reverse=false){
  const values=Float32Array.from({length:12},(_,k)=>reverse?11-k:k);
  return {shape:[3,2,2],spacing_mm:[2,2,2],edges,axes,values,
    balls:[{index:1,radius_mm:1,center_mm:[100,200,300.6]}],
    record:{config:{points},profiles:{pairs:[{a:2,b:3}]},
      locations:[{kind:'inner',role:'site',b:null,center:points[0],rmax_mm:2}]}};
}
const scan=Int16Array.from({length:36},(_,k)=>k-18);
const data=M.init({geometry,same_grid:true,studies:[study(),study(true)]},scan);
const saved=scan.slice(),original=data.studies[0].values.slice();
const samples=[];
data.color=(x,s)=>{samples.push(x);return M.color(x,s)};
const bits=new Uint8Array(5);
bits[22>>3]|=1<<(22&7); // CT voxel [2,1,1]
data.overlays=[{index:3,color:'#a50373',bits}];
function open(axis=2,extra={}){
  const canvas=new Canvas(),history=[];
  const s={...M.defaults(),p:[0,0,0],ref:10,ww:255,wl:0,...extra};
  const view=LmcPlanes.create(canvas,axis,patch=>{
    history.push(patch);Object.assign(s,patch);view.draw(data,s);
  });
  const redraw=patch=>{
    Object.assign(s,patch);s.paint++;samples.length=0;view.draw(data,s);
    assert.equal(canvas.ctx.stack.length,0);
  };
  redraw({});
  return {view,canvas,s,history,redraw};
}
const near=(a,b)=>assert.ok(Math.abs(a-b)<1e-7,`${a} != ${b}`);
for(const axis of [2,1,0]){
  const {view,canvas,s}=open(axis);
  assert.deepEqual(samples,[[4,6,5,7],[2,6,10,3,7,11],[0,4,8,2,6,10]][axis]);
  assert.deepEqual(canvas.labels().slice(0,4),[['A','P','S','I'],['R','L','S','I'],['R','L','A','P']][axis]);
  assert.equal(canvas.width,309);assert.equal(canvas.height,234);
  const image=canvas.all('image')[0][1],scale=canvas.all('scale')[0];
  assert.equal(image.width,axis===0?3:4);assert.equal(image.height,3);
  assert.equal(image.data[0],new Uint8ClampedArray([127.5+[18,3,1][axis]-18])[0]);
  assert.equal(Math.sign(scale[2]),axis===2?1:-1);
  const mask=canvas.all('stroke').find(p=>p[1]==='#a50373')[2];
  assert.equal(mask.length,8);
  assert.deepEqual(mask[0],['move',axis===0?-1:0,axis===2?-1:-1.5]);
  canvas.click({clientX:135,clientY:114});
  near(s.p[axis],0);
  near(s.p[axis===0?1:0],25/scale[1]);
  near(s.p[axis===2?1:2],25/scale[2]);
  view.destroy();
}

{
  const {view,canvas,redraw}=open();
  // Dose covers [-3,2) x [-2,2), leaving part of the CT unscored.
  assert.deepEqual(canvas.all('image').slice(1).map(a=>a.slice(2)),
    [[0,0,2,2,-3,-2,4,4],[2,0,1,2,1,-2,1,4]]);
  assert.ok(canvas.all('clip').some(a=>a[1]==='evenodd'));
  const circle=canvas.all('circle').find(a=>a[1]===0&&a[2]===0);
  near(circle[3],.8);
  redraw({showShells:true,showPairs:true,pair:0,ray:{center:[0,0,0],direction:[.6,0,.8],radius:2}});
  assert.deepEqual(canvas.all('stroke').find(a=>a[1]==='#ffea86')[2],[['move',-1,0],['line',1,0]]);
  near(canvas.all('ellipse')[0][3],2.5);
  assert.ok(canvas.all('circle').some(a=>Math.abs(a[3]-Math.sqrt(4-.36))<1e-6));
  const a=data.studies[0];
  a.arm='g';
  a.record.profiles.pairs[0].arms={g:{peak_a:{lps_mm:[100,200,300]},peak_b:{lps_mm:[101,200,301.5]},
    valley:{lps_mm:[100,201,299]}}};
  data.outliers=study=>new Set(study===a?[0]:[]);
  redraw({showPeaks:true,showIssues:true,showBalls:false,showShells:false,ray:null});
  assert.ok(canvas.all('stroke').some(p=>p[1]==='#ff9ede'));
  assert.deepEqual(canvas.all('fill').map(p=>p[1]),['#ff7353','#6ee3ff']);
  redraw({p:[0,0,3]});
  assert.deepEqual(canvas.all('fill').map(p=>p[1]),['#ff7353']);
  assert.ok(!canvas.all('stroke').some(p=>p[1]==='#ff9ede'));
  redraw({showPeaks:false,showIssues:false,p:[0,0,0]});
  redraw({style:'lines',levels:[20,50,80].map(pct=>({pct,on:true,color:'level'+pct})),
          cut:25,hideUpper:true,upper:65});
  const lines=canvas.all('stroke').filter(a=>a[1].startsWith('level'));
  assert.equal(lines.length,1);assert.equal(lines[0][1],'level50');
  assert.ok(lines[0][2].length>0);assert.deepEqual(samples,[]);
  const levels=[{pct:80,color:'#445566',on:false},{pct:40,color:'#112233',on:true}];
  redraw({style:'fill',cut:0,hideUpper:false,levels});
  const rgb=i=>Array.from(canvas.all('image')[1][1].data.slice(i*4,i*4+4));
  assert.deepEqual(rgb(1),[17,34,51,255]); // exactly 40%
  assert.deepEqual(rgb(2),[0,0,0,0]);       // disabled 80% interval
  assert.deepEqual(rgb(4),[17,34,51,255]);  // 60% included in the 40% fill
  redraw({style:'bands',bandWidth:2});
  assert.deepEqual(rgb(1),[17,34,51,255]);assert.deepEqual(rgb(4),[0,0,0,0]);
  redraw({style:'hotcold',cut:0,hideUpper:false});
  assert.deepEqual(samples,[]); // With no selection, Hot/Cold has no target.
  data.selectedBits=bits;
  const overlays=data.overlays;data.overlays=[];
  redraw({});
  assert.equal(samples[0],0);
  const clip=canvas.all('clip').find(a=>a[1] instanceof Trace);
  assert.deepEqual(clip[1].ops,[['rect',0,-1,2,2]]);
  assert.deepEqual(Array.from(canvas.all('image')[1][1].data.slice(0,4)),[24,136,255,255]);
  data.selectedBits=null;data.overlays=overlays;
  redraw({style:'wash',source:'B'});
  assert.deepEqual(samples,[11,7,3,9,5,1]);
  data.difference();redraw({source:'delta'});
  assert.deepEqual(samples,[11,3,-5,7,-1,-9]);
  const rse=new Float32Array(12).fill(NaN);rse[0]=0;rse[10]=7;data.attach('rse',rse);
  redraw({source:'rse'});
  assert.deepEqual(samples,[0,7]);assert.ok(canvas.labels().includes('RSE 无可用值'));
  assert.ok(canvas.all('stroke').some(a=>a[3]==='source-in'));
  assert.equal(canvas.all('image')[0][1].data[3],0);
  assert.equal(canvas.all('image')[0][1].data[7],255);
  redraw({p:[2,0,0]});assert.ok(canvas.labels().includes('定位点未计分'));
  redraw({p:[0,0,2.5]});assert.ok(canvas.labels().includes('切面未计分'));
  assert.equal(canvas.all('image').length,1);assert.deepEqual(samples,[]);
  redraw({p:[0,0,.5],source:'A'});assert.deepEqual(samples,[1,5,9,3,7,11]);
  redraw({p:[0,0,0],ct:false});assert.equal(canvas.all('image').length,2);
  view.draw(null,null);assert.equal(canvas.all('image').length,0);
  view.destroy();
}
{
  const {view,canvas,s,history,redraw}=open();
  canvas.click({clientX:9});assert.equal(history.length,0); // margin outside image
  canvas.click({clientX:135,clientY:114});assert.deepEqual(s.p,[1,1,0]);
  canvas.send('wheel',{deltaY:-120});assert.deepEqual(s.p,[1,1,3]);
  canvas.send('wheel',{deltaY:120});assert.deepEqual(s.p,[1,1,0]);
  canvas.send('wheel',{deltaY:-120,ctrlKey:true,clientX:135,clientY:114});
  canvas.click({clientX:135,clientY:114});near(s.p[0],1);near(s.p[1],1);
  view.reset();
  canvas.send('pointerdown',{button:1});canvas.send('pointermove',{clientX:135});
  canvas.send('pointerup',{button:1,clientX:135});canvas.click();near(s.p[0],-1);
  view.reset();
  canvas.send('pointerdown',{button:2});canvas.send('pointermove',{clientX:135,clientY:64});
  canvas.send('pointerup',{button:2});
  assert.ok(s.ww>255&&s.wl>0);
  canvas.click();canvas.send('dblclick');assert.equal(s.solo,2);
  canvas.send('keydown',{key:'Enter'});assert.equal(s.solo,-1);
  canvas.send('keydown',{key:'Home'});assert.equal(s.p[2],-3);
  canvas.send('keydown',{key:'ArrowUp'});assert.equal(s.p[2],0);
  redraw({drawing:true,line:[],pair:0});
  canvas.click();assert.equal(s.line.length,1);assert.equal(s.drawing,true);
  canvas.click();assert.equal(s.line.length,1);
  canvas.send('pointermove',{clientX:160});canvas.click({clientX:160});
  assert.equal(s.line.length,2);assert.equal(s.drawing,false);
  assert.equal(s.tab,'line');assert.equal(s.pair,-1);near(s.line[1][0],2);
  canvas.send('dblclick');assert.equal(s.solo,-1);
  const n=history.length;
  canvas.send('pointerdown');canvas.send('pointercancel');canvas.send('pointerup');
  assert.equal(history.length,n);
  view.destroy();assert.equal(canvas.all('image').length,0);
  canvas.click();canvas.send('wheel',{deltaY:120});
  assert.equal(history.length,n);
}
assert.deepEqual(scan,saved);assert.deepEqual(data.studies[0].values,original);
assert.deepEqual(Array.from(bits),[0,0,64,0,0]);
console.log('PASS: synthetic native CT, cropped dose, ROI, isodose, fills, bands, Hot/Cold, RSE, delta, sphere, beam and interaction');
