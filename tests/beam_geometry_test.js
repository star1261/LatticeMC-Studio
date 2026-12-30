'use strict';
// node tests/beam_geometry_test.js — independent synthetic geometry, no DICOM or GPU.
const assert=require('node:assert/strict'),path=require('node:path');
global.window=global;
for(const name of ['hospital/rt-geometry','hospital/rt-field','shared/beam-paths','shared/beam-fraction','reports/beam-coverage'])
  require(path.join(__dirname,'../ui',name+'.js'));
const near=(x,y,eps=1e-7)=>assert.ok(Math.abs(x-y)<eps,x+' versus '+y);
const ct={center_mm:[-11,63,117],first_center_mm:[-30,38,105],spacing_mm:[1,2.5,3],half_mm:[19.5,26.25,13.5]};
const scan=[39,21,9].map((n,a)=>Array.from({length:n},(_,i)=>i).filter(i=>a===1||i%4!==3));
const planes=[[1,2,0],[0,2,1],[0,1,2]];
let n=0;
function compare(model){
  for(const [a,b,c] of planes)for(const level of [-9.5,-3,0,4.1,7.5]){
    const arr=model.plane(c,level,scan);
    assert.equal(arr,model.plane(c,level,scan));
    let i=0;
    for(const j of scan[b])for(const k of scan[a]){
      const q=[];
      q[a]=ct.first_center_mm[a]-ct.center_mm[a]+k*ct.spacing_mm[a];
      q[b]=ct.first_center_mm[b]-ct.center_mm[b]+j*ct.spacing_mm[b];q[c]=level;
      const p=model.probe(q);
      near(arr[i],p.weight,1e-6);
      assert.equal(arr[i]===0,p.weight===0);i++;n++;
    }
    assert.equal(i,arr.length);
  }
}
const cfg={points:[[0,-13,0],[1,13,0],[0,-13,3]]};
const old=new BeamCoverage(cfg,null,ct);
assert.deepEqual(old.bands.gaps,[16]);
assert.deepEqual(old.gapCells([{k:0,mm:-8},{k:1,mm:.5},{k:2,mm:4}]),[{k:1,mm:.5}]);
assert.deepEqual(old.gapCells([{k:0,mm:-8},{k:1,mm:8}]),[]);
near(old.dirs[0].d[0],Math.sin(Math.PI/24));
near(old.dirs[0].d[2],Math.cos(Math.PI/24));
assert.equal(old.probe([0,0,0]).hits,0);
assert.equal(old.probe([0,-13,0]).hits,48);
assert.equal(old.probe([0,-13,0]).paths,72);
compare(old);
old.select(0,0);compare(old);
assert.equal(old.probe([0,-13,0]).weight,1);
const review={balls:[{beam_mm:6,fluence:.1},{beam_mm:10,fluence:.2},{beam_mm:11,fluence:.7}]};
for(const beam of [
  {mode:'arc',count:8,offset_deg:-90},
  {mode:'vectors',directions:[[2,0,0,2],[0,0,-1,4],[0,3,0,5],[1,-2,3,7],[1,1e-6,-1e-5,1]]},
  {mode:'sweep',arcs:[['XY',15,-360,-90,90,1]]},
  {mode:'sweep',arcs:[['YZ',62,360,0,0,2]]},
  {mode:'sweep',arcs:[['XZ',25,-180,-55,43,2],['XY',180,39,10,10,1]]}
]){
  const model=new BeamCoverage({...cfg,plan:{beam}},review,ct);
  compare(model);model.select(0,0);compare(model);
}
const create=beam=>new BeamCoverage({points:[[0,0,0]],plan:{beam}},{balls:[{beam_mm:10,fluence:1}]},ct);
const full=create({mode:'sweep',arcs:[['XZ',17,360,-90,90,1]]});
for(const p of [[0,0,10],[10,0,0],[0,6,-8]])near(full.probe(p).weight,1-Math.sqrt(.75));
const planar=create({mode:'sweep',arcs:[['XY',0,-360,0,0,1]]});
near(planar.probe([6,8,0]).weight,1/3);
near(planar.probe([0,0,5.1]).weight,0);
const vect=create({mode:'vectors',directions:[[0,0,-2,1],[1,0,0,3]]});
near(vect.probe([0,0,-8]).weight,.25);near(vect.probe([8,0,0]).weight,.75);
const cp={iso:ct.center_mm,projection:{normal:[0,-1,0],u:[1,0,0],v:[0,0,1]},
  positions:{ASYMX:[-4,9],ASYMY:[-9,7],MLCX:[-3,1,6,8],MLCY:[-5,-7,2,5]}};
const beam={sad_mm:1000,devices:{ASYMX:{},ASYMY:{},MLCX:{pairs:2,bounds:[-10,0,10]},
  MLCY:{pairs:2,bounds:[-10,4,10]}}};
const geo=HospitalGeometry,aperture=HospitalField.aperture(beam,cp);
const shift=q=>q.map((v,i)=>ct.center_mm[i]+v);
assert.equal(geo.direction(cp),'前 → 后');
assert.equal(geo.projectPoint(beam,cp,shift([0,-1000,0])),null);
assert.equal(geo.projectPoint(beam,{...cp,projection:null},ct.center_mm),null);
assert.equal(geo.polygons(beam,{...cp,projection:null},aperture,ct,0,1,2,0),null);
for(const t of [.8,1,1.2]){
  const [x,y]=geo.projectPoint(beam,cp,shift([3*t,1000*(t-1),-4*t]));
  near(x,3);near(y,-4);assert(geo.contains(aperture,x,y));
}
assert(!geo.contains(aperture,0,0)); // lower edge of second leaf pair
assert(geo.contains(aperture,1,0));
assert(!geo.contains(aperture,8,0));
assert(!geo.contains(aperture,4,5));
assert(geo.contains(aperture,4,4.9));
assert(!geo.contains(aperture,3,4.9));
const jaws={jaws:[-4,9,-9,7],leaves:[]};
for(const level of [-15,0,15]){
  const [[poly]]=geo.polygons(beam,cp,jaws,ct,0,2,1,level);
  near(Math.min(...poly.map(p=>p[0])),-4*(1+level/1000));
  near(Math.max(...poly.map(p=>p[0])),9*(1+level/1000));
}
// A whole slice lying on a leaf division must not show both neighbours.
const [strips]=geo.polygons(beam,cp,{...aperture,leaves:aperture.leaves.slice(0,1)},ct,0,1,2,0);
assert.equal(strips.length,1);assert(strips[0].every(([x])=>x>0));
function inside(poly,x,y){
  let yes=false;
  for(let i=0,j=poly.length-1;i<poly.length;j=i++){
    const [u,v]=poly[i],[a,b]=poly[j];
    if((v>y)!==(b>y)&&x<(a-u)*(y-v)/(b-v)+u)yes=!yes;
  }
  return yes;
}
let m=0;
for(const g of [0,.78,Math.PI/2,2.8,4.4]){
  const s=Math.sin(g),c=Math.cos(g),t=Math.PI/6;
  const pose={...cp,iso:shift([.7,-1.3,2.75]),projection:{normal:[s,-c,0],
    u:[c*Math.cos(t),s*Math.cos(t),Math.sin(t)],v:[-c*Math.sin(t),-s*Math.sin(t),Math.cos(t)]}};
  for(const [a,b,d] of planes)for(const level of [-5,.25,7]){
    const groups=geo.polygons(beam,pose,aperture,ct,a,b,d,level);
    for(let x=-11.21;x<12;x+=.75)for(let y=-11.81;y<12;y+=.8){
      const p=[];p[a]=x;p[b]=y;p[d]=level;
      const hit=!!groups.length&&groups.every(group=>group.some(poly=>inside(poly,x,y)));
      const probe=geo.projectPoint(beam,pose,shift(p));
      assert.equal(hit,geo.contains(aperture,...probe));m++;
    }
  }
}
console.log(n+' coverage pixels and '+m+' projected aperture points agree.');
