'use strict';
// Deterministic CPU tests. Compare analytic solid-angle fractions with
// direct sampling of directions, without using the coverage implementation.
global.window=global;
const assert=require('node:assert/strict');
for(const name of ['shared/beam-paths','shared/beam-fraction','reports/beam-coverage','reports/beam-screen'])
  require('../ui/'+name+'.js');
const {direction,frame,span,expand,apply,catalog,parseWeights,sampleRows}=BeamPaths;
const close=(a,b,e=1e-10)=>assert.ok(Math.abs(a-b)<=e,a+' vs '+b);
assert.equal(span(350,10,1,false),20);
assert.equal(span(350,10,-1,false),-340);
assert.equal(span(10,350,-1,false),-20);
assert.equal(span(-26,334,-1,true),-360);
assert.equal(span(0,360,1,false),0);
assert.deepEqual(parseWeights('1, 2 0，.5'),[1,2,0,.5]);
for(const text of ['1,,1','-2','0 0','1 bad','1 Infinity','1,','0xab'])assert.throws(()=>parseWeights(text));
const plan={mode:'sweep',arcs:[['XZ',350,20,0,0,1],['XY',10,-180,-20,20,3]],
            angular_weights:[[1,2,0,1],[3,1]],tilts:[[0,0],[-30,73]]};
const pieces=expand(plan);
assert.deepEqual(pieces.map(r=>[r.i,r.j,r.start,r.span,r.w*4]),
  [[0,0,350,5,1],[0,1,355,5,2],[0,3,5,5,1],[1,0,10,-90,9],[1,1,-80,-90,3]]);
const switched=apply(plan,catalog[1][2]);
assert.equal(switched.count,120);
for(const key of ['angular_weights','arcs','tilts'])assert.ok(!(key in switched));
const counts=Array(360).fill(0);
[1,2,1,9,3].forEach((v,i)=>{counts[i*72]=v*100;});
const nominal=sampleRows(plan,null);
assert.equal(nominal.summary[0].observed,null);
const measured=sampleRows(plan,{photons:1600,counts});
assert.deepEqual(measured.summary.map(s=>[s.observed,s.probability]),[[400,.25],[1200,.75]]);
close(measured.detail.reduce((a,x)=>a+x.probability,0),1);
assert.equal(measured.detail.reduce((a,x)=>a+x.observed,0),1600);
assert.ok(measured.detail.filter(r=>r.path===1&&r.sector===3).every(r=>!r.observed&&!r.probability));
assert.throws(()=>sampleRows(plan,{photons:1601,counts}));
assert.throws(()=>sampleRows(plan,{photons:1600,counts:counts.slice(0,-1)}));
const oblique=frame('XZ',[30,0]);
direction(oblique,0).forEach((x,i)=>close(x,[0,.5,Math.sqrt(.75)][i]));
direction(oblique,90).forEach((x,i)=>close(x,[1,0,0][i]));
const point=(x,y,z)=>[x,y,z];
const q=[point(0,0,0),point(0,0,5),point(0,10,0),point(0,0,10),point(0,6,-8),point(6,8,0),
         point(-8,20,-17),point(-3.4,1,5.5),point(3,-8,-4),point(40,39,-23),point(10,0,0)];
const extra=[
  {mode:'sweep',arcs:[['XZ',350,20,0,0,1]]},
  {mode:'sweep',arcs:[['XY',85,-350,24,24,1]],tilts:[[-51,-78]]},
  {mode:'sweep',arcs:[['YZ',-100,360,-55,38,1]],tilts:[[82,183]]},
  {mode:'sweep',arcs:[['XZ',50,-360,-90,1,1]]},
  {mode:'sweep',arcs:[['XZ',20,360,35,85,1]]},
  {mode:'sweep',arcs:[['XZ',20,360,-80,-27,1]]},
  {mode:'sweep',arcs:[['XZ',20,360,0,90,1]]},
  {mode:'sweep',arcs:[['XY',0,360,90,90,1]]},
  {mode:'sweep',arcs:[['XZ',10,-20,0,0,1]],angular_weights:[[1,2,0,4]]}
];
let largest=0,total=0;
for(const beam of [...catalog.slice(2).map(r=>r[2]),...extra]){
  for(const r of expand(beam)){
    const N=r.lo===r.hi?20003:70001,expected=q.map(()=>0);
    for(let i=0;i<N;i++){
      const v=(i*.6180339887498949+.5)%1;
      const [a,b,c]=direction(r.basis,r.start+r.span*(i+.5)/N,r.low+(r.high-r.low)*v);
      q.forEach(([x,y,z],k)=>{
        if((y*c-z*b)**2+(z*a-x*c)**2+(x*b-y*a)**2<=25+1e-11)expected[k]++;
      });
    }
    q.forEach(([x,y,z],k)=>{
      const exact=BeamFraction.fraction(r,x,y,z,25);
      assert.ok(exact>=0&&exact<=1);
      const error=Math.abs(exact-expected[k]/N);
      largest=Math.max(error,largest);total++;
      assert.ok(error<(r.lo===r.hi?.00013:.0008),JSON.stringify({x,y,z,r,exact,check:expected[k]/N}));
    });
  }
}
const withBand={mode:'sweep',arcs:[['XZ',0,360,-30,30,1]]};
const collimated={mode:'sweep',arcs:[['XZ',0,90,0,0,1]],angular_weights:[[0,1]]};
const single=b=>new BeamCoverage({points:[[0,0,0]],plan:{beam:b}},null,{});
assert.equal(single(collimated).probe([0,0,100]).weight,0);
close(single(collimated).probe([100,0,0]).weight,Math.asin(.05)/(Math.PI/4));
close(single(withBand).probe([0,0,10]).weight,2*(1-Math.sqrt(.75)));
close(single(withBand).probe([0,10,0]).weight,0);
const ct={shape:[41,35,27],first_center_rel_mm:[-100,-85,-65],spacing_mm:[5,5,5],
          first_center_mm:[-110,-80,-65],center_mm:[-10,5,0]};
const scan=ct.shape.map(n=>Array.from({length:n},(_,i)=>i));
const cfg={points:[[0,-13,0],[0,13,0]]},profiles={pairs:[{a:1,b:2}]};
for(const beam of [...catalog.map(r=>r[2]),...extra,plan]){
  const m=new BeamCoverage({...cfg,plan:{beam}},null,ct);
  for(const a of [0,1,2]){
    const [b,c]=[0,1,2].filter(v=>v!==a);
    let n=0;
    const field=m.plane(a,3.5,scan);
    for(const j of scan[c])for(const i of scan[b]){
      const v=[];v[b]=ct.first_center_rel_mm[b]+i*5;v[c]=ct.first_center_rel_mm[c]+j*5;v[a]=3.5;
      close(field[n++],m.probe(v,true),1e-6);
    }
  }
}
const mask=new Uint8Array(Math.ceil(41*35*27/8));
const set=BeamScreen.sampleSet(cfg,null,ct,profiles,mask,[0,-13,0]);
const run=BeamScreen.compare(cfg,null,ct,set);
assert.equal(set.spacing,26);
assert.equal(run(catalog[2]).zeros,1);
assert.equal(run(catalog.at(-1)).zeros,0);
assert.equal(run(catalog[2]).ripple,0);
assert.ok(run(catalog[0]).ripple>run(catalog[1]).ripple);
mask.fill(255);
const empty=BeamScreen.sampleSet(cfg,null,ct,profiles,mask,[0,-13,0]);
assert.ok(!empty.ring.length&&!empty.on.length&&!empty.off.length);
console.log('PASS angular paths, tilted frames, histogram, overlap and coverage;',total,'integrals, max error',largest);
