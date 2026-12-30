'use strict';
// Ideal parallel circular research beams. All vectors are propagation
// directions in patient LPS, independent of IEC machine motion or RTPLAN.
(()=>{
const rad=Math.PI/180;
const axes={XZ:[0,2,1],XY:[0,1,2],YZ:[1,2,0]};
const wrap=x=>x>=0&&x<360?x:((x%360)+360)%360;
const span=(start,end,sign,full)=>sign*(full?360:wrap(sign*(end-start)));
const arc=(plane='XZ',band=0)=>[plane,0,360,-band,band,1];
const sweep=(arcs,tilts)=>({mode:'sweep',arcs,...(tilts?{tilts}:{})});
const oblique=tilts=>sweep(tilts.map(()=>arc()),tilts);
// A plane and its negative normal describe the same full orbit. Use a
// Fibonacci hemisphere of normals with equal area in cos(inclination).
function distributed(n){
  const step=180*(3-Math.sqrt(5)),angle=x=>Number(x.toFixed(6));
  return oblique(Array.from({length:n},(_,i)=>[
    angle(Math.acos((i+.5)/n)/rad),angle(wrap(i*step))]));
}
const catalog=[
  ['xz24','XZ · 原版 24 向',{mode:'preset'}],
  ['xz120','XZ · 120 向',{mode:'arc',count:120,offset_deg:7.5}],
  ['xz','XZ · 连续整弧',sweep([arc()])],
  ['xy','XY · 连续整弧',sweep([arc('XY')])],
  ['yz','YZ · 连续整弧',sweep([arc('YZ')])],
  ['orthogonal','三正交弧',sweep([arc(),arc('XY'),arc('YZ')])],
  ['tilt','单斜弧 · 30°',oblique([[30,45]])],
  ['cross','交叉双斜弧 · ±30°',oblique([[30,45],[-30,45]])],
  ['triple','三斜弧 · 45°',oblique([[45,15],[45,135],[45,255]])],
  ['six','六斜弧 · 30° / 60°',oblique([[30,15],[30,135],[30,255],[60,75],[60,195],[60,315]])],
  ['even12','12 斜弧 · 均布法向',distributed(12)],
  ['even30','30 斜弧 · 均布法向',distributed(30)],
  ['band30','仰角带 · ±30°',sweep([arc('XZ',30)])],
  ['band60','仰角带 · ±60°',sweep([arc('XZ',60)])],
  ['sphere','均匀全球面',sweep([arc('XZ',90)])]
];
function apply(beam,path){
  const b={...beam,directions:[],...JSON.parse(JSON.stringify(path))};
  for(const k of ['arcs','angular_weights','tilts'])if(!path[k])delete b[k];
  return b;
}
function frame(plane,[tilt=0,heading=0]=[]){
  const [a,b,c]=axes[plane],sa=Math.sin(heading*rad),sb=Math.cos(heading*rad);
  const sin=Math.sin(tilt*rad),cos=Math.cos(tilt*rad);
  const rotate=(x,y,z)=>{
    const along=x*sa+y*sb,change=(cos-1)*along-sin*z;
    const d=[];d[a]=x+change*sa;d[b]=y+change*sb;d[c]=sin*along+cos*z;
    return d;
  };
  return {a:rotate(1,0,0),b:rotate(0,1,0),n:rotate(0,0,1),rotate};
}
function direction(basis,az,sine=0){
  const h=Math.sqrt(Math.max(0,1-sine*sine));
  return basis.rotate(Math.sin(az*rad)*h,Math.cos(az*rad)*h,sine);
}
function discrete(b){
  if(b.mode==='vectors')return b.directions.map(([x,y,z,w])=>{
    const len=Math.hypot(x,y,z);
    return {d:[x/len,y/len,z/len],w};
  });
  const n=b.mode==='preset'?24:b.count,start=b.mode==='preset'?7.5:b.offset_deg,basis=frame('XZ');
  return Array.from({length:n},(_,i)=>{
    const az=start+i*360/n;
    return {d:direction(basis,az),w:1,az};
  });
}
function parseWeights(text){
  if(!text.trim())return [];
  const pieces=text.trim().split(/\s*[,，]\s*|\s+/);
  if(pieces.length>32||pieces.some(x=>!(/^(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i).test(x)||!Number.isFinite(+x))||
     !pieces.some(x=>+x>0))throw Error('请填 1 至 32 个非负数，至少一个大于零。');
  return pieces.map(Number);
}
// Same order as beam_model.compiled_arcs. Zero intensity sectors remain
// visible in the editor but are absent from the source and its histogram.
function expand(b,includeZeros=false){
  const result=[];
  b.arcs.forEach(([plane,az,span,lo,hi,weight],i)=>{
    const tilt=b.tilts?.[i]||[0,0],basis=frame(plane,tilt);
    const profile=b.angular_weights?.[i]?.length?b.angular_weights[i]:[1];
    const total=profile.reduce((a,x)=>a+x,0);
    profile.forEach((v,j)=>{
      if(!v&&!includeZeros)return;
      const start=j?(az+span*j/profile.length)%360:az;
      result.push({i,j,plane,tilt,basis,start,span:span/profile.length,lo,hi,w:weight*(v/total),
                   low:Math.sin(lo*rad),high:Math.sin(hi*rad)});
    });
  });
  return result;
}
// Twelve bins along each emitted sector, six along sin(elevation).
// Fixed elevation has one populated column in the on-disk native stride.
function sampleRows(b,audit){
  const n=audit?.photons,counts=audit?.counts;
  const swept=b.mode==='sweep',rows=swept?expand(b,true):discrete(b);
  const total=rows.reduce((a,q)=>a+q.w,0);
  const summary=[],detail=[];
  let block=0;
  rows.forEach((r,k)=>{
    const i=swept?r.i:k,prob=r.w/total;
    const label=swept?'弧 '+(i+1):r.az==null?'方向 '+(i+1):'方向 '+(i+1)+' · '+Number(wrap(r.az).toFixed(3))+'°';
    const item=summary[i]??={label,probability:0,observed:counts?0:null};
    item.probability+=prob;
    const A=swept?12:1,E=swept&&r.low!==r.high?6:1;
    const el=e=>Math.asin(Math.min(1,Math.max(-1,r.low+(r.high-r.low)*e/E)))/rad;
    for(let a=0;a<A;a++)for(let e=0;e<E;e++){
      const index=swept?block*72+a*6+e:k;
      const value=counts?(r.w?counts[index]:0):null;
      if(counts)item.observed+=value;
      detail.push({path:i+1,sector:swept?r.j+1:1,plane:r.plane||(b.mode==='vectors'?'LPS':'XZ'),
        tilt:r.tilt?.[0]??0,heading:r.tilt?.[1]??0,
        from:swept?r.start+r.span*a/A:r.az??null,to:swept?r.start+r.span*(a+1)/A:r.az??null,
        low:swept?el(e):b.mode==='vectors'?null:0,high:swept?el(e+1):b.mode==='vectors'?null:0,
        direction:r.d||[],probability:prob/(A*E),observed:value,share:n?value/n:null});
    }
    if(r.w)block++;
  });
  if(counts&&(counts.length!==(swept?block*72:rows.length)||
      !counts.every(v=>Number.isSafeInteger(v)&&v>=0)||summary.reduce((a,s)=>a+s.observed,0)!==n))
    throw Error('采样总数或角度记录不符。');
  return {summary,detail};
}
window.BeamPaths={axes,wrap,span,catalog,apply,frame,direction,discrete,parseWeights,expand,sampleRows};
})();
