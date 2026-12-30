'use strict';
// All user positions are patient LPS mm relative to the CT centre. Geometry
// and dose are independent; only the physical point crosses that boundary.
(()=>{
const clamp=(x,a,b)=>Math.min(b,Math.max(a,x));
const count=a=>a.reduce((s,n)=>s*n,1);
const off=(shape,i,j,k)=>(i*shape[1]+j)*shape[2]+k;
const index=(shape,n)=>[Math.floor(n/(shape[1]*shape[2])),Math.floor(n/shape[2])%shape[1],n%shape[2]];
const at=(f,ijk)=>ijk.map((k,a)=>f.axes[a][k]);
const ctIndex=(g,p)=>p.map((x,i)=>clamp(Math.floor((x+g.half_mm[i])/g.spacing_mm[i]),0,g.shape[i]-1));
const ctPoint=(g,ijk)=>ijk.map((k,i)=>(k+.5)*g.spacing_mm[i]-g.half_mm[i]);
const plus=(a,b)=>a.map((x,i)=>x+b[i]);
const minus=(a,b)=>a.map((x,i)=>x-b[i]);
function gridIndex(f,p){
  if(!f||p.length!==3)return null;
  const out=[];
  for(let a=0;a<3;a++){
    const x=p[a],e=f.edges[a];
    if(!(x>=e[0]&&x<e[e.length-1]))return null;
    let k=clamp(Math.floor((x-e[0])/f.spacing_mm[a]),0,e.length-2);
    if(x<e[k])k--;
    else if(x>=e[k+1])k++;
    out.push(k);
  }
  return out;
}
function sampleField(f,p,linear=false){
  const ijk=gridIndex(f,p);
  if(!ijk)return NaN;
  if(!linear)return f.values[off(f.shape,...ijk)];
  // Clamp to the outermost centres within the physical grid. Never extend
  // coverage beyond the last (possibly narrower) voxel or across invalid RSE.
  const lo=[],hi=[],t=[];
  for(let a=0;a<3;a++){
    const x=f.axes[a],k=ijk[a];
    lo[a]=Math.max(0,k-Number(p[a]<x[k]));hi[a]=Math.min(x.length-1,lo[a]+1);
    t[a]=lo[a]===hi[a]?0:clamp((p[a]-x[lo[a]])/(x[hi[a]]-x[lo[a]]),0,1);
  }
  let v=0;
  for(let m=0;m<8;m++){
    const w=(m&1?t[0]:1-t[0])*(m&2?t[1]:1-t[1])*(m&4?t[2]:1-t[2]);
    if(w>0)v+=w*f.values[off(f.shape,m&1?hi[0]:lo[0],m&2?hi[1]:lo[1],m&4?hi[2]:lo[2])];
  }
  return v;
}
// Continuous maps use original dose / reference; bins use physical percentages
// even when the display curve is sqrt. A true zero and a missing sample differ.
const wash=[[0,32,44,123],[.15,38,85,203],[.29,6,150,235],[.41,15,209,221],
            [.54,12,201,133],[.66,164,230,71],[.76,255,222,64],[.885,255,128,37],[1,253,49,46]];
const diff=[[0,24,92,248],[.3,36,188,231],[.5,224,231,236],[.7,251,166,72],[1,226,30,40]];
const error=[[0,20,173,134],[.25,42,206,194],[.5,254,219,73],[.75,251,130,29],[1,232,54,68]];
function ramp(stops){
  return Int32Array.from({length:4097},(_,k)=>{
    const x=k/4096,i=stops.findIndex((p,i)=>i>0&&x<=p[0]),a=stops[i-1],b=stops[i],f=(x-a[0])/(b[0]-a[0]);
    let rgb=0;
    for(let j=1;j<4;j++)rgb=(rgb<<8)|Math.round(a[j]+f*(b[j]-a[j]));
    return rgb;
  });
}
const lutDose=ramp(wash),lutDiff=ramp(diff),lutRse=ramp(error);
const packed=hex=>parseInt(hex.slice(1),16);
const hex=v=>'#'+v.toString(16).padStart(6,'0');
function baseColor(value,s){
  if(!Number.isFinite(value))return -1;
  if(s.source==='delta')return lutDiff[Math.round(2048+2048*clamp(value*100/(s.ref*s.diffMax),-1,1))];
  if(s.source==='rse')return lutRse[Math.round(4096*clamp(value/s.rseMax,0,1))];
  const r=clamp(value/s.ref*100/s.upper,0,1);
  return lutDose[Math.round(4096*(s.sqrt?Math.sqrt(r):r))];
}
function color(value,s){
  if(!Number.isFinite(value))return -1;
  if(s.source==='rse')return baseColor(value,s);
  if(s.source==='delta')return value===0||Math.abs(value)*100<s.diffCut*s.ref?-1:baseColor(value,s);
  const q=value*100/s.ref;
  if(s.style==='lines'||q<s.cut||(s.hideUpper&&q>s.upper))return -1;
  if(s.style==='hotcold')return q>=s.hot?0xff412d:q<=s.cold?0x1888ff:-1;
  if(value<=0)return -1;
  if(s.style==='fill'||s.style==='bands'){
    // Each toggle controls a discrete interval. The hottest interval is on
    // by default to avoid omitting the peak when switching into fill mode.
    for(const l of s.levels){
      if(s.style==='bands'){
        if(l.on&&Math.abs(q-l.pct)<=s.bandWidth/2)return packed(l.color);
      }else if(q>=l.pct)return l.on?packed(l.color):-1;
    }
    return -1;
  }
  return baseColor(value,s);
}
function levels(){
  return [[100,'#b31d4a',1,true],[95,'#ff4137',.90,true],[80,'#ff8524',.80,true],
          [60,'#ffdf31',.60,true],[40,'#26d985',.40,true],[20,'#20d9e2',.25,true],
          [10,'#168afa',.15,true],[5,'#4762e6',.10,true]].map(([pct,color,alpha,on])=>({pct,color,alpha,on}));
}
function defaults(){
  return {axis:2,solo:-1,source:'A',roi:0,ct:true,ww:420,wl:45,opacity:.65,smooth:true,style:'wash',
    ref:1,levels:levels(),isolines:false,cut:0,upper:100,hideUpper:false,sqrt:true,
    bandWidth:3,hot:80,cold:10,rseMax:10,diffMax:25,diffCut:0,showBalls:true,showPairs:false,
    showShells:false,line:[],drawing:false,pair:-1,ball:-1,tab:'dvh',large:false,collapsed:false,paint:0,
    ray:null,mode:'cloud',mesh:false,opaque:false,density:1.7,guide:true,clip:'none',side:1,az:35,el:25,offset:0,
    showPeaks:false,showIssues:false,show3DBalls:false,beamOn:false,sector:0,azimuth:50,elevation:50};
}
function init(info,scan){
  const fields={A:info.studies[0],B:info.studies[1]};
  if(scan.length!==count(info.geometry.shape))throw Error('CT 体素数量与几何信息不符。');
  for(const f of info.studies){
    if(f.values.length!==count(f.shape)||f.axes.some((x,a)=>x.length!==f.shape[a]||f.edges[a].length!==x.length+1))
      throw Error('剂量数据与计分网格不符。');
  }
  const cache=new Map();
  function field(source='A'){return fields[source]}
  function sample(p,source='A',linear=false){return sampleField(field(source),p,linear)}
  const chunk=1024*1024;
  function large(){return fields.A.values.length>chunk}
  function finish(steps){
    for(;;){const step=steps.next();if(step.done)return step.value}
  }
  async function sliced(steps,signal){
    for(;;){
      signal.throwIfAborted();
      const step=steps.next();
      if(step.done)return step.value;
      if(globalThis.scheduler?.yield)await globalThis.scheduler.yield();
      else await new Promise(resolve=>setTimeout(resolve,0));
    }
  }
  function invalidate(source){
    cache.delete(source+'/all');cache.delete(source+'/roi');
    delete fields[source];
  }
  function releaseDifference(){
    // A and B can regenerate this field. Keep the more costly loaded RSE.
    if(fields.delta&&fields.delta.values.byteLength>=32*1024*1024)invalidate('delta');
  }
  function attach(source,values){
    const f=fields.A;
    if(!['delta','rse'].includes(source)||values.length!==f.values.length)throw Error('派生网格尺寸错误。');
    invalidate(source);
    fields[source]={shape:f.shape,axes:f.axes,edges:f.edges,spacing_mm:f.spacing_mm,values,source};
  }
  function* differences(){
    if(fields.delta)return fields.delta;
    const a=fields.A,b=fields.B;
    if(!info.same_grid||!b||a.axes.some((v,j)=>v.length!==b.axes[j].length||
        v.some((x,k)=>x!==b.axes[j][k])||a.edges[j].some((x,k)=>x!==b.edges[j][k])))
      throw Error('差图要求两份结果的剂量网格和单位完全一致。');
    const values=new Float32Array(a.values.length);
    for(let start=0;start<values.length;start+=chunk){
      if(start)yield;
      const end=Math.min(start+chunk,values.length);
      for(let i=start;i<end;i++)values[i]=b.values[i]-a.values[i];
    }
    attach('delta',values);
    return fields.delta;
  }
  function* extremes(source,bits=null){
    const f=field(source),g=info.geometry;
    const key=source+(bits?'/roi':'/all'),item=cache.get(key);
    if(item&&item.bits===bits)return item.value;
    // ROI membership is evaluated at the original dose-cell centre. This
    // navigation shortcut is separate from the archived volume-weighted DVH.
    const map=bits&&f.axes.map((a,j)=>Int32Array.from(a,x=>Math.floor((x+g.half_mm[j])/g.spacing_mm[j])));
    let low=Infinity,high=-Infinity,i0=-1,i1=-1,n=0;
    const [nx,ny,nz]=f.shape,[,cy,cz]=g.shape;
    for(let i=0,k=0,limit=chunk;i<nx;i++)for(let j=0;j<ny;j++){
      if(k>=limit){yield;limit=k+chunk}
      const base=bits?(map[0][i]*cy+map[1][j])*cz:0;
      for(let z=0;z<nz;z++,k++){
        if(bits){const b=base+map[2][z];if(!(bits[b>>3]&(1<<(b&7))))continue}
        const v=f.values[k];
        if(!Number.isFinite(v))continue;
        n++;if(v>high){high=v;i1=k}if(v<low){low=v;i0=k}
      }
    }
    const value=n?{low,high,n,min:at(f,index(f.shape,i0)),max:at(f,index(f.shape,i1))}:null;
    if(field(source)===f)cache.set(key,{bits,value});
    return value;
  }
  function lut(s){
    return Int32Array.from({length:1025},(_,i)=>color(s.source==='rse'?i/1024*s.rseMax:
       s.source==='delta'?(i/512-1)*s.ref:i/1024*s.ref,s));
  }
  return {...info,scan,overlays:[],selectedBits:null,field,sample,attach,color,lut,large,releaseDifference,
    difference:()=>finish(differences()),differenceAsync:signal=>sliced(differences(),signal),
    extrema:(source,bits)=>finish(extremes(source,bits)),
    extremaAsync:(source,bits,signal)=>sliced(extremes(source,bits),signal)};
}
function doseStudy(data,s){return data.studies[s.source==='B'?1:0]}
function beamSpec(study){
  const beam=study.record.config.plan?.beam;
  if(!beam)return {mode:'preset',count:24,diameter_mm:10,linked:true};
  return beam;
}
function paths(study){
  const b=beamSpec(study);
  if(b.mode==='sweep')return window.BeamPaths.expand(b).filter(a=>a.w>0).map(a=>({
    ...a,title:'弧 '+(a.i+1)+' · '+a.plane+' '+(+a.start.toFixed(1))+'° → '+(+(a.start+a.span).toFixed(1))+'°'}));
  return window.BeamPaths.discrete(b).filter(a=>a.w>0).map((a,i)=>({
    ...a,title:'方向 '+(i+1)+(a.az==null?'':' · '+(+a.az.toFixed(2))+'°')}));
}
function ray(study,s,rows){
  const cfg=study.record.config,center=cfg.points[s.ball],b=beamSpec(study),row=rows[s.sector];
  if(!s.beamOn||!center||!row)return null;
  const d=cfg.plan?.spheres?.[s.ball]?.beam_mm??(b.linked?
    2*(study.balls.find(x=>x.index===s.ball+1)?.radius_mm??b.diameter_mm/2):b.diameter_mm);
  const az=row.d?row.az:row.start+row.span*s.azimuth/100;
  const el=row.d?null:row.lo+(row.hi-row.lo)*s.elevation/100;
  const direction=row.d||window.BeamPaths.direction(row.basis,az,Math.sin(el*Math.PI/180));
  return {center,direction,radius:d/2,az,el};
}
function profilePoint(g,profile){
  if(!profile?.lps_mm?.every(Number.isFinite))return null;
  return minus(profile.lps_mm,g.center_mm);
}
window.LmcEvalModel={clamp,count,off,index,at,ctIndex,ctPoint,gridIndex,sampleField,plus,minus,
  baseColor,color,packed,hex,levels,defaults,init,doseStudy,paths,ray,profilePoint};
})();
