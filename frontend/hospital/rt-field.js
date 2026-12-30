'use strict';
// Original DICOM control points. All jaw/leaf coordinates in mm at isocentre.
(()=>{
const rad=Math.PI/180;
const label=(g,x,y,t,color='#c3d9e4')=>{
  g.fillStyle=color;g.fillText(t,x,y);
};
function aperture(b,cp){
  const jaws=[-Infinity,Infinity,-Infinity,Infinity],leaves=[];
  for(const [name,dev] of Object.entries(b.devices)){
    const p=cp.positions[name],x=name.endsWith('X');
    if(!name.startsWith('MLC')){
      jaws[x?0:2]=p[0];jaws[x?1:3]=p[1];continue;
    }
    const boxes=[];
    for(let j=0;j<dev.pairs;j++){
      const a=p[j],z=p[j+dev.pairs],lo=dev.bounds[j],hi=dev.bounds[j+1];
      boxes.push(x?[a,z,lo,hi]:[lo,hi,a,z]);
    }
    leaves.push({boxes,x});
  }
  return {jaws,leaves};
}
function extent(b){
  let span=50;
  for(const frame of b.frames){
    const {jaws,leaves}=aperture(b,frame);
    if(!leaves.length)span=Math.max(span,...jaws.filter(Number.isFinite).map(Math.abs));
    for(const device of leaves)for(const box of device.boxes){
      const v=box.map((q,i)=>i%2?Math.min(q,jaws[i]):Math.max(q,jaws[i]));
      if(v[1]-v[0]>.01&&v[3]-v[2]>.01)span=Math.max(span,...v.map(Math.abs));
    }
  }
  return Math.ceil(span/10)*10+15;
}
function field(g,w,h,beam,cp,span,cross){
  g.save();
  g.fillStyle='#07131e';g.fillRect(0,0,w,h);
  g.textAlign='center';g.textBaseline='middle';g.font='12px Consolas, sans-serif';
  if(!cp){label(g,w/2,h/2,'未载入可回放的射束');g.restore();return;}
  const {jaws,leaves}=aperture(beam,cp);
  const scale=Math.min(w-32,h-36)/(2*span),lines=10;
  if(scale<=0){g.restore();return;}
  g.translate(w/2,h/2);
  g.save();
  g.scale(scale,-scale);
  g.rotate(cp.collimator*rad);
  const r=Math.max(w,h)/scale;
  g.fillStyle='#223949';g.fillRect(-r,-r,2*r,2*r);
  g.lineWidth=.65/scale;
  for(const {boxes,x} of leaves){
    g.strokeStyle='#486171';g.fillStyle='#304958';g.beginPath();
    for(const [l,rgt,bot,top] of boxes){
      if(x){
        g.rect(-r,bot,Math.max(0,r+l),top-bot);
        g.rect(rgt,bot,Math.max(0,r-rgt),top-bot);
      }else{
        g.rect(l,-r,rgt-l,Math.max(0,r+bot));
        g.rect(l,top,rgt-l,Math.max(0,r-top));
      }
    }
    g.fill();g.stroke();
  }
  const [a,b,c,d]=jaws.map((v,i)=>Number.isFinite(v)?v:(i%2?r:-r));
  g.beginPath();g.rect(-r,-r,2*r,2*r);g.rect(a,c,b-a,d-c);
  g.fillStyle='#06101bcb';g.fill('evenodd');
  g.lineWidth=1.3/scale;g.strokeStyle='#f5b963';g.strokeRect(a,c,b-a,d-c);
  g.save();
  g.beginPath();g.rect(a,c,b-a,d-c);g.clip();
  for(const {boxes} of leaves){
    g.beginPath();
    for(const [l,h,lo,hi] of boxes)if(h>l&&hi>lo)g.rect(l,lo,h-l,hi-lo);
    g.clip();
  }
  g.fillStyle='#167d79';g.fillRect(-r,-r,2*r,2*r);g.restore();
  for(const {boxes,x} of leaves){
    g.strokeStyle='#86efdc';g.lineWidth=1.1/scale;g.beginPath();
    for(const [l,h,lo,hi] of boxes){
      if(!(h>l&&hi>lo))continue;
      if(x){g.moveTo(l,lo);g.lineTo(l,hi);g.moveTo(h,lo);g.lineTo(h,hi);}
      else{g.moveTo(l,lo);g.lineTo(h,lo);g.moveTo(l,hi);g.lineTo(h,hi);}
    }
    g.save();const path=new Path2D();path.rect(a,c,b-a,d-c);g.clip(path);g.stroke();g.restore();
  }
  g.beginPath();g.lineWidth=.65/scale;
  for(let i=-Math.floor(r/lines);i<=r/lines;i++){
    g.moveTo(i*lines,-r);g.lineTo(i*lines,r);g.moveTo(-r,i*lines);g.lineTo(r,i*lines);
  }
  g.strokeStyle='#deeff41c';g.stroke();
  g.beginPath();g.setLineDash([5/scale,4/scale]);g.moveTo(-r,0);g.lineTo(r,0);g.moveTo(0,-r);g.lineTo(0,r);
  g.lineWidth=1/scale;g.strokeStyle='#cbe4e7b0';g.stroke();g.setLineDash([]);
  const spot=HospitalGeometry.projectPoint(beam,cp,cross);
  if(spot){
    g.beginPath();g.arc(...spot,4.5/scale,0,2*Math.PI);g.lineWidth=1.8/scale;g.strokeStyle='#fff27c';g.stroke();
  }
  g.restore();
  const radius=Math.min(w,h)/2-19,angle=cp.collimator*rad;
  label(g,radius*Math.cos(angle),-radius*Math.sin(angle),'+X');
  label(g,-radius*Math.sin(angle),-radius*Math.cos(angle),'+Y');
  const bar=[100,50,20,10,5].find(v=>v*scale<=w*.23)||5;
  g.translate(-w/2+13,h/2-17);
  g.fillStyle='#d9ebf3';g.fillRect(0,0,bar*scale,1.4);
  label(g,bar*scale/2,-10,bar+' mm');
  g.restore();
}
// The physical axis intersects the displayed CT slab. Do not project an
// entire off-plane beam onto it or interpret the line as absorbed dose.
function axis(ctx,cp,g,a,b,c,level,project,sad=Infinity){
  if(!cp?.projection)return;
  const iso=cp.iso.map((x,j)=>x-g.center_mm[j]),dir=cp.projection.normal;
  const bound=g.spacing_mm[c]/2;
  let from=-Infinity,to=sad;
  for(let j=0;j<3;j++){
    const d=dir[j],lo=j===c?level-bound:-g.half_mm[j],hi=j===c?level+bound:g.half_mm[j];
    if(Math.abs(d)<1e-10){if(iso[j]<lo||iso[j]>hi)return;continue;}
    const u=(lo-iso[j])/d,v=(hi-iso[j])/d;
    from=Math.max(from,Math.min(u,v));to=Math.min(to,Math.max(u,v));
  }
  if(from>=to)return;
  const loc=t=>project(iso.map((v,j)=>v+dir[j]*t)),p=loc(from),q=loc(to);
  const length=Math.hypot(q[0]-p[0],q[1]-p[1]);
  ctx.save();ctx.lineWidth=1.5;ctx.strokeStyle='#ffd478';ctx.fillStyle='#ffd478';ctx.beginPath();
  if(length<6){
    ctx.arc((p[0]+q[0])/2,(p[1]+q[1])/2,3,0,2*Math.PI);ctx.stroke();
  }else{
    ctx.moveTo(...p);ctx.lineTo(...q);ctx.stroke();
    if(length>42){
      const h=loc(from*.23+to*.77);
      ctx.save();ctx.translate(...h);ctx.rotate(Math.atan2(p[1]-q[1],p[0]-q[0]));
      ctx.beginPath();ctx.moveTo(6,0);ctx.lineTo(-4,4);ctx.lineTo(-4,-4);ctx.closePath();ctx.fill();
      ctx.restore();
    }
  }
  if(from<=0&&to>=0&&iso[c]<level+bound){
    const [x,y]=project(iso);
    ctx.beginPath();ctx.moveTo(x,y-6);ctx.lineTo(x+6,y);ctx.lineTo(x,y+6);ctx.lineTo(x-6,y);
    ctx.closePath();ctx.stroke();
  }
  ctx.restore();
}
async function texture(info){
  const {pixels,size,...meta}=info;
  const bytes=Uint8Array.from(atob(pixels),ch=>ch.charCodeAt(0));
  const z=new Blob([bytes]).stream().pipeThrough(new DecompressionStream('deflate'));
  const values=new Float32Array(await new Response(z).arrayBuffer());
  if(values.length!==size*size)throw Error('开口图尺寸不符。');
  const img=document.createElement('canvas');img.width=img.height=size;
  const g=img.getContext('2d'),data=g.createImageData(size,size);
  for(let j=0;j<size;j++)for(let i=0;i<size;i++){
    const v=values[j*size+i],k=((size-j-1)*size+i)*4;
    data.data[k]=8+228*v*v;data.data[k+1]=22+222*v;data.data[k+2]=32+180*Math.sqrt(v);data.data[k+3]=255;
  }
  g.putImageData(data,0,0);
  return {...meta,size,img};
}
function opening(ctx,w,h,map){
  const side=Math.max(1,Math.min(w-70,h-65)),x=(w-side)/2,y=(h-side)/2;
  ctx.save();ctx.fillStyle='#081620';ctx.fillRect(0,0,w,h);
  ctx.imageSmoothingEnabled=false;ctx.drawImage(map.img,x,y,side,side);
  ctx.strokeStyle='#507183';ctx.lineWidth=1;ctx.strokeRect(x,y,side,side);
  ctx.setLineDash([4,4]);ctx.beginPath();ctx.moveTo(x,h/2);ctx.lineTo(w-x,h/2);
  ctx.moveTo(w/2,y);ctx.lineTo(w/2,h-y);ctx.stroke();
  ctx.fillStyle='#bfd7db';ctx.font='12px Consolas, sans-serif';ctx.textAlign='center';
  ctx.fillText('+Y',w/2,y-6);ctx.fillText('+X',w-x+14,h/2);
  const mm=map.pitch*map.size*.5;
  ctx.fillText('−'+mm+' mm',x,h-y+15);ctx.fillText('+'+mm+' mm',w-x,h-y+15);
  ctx.restore();
}
window.HospitalField={aperture,extent,field,axis,texture,opening};
})();
