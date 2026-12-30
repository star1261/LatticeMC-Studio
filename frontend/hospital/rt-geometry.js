'use strict';
// Patient-space aperture of one saved control point. Every polygon is cut in
// the actual CT plane. No measured dose, leaf transmission or interpolation
// between control points enters this calculation.
(()=>{
const dot=(p,q)=>p[0]*q[0]+p[1]*q[1]+p[2]*q[2];
const eps=1e-9;
function projectPoint(beam,cp,lps){
  if(!cp?.projection)return null;
  const {normal,u,v}=cp.projection,d=lps.map((x,i)=>x-cp.iso[i]);
  const distance=beam.sad_mm-dot(d,normal);
  if(!(distance>eps))return null;
  const mag=beam.sad_mm/distance;
  return [mag*dot(u,d),mag*dot(v,d)];
}
function contains(aperture,x,y){
  const inBox=([l,r,b,t])=>x>=l-eps&&x<r-eps&&y>=b-eps&&y<t-eps;
  return inBox(aperture.jaws)&&aperture.leaves.every(bank=>bank.boxes.some(inBox));
}
function direction(cp){
  if(!cp?.projection)return '';
  const v=cp.projection.normal;
  const axis=['右左','前后','足头'];
  const order=[0,1,2].sort((a,b)=>Math.abs(v[b])-Math.abs(v[a])).filter(a=>Math.abs(v[a])>1e-6);
  const names=sign=>order.map(a=>axis[a][v[a]*sign>0?1:0]).join('');
  return names(1)+' → '+names(-1);
}
// Signed half-planes in homogeneous beam coordinates. Retain the lower
// boundary only when the entire section coincides with a leaf boundary.
function cut(poly,coeff,open=false){
  if(!poly.length)return poly;
  const [a,b,c]=coeff;
  const at=p=>a*p[0]+b*p[1]+c;
  const inside=v=>open?v>eps:v>=-eps;
  let p=poly.at(-1),u=at(p),prev=inside(u);
  const out=[];
  for(const q of poly){
    const v=at(q),next=inside(v);
    if(prev!==next){
      const t=Math.max(0,Math.min(1,u/(u-v)));
      out.push([p[0]+t*(q[0]-p[0]),p[1]+t*(q[1]-p[1])]);
    }
    if(next)out.push(q);
    p=q;u=v;prev=next;
  }
  return out;
}
function polygons(beam,cp,aperture,g,a,b,c,level,pad=0){
  if(!cp?.projection)return null;
  const {u,v,normal}=cp.projection,sad=beam.sad_mm;
  const origin=g.center_mm.map((x,i)=>x-cp.iso[i]);origin[c]+=level;
  // At (x,y) in this section, divide both affine numerators by
  // 1 - dot(normal,patient-isocentre)/SAD to get the aperture coordinates.
  const denom=[-normal[a]/sad,-normal[b]/sad,1-dot(origin,normal)/sad];
  const coord=d=>[d[a],d[b],dot(origin,d)];
  const X=coord(u),Y=coord(v);
  const W=g.half_mm[a]+pad,H=g.half_mm[b]+pad;
  let base=cut([[-W,-H],[W,-H],[W,H],[-W,H]],denom,true);
  function box(poly,limits){
    if(limits[0]>=limits[1]||limits[2]>=limits[3])return [];
    for(let i=0;i<4&&poly.length;i++){
      const k=limits[i];
      if(!Number.isFinite(k))continue;
      const upper=i%2===1;
      const f=(i<2?X:Y).map((t,j)=>(t-k*denom[j])*(upper?-1:1));
      poly=cut(poly,f,upper);
    }
    return poly.length>=3?poly:[];
  }
  base=box(base,aperture.jaws);
  if(!base.length)return [];
  if(!aperture.leaves.length)return [[base]];
  // Intersect the two banks as clips rather than forming all leaf-pair
  // products. One list is a union of disjoint rectangles within that device.
  const groups=aperture.leaves.map(dev=>dev.boxes.map(limits=>box(base,limits)).filter(poly=>poly.length));
  return groups.every(row=>row.length)?groups:[];
}
function draw(ctx,beam,cp,aperture,g,a,b,c,level,project){
  const units=project([0,0,0]),e=[0,0,0];e[a]=1;
  const scale=Math.abs(project(e)[0]-units[0]);
  if(!(scale>0))return;
  const groups=polygons(beam,cp,aperture,g,a,b,c,level,3/scale);
  if(!groups?.length)return;
  const xy=(x,y)=>{
    const q=[0,0,0];q[a]=x;q[b]=y;q[c]=level;
    return project(q);
  };
  const paths=groups.map(row=>{
    const path=new Path2D();
    for(const poly of row){
      path.moveTo(...xy(...poly[0]));
      for(let i=1;i<poly.length;i++)path.lineTo(...xy(...poly[i]));
      path.closePath();
    }
    return path;
  });
  const [x,y]=xy(-g.half_mm[a],-g.half_mm[b]),[w,h]=xy(g.half_mm[a],g.half_mm[b]);
  const limit=new Path2D();limit.rect(x,y,w-x,h-y);
  ctx.save();ctx.clip(limit);
  ctx.save();
  for(const path of paths)ctx.clip(path);
  ctx.fillStyle='rgba(82,231,254,.18)';ctx.fill(limit);
  ctx.restore();
  // Stroke the outside of the union only. Internal leaf divisions must not
  // appear as gaps in an open field on CT.
  for(const path of paths){
    ctx.save();
    for(const other of paths)if(other!==path)ctx.clip(other);
    const outside=new Path2D(limit);outside.addPath(path);
    ctx.clip(outside,'evenodd');
    ctx.strokeStyle='#68e6ff';ctx.lineWidth=2.9;ctx.lineJoin='round';ctx.stroke(path);
    ctx.restore();
  }
  ctx.restore();
}
window.HospitalGeometry={contains,direction,projectPoint,polygons,draw};
})();
