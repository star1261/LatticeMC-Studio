'use strict';
// Retain stored unsigned samples. Only the display texture is interpolated.
(()=>{
const clamp=(v,a,b)=>Math.min(b,Math.max(a,v));
const knots=[[31,46,144],[24,133,214],[18,195,186],[80,205,94],[247,228,60],[253,126,42],[225,47,39]];
const table=Array.from({length:256},(_,k)=>{
  const t=k/255*(knots.length-1),i=Math.min(Math.floor(t),knots.length-2);
  return knots[i].map((v,j)=>Math.round(v+(knots[i+1][j]-v)*(t-i)));
});
const levels=[.2,.5,.8,.95],lineColors=['#6cc5ff','#85ef86','#ffdf65','#ff7259'];
const mul=(A,x,y,z)=>A.map(a=>a[0]*x+a[1]*y+a[2]*z);
class Dose {
  constructor(info,buffer){
    if(!info)return;
    const [nz,ny,nx]=info.shape;
    this.info=info;
    this.raw=info.dtype==='<u2'?new Uint16Array(buffer):new Uint32Array(buffer);
    if(this.raw.length!==nx*ny*nz||nz!==info.offsets.length||buffer.byteLength!==info.bytes)
      throw Error('医院剂量网格长度不符。');
    this.sign=info.offsets[nz-1]<0?-1:1;
    this.z=info.offsets.map(v=>v*this.sign);
    this.nx=nx;this.ny=ny;this.nz=nz;
    this.stride=nx*ny;
    this.origin=info.origin;
    this.inv=info.inverse;
    this.scale=info.scale;
    this.peak=info.maximum;
    this.unit=info.unit==='GY'?'Gy':'相对值';
    this.planes=[];
    this.step=nz>1?this.z[1]:1;
    this.uniform=this.z.every((v,i)=>Math.abs(v-i*this.step)<1e-8);
  }
  sample(x,y,z){
    const p=this.origin;
    return this.at(...mul(this.inv,x-p[0],y-p[1],z-p[2]));
  }
  at(x,y,z){
    const {nx,ny,nz,stride,raw}=this;
    z*=this.sign;
    if(x< -1e-6||y< -1e-6||z< -1e-6||x>nx-1+1e-6||y>ny-1+1e-6||z>this.z[nz-1]+1e-6)return NaN;
    x=clamp(x,0,nx-1);y=clamp(y,0,ny-1);
    let k;
    if(this.uniform)k=clamp(z/this.step,0,nz-1);
    else{
      let l=0,h=nz-1;
      while(h-l>1){const m=(l+h)>>1;if(this.z[m]>z)h=m;else l=m;}
      k=l+clamp((z-this.z[l])/(this.z[h]-this.z[l]),0,1);
    }
    const i=x|0,j=y|0,f=k|0;
    const a=i+nx*j+stride*f,b=a+(i+1<nx?1:0),dy=j+1<ny?nx:0,dz=f+1<nz?stride:0;
    const u=x-i,v=y-j,w=k-f;
    return this.scale*((1-w)*((1-v)*((1-u)*raw[a]+u*raw[b])+v*((1-u)*raw[a+dy]+u*raw[b+dy]))+
      w*((1-v)*((1-u)*raw[a+dz]+u*raw[b+dz])+v*((1-u)*raw[a+dz+dy]+u*raw[b+dz+dy])));
  }
  plane(g,axis,idx,indices=null,position=null){
    const saved=this.planes[axis];
    if(saved?.index===idx&&saved.indices===indices&&saved.position===position)return saved;
    const [a,b,c]=[[0,1,2],[0,2,1],[1,2,0]][axis];
    const w=indices?indices[a].length:g.shape[a],h=indices?indices[b].length:g.shape[b];
    const p=g.first_center_mm.map((v,j)=>v-this.origin[j]);
    if(position===null)p[c]+=g.spacing_mm[c]*idx;
    else p[c]=position-this.origin[c];
    const start=mul(this.inv,...p),du=this.inv.map(r=>r[a]*g.spacing_mm[a]),dv=this.inv.map(r=>r[b]*g.spacing_mm[b]);
    const values=new Float32Array(w*h);
    for(let j=0,t=0;j<h;j++){
      const v=indices?indices[b][j]:j;
      const x=start[0]+v*dv[0],y=start[1]+v*dv[1],z=start[2]+v*dv[2];
      for(let i=0;i<w;i++){
        const u=indices?indices[a][i]:i;
        values[t++]=this.at(x+u*du[0],y+u*du[1],z+u*du[2]);
      }
    }
    return this.planes[axis]={values,w,h,index:idx,indices,position};
  }
  blend(data,g,axis,index,alpha,threshold){
    if(!this.peak||!alpha)return;
    const {values}=this.plane(g,axis,index),low=threshold*.01*this.peak;
    for(let k=0;k<values.length;k++){
      const x=values[k];
      if(!(x>=low&&x>0))continue;
      const rgb=table[clamp(Math.round(255*x/this.peak),0,255)];
      for(let i=0;i<3;i++)data[k*4+i]=data[k*4+i]*(1-alpha)+rgb[i]*alpha;
    }
  }
  lines(ctx,g,axis,index,width,height,scale){
    if(!this.peak)return;
    const p=this.plane(g,axis,index);
    if(!p.paths){
      const x=Array.from({length:p.w},(_,i)=>(i+.5)*width/p.w);
      const y=Array.from({length:p.h},(_,i)=>(i+.5)*height/p.h);
      p.paths=levels.map(v=>{
        const line=new Path2D();
        doseIsoline(p.values,x,y,this.peak*v,line);
        return line;
      });
    }
    ctx.save();
    ctx.lineWidth=1.2/scale;
    p.paths.forEach((line,i)=>{ctx.strokeStyle=lineColors[i];ctx.stroke(line);});
    ctx.restore();
  }
}
// Research scores are cell averages on a separate grid. Use exactly the
// containing cell as the archive viewer does, including clipped last cells.
class Study extends Dose{
  constructor(info,buffer){
    super();
    this.raw=new Float32Array(buffer);
    if(this.raw.length!==info.shape.reduce((a,b)=>a*b,1)||buffer.byteLength!==info.bytes)
      throw Error('模拟剂量网格长度不符。');
    this.info=info;
    this.peak=info.maximum;
    this.unit='µGy/10⁶';
    this.planes=[];
    this.strides=[info.shape[1]*info.shape[2],info.shape[2],1];
  }
  offset(axis,value){
    const e=this.info.edges[axis],q=value-this.info.center[axis];
    if(q<e[0]||q>=e.at(-1))return NaN;
    let l=0,r=e.length-1;
    while(l+1<r){const m=(l+r)>>1;if(q<e[m])r=m;else l=m;}
    return l*this.strides[axis];
  }
  sample(x,y,z){
    return this.raw[this.offset(0,x)+this.offset(1,y)+this.offset(2,z)]??NaN;
  }
  plane(g,axis,idx){
    const saved=this.planes[axis];
    if(saved?.index===idx)return saved;
    const [a,b,c]=[[0,1,2],[0,2,1],[1,2,0]][axis],w=g.shape[a],h=g.shape[b];
    const at=(dim,i)=>this.offset(dim,g.first_center_mm[dim]+g.spacing_mm[dim]*i);
    const base=at(c,idx),x=Float64Array.from({length:w},(_,i)=>at(a,i));
    const values=new Float32Array(w*h);
    for(let j=0,k=0;j<h;j++){
      const off=base+at(b,j);
      for(let i=0;i<w;i++)values[k++]=this.raw[off+x[i]]??NaN;
    }
    return this.planes[axis]={values,w,h,index:idx};
  }
}
// The workbench and self-contained reports use exactly the same colour table.
Dose.display={table,levels,lineColors,gradient:'linear-gradient(90deg,'+knots.map(c=>'rgb('+c.join(',')+')').join(',')+')'};
window.HospitalDose=Dose;
window.ResearchDose=Study;
})();
