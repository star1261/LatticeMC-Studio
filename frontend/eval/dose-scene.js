'use strict';
// The renderer sees a read-only float field with z contiguous. Only display
// rays are interpolated. A picked point is reported back in physical LPS mm.
(()=>{
const M=window.LmcEvalModel;
const clamp=(x,a,b)=>Math.min(b,Math.max(a,x));
const add=(v,w)=>v.map((x,i)=>x+w[i]);
const sub=(v,w)=>v.map((x,i)=>x-w[i]);
const mul=(v,k)=>v.map(x=>x*k);
const dot=(v,w)=>v[0]*w[0]+v[1]*w[1]+v[2]*w[2];
const cross=(v,w)=>[v[1]*w[2]-v[2]*w[1],v[2]*w[0]-v[0]*w[2],v[0]*w[1]-v[1]*w[0]];
const unit=i=>[0,1,2].map(j=>+(j===i));
function surface(c,maxDpr=2){
 // Pointer events and the CSS grid use fractional CSS pixels at common zoom factors.
 const {width:w,height:h}=c.getBoundingClientRect(),r=Math.min(devicePixelRatio||1,maxDpr);
 const width=Math.max(1,Math.round(w*r)),height=Math.max(1,Math.round(h*r));
 if(c.width!==width||c.height!==height){c.width=width;c.height=height}
 const g=c.getContext('2d');
 g.setTransform(width/Math.max(1,w),0,0,height/Math.max(1,h),0,0);
 g.clearRect(0,0,w,h);return {g,w,h}
}

const TORAD=Math.PI/180;
const span=(lo,hi)=>lo.map((x,i)=>hi[i]-x);
function fit(data,st,full){
 const f=data.field(st.source);
 let lo=f.edges.map(e=>e[0]),hi=f.edges.map(e=>e.at(-1));
 const points=M.doseStudy(data,st).record.config.points;
 if(!full&&points.length){
   lo=[0,1,2].map(a=>points.reduce((x,p)=>Math.min(x,p[a]),Infinity)-18);
   hi=[0,1,2].map(a=>points.reduce((x,p)=>Math.max(x,p[a]),-Infinity)+18);
 }
 return {focus:mul(add(lo,hi),.5),radius:Math.max(1,Math.hypot(...span(lo,hi))*(full?1:.79)),zoom:1};
}
function range(st){
 const diff=st.source==='delta', rse=st.source==='rse';
 const max=rse?st.rseMax:st.ref*(diff?st.diffMax:st.upper)/100;
 const cut=rse?0:diff?st.diffCut/st.diffMax:st.cut/st.upper;
 const iso=st.levels.filter(l=>l.on&&l.pct>=st.cut&&(!st.hideUpper||l.pct<=st.upper))
                  .map(l=>({v:l.pct/st.upper,c:M.packed(l.color),a:st.opaque?1:l.alpha})).reverse();
 return {diff,rse,levelMax:max,cut,iso,limit:!diff&&!rse&&st.hideUpper,mode:st.mode==='iso'&&!diff&&!rse?1:st.mode==='mip'?2:0};
}
function frame(cam,data,st,w,h){
 const field=data.field(st.source),a=cam.theta,e=cam.elev;
 const right=[Math.cos(a),Math.sin(a),0];
 const dir=[-Math.sin(a)*Math.cos(e),Math.cos(a)*Math.cos(e),-Math.sin(e)],up=cross(right,dir);
 const px=Math.max(.01,Math.min(w,h)*cam.zoom/cam.radius),scale=[w/px,h/px];
 const project=p=>[w/2+dot(sub(p,cam.focus),right)*px,h/2-dot(sub(p,cam.focus),up)*px];
 const min=field.edges.map(e=>e[0]),max=field.edges.map(e=>e.at(-1));
 let normal=unit(st.axis);
 if(st.clip==='oblique')normal=[Math.cos(st.az*TORAD)*Math.cos(st.el*TORAD),Math.sin(st.az*TORAD)*Math.cos(st.el*TORAD),Math.sin(st.el*TORAD)];
 normal=mul(normal,st.side);
 const anchor=add(st.p,mul(normal,st.clip==='oblique'?st.offset*st.side:0));
 return {field,px,w,h,right,up,dir,focus:cam.focus,scale,min,max,project,normal,anchor,
   plane:dot(anchor,normal),clip:st.clip!=='none',...range(st)};
}
function intersect(f,org,dir){
 let lo=-Infinity,hi=Infinity;
 for(let i=0;i<3;i++){
   if(Math.abs(dir[i])<1e-10){if(org[i]<f.min[i]||org[i]>f.max[i])return null;continue}
   const a=(f.min[i]-org[i])/dir[i],b=(f.max[i]-org[i])/dir[i];
   lo=Math.max(lo,Math.min(a,b));hi=Math.min(hi,Math.max(a,b));
 }
 if(f.clip){
   const rate=dot(dir,f.normal),d=f.plane-dot(org,f.normal);
   if(Math.abs(rate)<1e-10){if(d>0)return null}
   else if(rate>0)lo=Math.max(lo,d/rate);else hi=Math.min(hi,d/rate);
 }
 return hi>lo?[lo,hi]:null;
}
function pick(f,x,y){
 const org=add(f.focus,add(mul(f.right,(x-f.w/2)/f.px),mul(f.up,(f.h/2-y)/f.px)));
 const ab=intersect(f,org,f.dir);if(!ab)return null;
 const dt=Math.max((ab[1]-ab[0])/8192,Math.min(...f.field.spacing_mm)*.25);
 let best=-1,q=null;
 for(let t=ab[0]+Math.min(dt/2,(ab[1]-ab[0])/2);t<=ab[1];t+=dt){
   const p=add(org,mul(f.dir,t)),v=Math.abs(M.sampleField(f.field,p,!f.rse))/f.levelMax;
   if(!Number.isFinite(v)||(!f.rse&&v<=0)||v<f.cut||(f.limit&&v>1))continue;
   if(f.mode===1){if(f.iso.length&&v>=f.iso[0].v)return p}
   else if(v>best){best=v;q=p}
 }
 return q;
}
function palette(s,f){
 const t=new Uint8Array(1024*4);
 for(let i=0;i<1024;i++){
   const v=M.baseColor((f.diff?2*i/1023-1:i/1023)*f.levelMax,s);
   t[4*i]=v>>16;t[4*i+1]=v>>8;t[4*i+2]=v;t[4*i+3]=255;
 }
 return t;
}
const vertSource=`#version 300 es
out vec2 v;
void main(){
 v=vec2((gl_VertexID<<1)&2,gl_VertexID&2)*2.0-1.0;
 gl_Position=vec4(v,0,1);
}`;
const fragSource=`#version 300 es
precision highp float;
precision highp sampler3D;
in vec2 v;
out vec4 outCol;
uniform sampler3D dose;
uniform sampler2D palette;

uniform vec3 point0,axisH,axisV,axisRay,boxMin,boxMax,spacing,firstC,lastC,isoColor[8];
uniform vec4 cutting;
uniform vec2 spanMm;
uniform float maxVal,cutoff,interval,density,iso[8],isoAlpha[8];
uniform int mode,nIso,source;
uniform bool clipOn,limitOn,mesh;
vec3 pos3(vec3 p){
  // A crop can shorten the last cell. Correct that final centre spacing
  // before the z-y-x texture coordinate reversal; singletons clamp to 0.
  vec3 n=vec3(textureSize(dose,0).zyx);
  vec3 t=(p-firstC)/spacing,k=max(vec3(0.),n-2.);
  vec3 last=k+(p-(firstC+spacing*k))/max(vec3(1.e-7),lastC-firstC-spacing*k);
  return ((clamp(mix(t,last,greaterThan(t,k)),vec3(0.),n-1.)+.5)/n).zyx;
}
float sampleD(vec3 p){
  if(source==2){
    ivec3 shape=textureSize(dose,0).zyx;
    ivec3 k=clamp(ivec3(floor((p-boxMin)/spacing)),ivec3(0),shape-1);
    return texelFetch(dose,k.zyx,0).r/maxVal;
  }
  vec3 uvw=pos3(p);
  #ifdef MANUAL_LINEAR
  ivec3 size=textureSize(dose,0);
  vec3 ijk=clamp(uvw*vec3(size)-.5,vec3(0),vec3(size)-1.);
  ivec3 lo=ivec3(floor(ijk)),hi=min(lo+1,size-1);
  vec3 f=fract(ijk);
  float a=mix(texelFetch(dose,lo,0).r,texelFetch(dose,ivec3(hi.x,lo.yz),0).r,f.x);
  float b=mix(texelFetch(dose,ivec3(lo.x,hi.y,lo.z),0).r,texelFetch(dose,ivec3(hi.xy,lo.z),0).r,f.x);
  float c=mix(texelFetch(dose,ivec3(lo.xy,hi.z),0).r,texelFetch(dose,ivec3(hi.x,lo.y,hi.z),0).r,f.x);
  float d=mix(texelFetch(dose,ivec3(lo.x,hi.yz),0).r,texelFetch(dose,hi,0).r,f.x);
  return mix(mix(a,b,f.y),mix(c,d,f.y),f.z)/maxVal;
  #else
  return texture(dose,uvw).r/maxVal;
  #endif
}

vec3 rgb(float r){
 float a=clamp(source==1?r*.5+.5:r,0.,1.);
 return texture(palette,vec2((.5+1023.*a)/1024.,.5)).rgb;
}
vec3 normalAt(vec3 p) {
 vec3 x=vec3(spacing.x,0,0),y=vec3(0,spacing.y,0),z=vec3(0,0,spacing.z);
 vec3 nd=vec3(sampleD(p-x)-sampleD(p+x),sampleD(p-y)-sampleD(p+y),sampleD(p-z)-sampleD(p+z))/spacing;
 if(dot(nd,nd)<1.e-14)return -axisRay;
 return normalize(nd);
}
void main(){
 vec3 org=point0+.5*(v.x*spanMm.x*axisH+v.y*spanMm.y*axisV);
 vec3 dir=mix(axisRay,vec3(1.e-7),lessThan(abs(axisRay),vec3(1.e-7)));
 vec3 a=(boxMin-org)/dir,b=(boxMax-org)/dir;
 vec3 mn=min(a,b),mx=max(a,b);
 float t0=max(mn.x,max(mn.y,mn.z)),t1=min(mx.x,min(mx.y,mx.z));

 if(clipOn){
   float k=dot(axisRay,cutting.xyz),q=cutting.w-dot(org,cutting.xyz);
   if(abs(k)<1.e-7){if(q>0.)discard;}
   else if(k>0.)t0=max(t0,q/k);else t1=min(t1,q/k);
 }
 if(t1<=t0)discard;
 vec3 acc=vec3(0.);
 float alpha=0.,peak=0.,best=-1.;
 float dt=max(interval,(t1-t0)/1599.);
 float first=t0+min(.5*dt,.5*(t1-t0));
 int nextLayer=0;
 for(int j=0;j<1600;j++){
   float t=first+dt*float(j);
   if(t>t1)break;
   float r=sampleD(org+t*axisRay);
   if(isnan(r)||isinf(r)||abs(r)<cutoff||(limitOn&&r>1.))continue;
   if(mode==1){
     // Composite one front crossing for each active level, in physical order.
     // Rendering all back-facing walls would obscure deeply nested hot cores.
     if(nextLayer>=nIso)break;
     if(r<iso[nextLayer])continue;
     for(int i=0;i<8;i++){
       if(nextLayer>=nIso||r<iso[nextLayer])break;
       int ix=nextLayer++;
       float low=max(t0,t-dt),high=t;
       for(int k=0;k<5;k++){float x=.5*(low+high);if(sampleD(org+x*axisRay)<iso[ix])low=x;else high=x;}
       vec3 p=org+axisRay*high;
       vec3 n=high-t0<.12*dt?-axisRay:normalAt(p);
       vec3 light=normalize(-.5*axisH+.68*axisV-.92*axisRay);
       float lam=max(dot(n,light),0.);
       float spec=pow(max(0.,dot(n,normalize(light-axisRay))),23.);
       float rim=pow(1.-clamp(-dot(n,axisRay),0.,1.),3.);
       float al=isoAlpha[ix];
       if(mesh){
         vec3 q=abs(fract(p/5.+.5)-.5)+step(vec3(.93),abs(n));
         al*=1.-smoothstep(.025,.075,min(q.x,min(q.y,q.z)));
       }
       vec3 c=isoColor[ix]*(.43+.61*lam)+vec3(.22*spec+.18*rim);
       acc+=c*al*(1.-alpha);alpha+=(1.-alpha)*al;
     }
     if(alpha>.993||nextLayer>=nIso)break;
     continue;
   }
   if(r==0.&&source!=2)continue;
   if(mode==2){if(abs(r)>best){best=abs(r);peak=r;}continue;}
   float a=min(abs(r),1.);
   float extinction=(.005*a+.36*a*a*a+.014*a*a+(source==2? .005 :0.))*density;
   float opacity=1.-exp(-dt*extinction);
   acc+=rgb(r)*opacity*(1.-alpha);
   alpha+=(1.-alpha)*opacity;
   if(alpha>.994)break;
 }
 if(mode==2)outCol=best>=0.?vec4(rgb(peak),1.):vec4(0.);
 else outCol=alpha>0.?vec4(acc/alpha,alpha):vec4(0.);
}`;
class GpuVolume{
 constructor(c){
   const gl=c.getContext('webgl2',{alpha:true,antialias:false,depth:false,premultipliedAlpha:false,preserveDrawingBuffer:true});
   if(!gl)throw Error('3D texture unavailable');
   const linear=!!gl.getExtension('OES_texture_float_linear');
   const compile=(t,s)=>{
     const sh=gl.createShader(t);gl.shaderSource(sh,s);gl.compileShader(sh);
     if(!gl.getShaderParameter(sh,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(sh));
     return sh
   };
   const p=gl.createProgram();
   gl.attachShader(p,compile(gl.VERTEX_SHADER,vertSource));
   gl.attachShader(p,compile(gl.FRAGMENT_SHADER,linear?fragSource:fragSource.replace('precision highp float;', '#define MANUAL_LINEAR\nprecision highp float;')));
   gl.linkProgram(p);
   if(!gl.getProgramParameter(p,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(p));
   gl.useProgram(p);
   this.textures=[];
   const bind=(id,type,key,filter)=>{
     gl.activeTexture(gl.TEXTURE0+id);const tex=gl.createTexture();this.textures.push(tex);gl.bindTexture(type,tex);
     gl.texParameteri(type,gl.TEXTURE_MAG_FILTER,filter);gl.texParameteri(type,gl.TEXTURE_MIN_FILTER,filter);
     gl.texParameteri(type,gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE);gl.texParameteri(type,gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE);
     if(type===gl.TEXTURE_3D)gl.texParameteri(type,gl.TEXTURE_WRAP_R,gl.CLAMP_TO_EDGE);
     gl.uniform1i(gl.getUniformLocation(p,key),id)
   };
   bind(0,gl.TEXTURE_3D,'dose',linear?gl.LINEAR:gl.NEAREST);
   bind(1,gl.TEXTURE_2D,'palette',gl.LINEAR);
   const ext=gl.getExtension('WEBGL_debug_renderer_info');
   const label=ext?gl.getParameter(ext.UNMASKED_RENDERER_WEBGL):'';
   this.slow=/software|swiftshader|llvmpipe|warp\b|basic render/i.test(label);
   this.c=c;this.gl=gl;this.p=p;
   this.label='WebGL 2 · FP32';
 }
 close(){
   const {gl,p}=this;
   for(const tx of this.textures)gl.deleteTexture(tx);
   for(const sh of gl.getAttachedShaders(p)||[])gl.deleteShader(sh);
   gl.deleteProgram(p);this.last=null;
 }
 draw(f,st,quick){
   const {gl,p,c}=this,pixLimit=this.slow?(quick?128:395):(quick?500:1450);
   const scale=Math.min(devicePixelRatio||1,pixLimit/Math.max(c.clientWidth,c.clientHeight,1));
   const w=Math.max(1,Math.round(c.clientWidth*scale)),h=Math.max(1,Math.round(c.clientHeight*scale));
   if(c.width!==w||c.height!==h){c.width=w;c.height=h}
   gl.viewport(0,0,w,h);gl.clearColor(0,0,0,0);gl.clear(gl.COLOR_BUFFER_BIT);
   const d=f.field;
   if(d!==this.last){
     if(Math.max(...d.shape)>gl.getParameter(gl.MAX_3D_TEXTURE_SIZE))throw Error('视图超过三维纹理尺寸。');
     gl.activeTexture(gl.TEXTURE0);
     // Neither quantise nor transpose the source. Replace the single texture
     // when switching studies, including on GPU-limited workstations.
     gl.texImage3D(gl.TEXTURE_3D,0,gl.R32F,d.shape[2],d.shape[1],d.shape[0],0,gl.RED,gl.FLOAT,d.values);
     this.last=d;
   }
   gl.activeTexture(gl.TEXTURE1);
   gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA8,1024,1,0,gl.RGBA,gl.UNSIGNED_BYTE,palette(st,f));
   const loc=n=>gl.getUniformLocation(p,n);
   const vectors={axisH:f.right,axisV:f.up,axisRay:f.dir,boxMin:f.min,boxMax:f.max,point0:f.focus,
                   spacing:d.spacing_mm,firstC:d.axes.map(v=>v[0]),lastC:d.axes.map(v=>v.at(-1))};
   for(const [k,v] of Object.entries(vectors))gl.uniform3fv(loc(k),v);
   gl.uniform2fv(loc('spanMm'),f.scale);
   gl.uniform4fv(loc('cutting'),[...f.normal,f.plane]);
   if(f.iso.length){
     gl.uniform1fv(loc('iso[0]'),f.iso.map(l=>l.v));
     gl.uniform1fv(loc('isoAlpha[0]'),f.iso.map(l=>l.a));
     gl.uniform3fv(loc('isoColor[0]'),f.iso.flatMap(l=>[l.c>>16,l.c>>8&255,l.c&255].map(x=>x/255)));
   }
   for(const [k,v] of Object.entries({mode:f.mode,source:f.rse?2:f.diff?1:0,nIso:f.iso.length,
           mesh:st.mesh,clipOn:f.clip,limitOn:f.limit}))gl.uniform1i(loc(k),+v);
   const step=clamp(Math.min(...d.spacing_mm)*.64,.12,1.15);
   const interval=quick?Math.max(1.6,step*2.3):this.slow?Math.max(1.22,step):step;
   for(const [k,v] of Object.entries({maxVal:f.levelMax,cutoff:f.cut,density:st.density,interval}))gl.uniform1f(loc(k),v);
   gl.drawArrays(gl.TRIANGLES,0,3);
   if(gl.getError()!==gl.NO_ERROR||gl.isContextLost())throw Error('三维绘制失败。');
 }
}

// Software fallback. Reduce only image sampling, never replace the field used
// by the probe, DVH and profile. Missing RSE voxels stay transparent.
function coordinate(p,n,x0,last,d){
 if(n===1)return 0;
 const a=(p-x0)/d;
 return a>n-2?Math.min(n-1,n-2+(p-x0-d*(n-2))/(last-x0-d*(n-2))):Math.max(0,a);
}
function sampler(d,rse){
 const [nx,ny,nz]=d.shape,[sx,sy,sz]=d.spacing_mm,a=ny*nz,b=nz,V=d.values;
 if(rse){
   const [u,v,w]=d.edges.map(e=>e[0]);
   return (x,y,z)=>V[a*clamp(Math.floor((x-u)/sx),0,nx-1)+b*clamp(Math.floor((y-v)/sy),0,ny-1)+clamp(Math.floor((z-w)/sz),0,nz-1)];
 }
 const [x0,y0,z0]=d.axes.map(c=>c[0]),[x1,y1,z1]=d.axes.map(c=>c.at(-1));
 return (px,py,pz)=>{
   const x=coordinate(px,nx,x0,x1,sx),y=coordinate(py,ny,y0,y1,sy),z=coordinate(pz,nz,z0,z1,sz);
   const i=x|0,j=y|0,k=z|0,o=a*i+b*j+k;
   const A=i===nx-1?0:a,B=j===ny-1?0:b,C=k===nz-1?0:1,u=x-i,v=y-j,w=z-k;
   const p=(1-w)*V[o]+w*V[o+C],q=(1-w)*V[o+B]+w*V[o+B+C];
   const r=(1-w)*V[o+A]+w*V[o+A+C],s=(1-w)*V[o+A+B]+w*V[o+A+B+C];
   return (1-u)*((1-v)*p+v*q)+u*((1-v)*r+v*s);
 };
}
class CpuVolume{
 constructor(c){this.c=c;this.label='软件绘制 · 浮点'}
 close(){}
 draw(f,st,quick){
   const c=this.c,maxEdge=quick?110:340,d=Math.min(1,maxEdge/Math.max(1,c.clientWidth,c.clientHeight));
   const w=c.width=Math.max(1,Math.round(c.clientWidth*d)),h=c.height=Math.max(1,Math.round(c.clientHeight*d));
   const g=c.getContext('2d'),im=g.createImageData(w,h),target=im.data;
   const sample=sampler(f.field,f.rse),[dx,dy,dz]=f.dir,inv=1/f.levelMax;
   const step=(quick?3.1:1.15)*clamp(Math.min(...f.field.spacing_mm),.5,1.3);
   const table=palette(st,f),op=Float32Array.from({length:1024},(_,i)=>{
     const t=i/1023;
     return 1-Math.exp(-step*st.density*(.005*t+.36*t*t*t+.014*t*t+(f.rse? .005 :0)));
   });
   const top=new Float32Array(w*h);top.fill(-1e6);
   for(let y=0;y<h;y++)for(let x=0;x<w;x++){
     const org=add(f.focus,add(mul(f.right,((x+.5)/w-.5)*f.scale[0]),mul(f.up,(.5-(y+.5)/h)*f.scale[1])));
     const hits=intersect(f,org,f.dir);if(!hits)continue;
     const [o,p,q]=org,[t0,t1]=hits;
     let red=0,green=0,blue=0,a=0,best=-1,peak=0,next=0;
     for(let t=t0+Math.min(.5*step,(t1-t0)*.5);t<=t1;t+=step){
       const i=o+t*dx,j=p+t*dy,k=q+t*dz,v=sample(i,j,k)*inv,s=Math.abs(v);
       if(!Number.isFinite(s)||s<f.cut||(f.limit&&s>1)||(s===0&&!f.rse))continue;
       if(f.mode===1){
         while(next<f.iso.length&&s>=f.iso[next].v){
           const l=f.iso[next++];
           if(st.mesh&&[i,j,k].every(x=>Math.abs(x/5-Math.round(x/5))>.06))continue;
           const pos=y*w+x,up=top[pos-w],left=top[pos-1];
           if(top[pos]<-1e5)top[pos]=t;
           const gx=clamp((t-left||0)*w/f.scale[0],-3,3),gy=clamp((t-up||0)*h/f.scale[1],-3,3);
           const light=.4+.65*Math.max(0,(1-.4*gx-.55*gy)/Math.hypot(1,gx,gy)),m=l.a*(1-a);
           red+=light*m*(l.c>>16);green+=light*m*(l.c>>8&255);blue+=light*m*(l.c&255);a+=m;
         }
         if(a>.993||next>=f.iso.length)break;
       }else if(f.mode===2){if(s>best){best=s;peak=v}}
       else{
         const ix=4*Math.round(clamp(f.diff? .5+.5*v:v,0,1)*1023),m=op[Math.round(Math.min(1,s)*1023)]*(1-a);
         red+=m*table[ix];green+=m*table[ix+1];blue+=m*table[ix+2];a+=m;
         if(a>.994)break;
       }
     }
     if(f.mode===2&&best>=0){
       const ix=4*Math.round(clamp(f.diff? .5+.5*peak:peak,0,1)*1023);
       red=table[ix];green=table[ix+1];blue=table[ix+2];a=1;
     }
     if(a>0){const k=4*(y*w+x);target[k]=red/a;target[k+1]=green/a;target[k+2]=blue/a;target[k+3]=255*a}
   }
   g.putImageData(im,0,0);
 }
}

// Intersect the physical plane with the true grid box, including oblique cuts.
function polygon(f,cam){
 const {normal:n,anchor:p}=f;
 const u0=Math.abs(n[0])<.8?unit(0):unit(1),u1=cross(n,u0),u=mul(u1,1/Math.hypot(...u1)),v=cross(n,u);
 const c=add(cam.focus,mul(n,dot(sub(p,cam.focus),n))),m=.44*cam.radius;
 let pts=[[-1,-1],[1,-1],[1,1],[-1,1]].map(([x,y])=>add(c,add(mul(u,x*m),mul(v,y*m))));
 for(let i=0;i<3;i++)for(const side of [1,-1]){
   const a=side>0?f.min[i]:f.max[i],out=[];
   for(let j=0;j<pts.length;j++){
     const s=pts[j],t=pts[(j+1)%pts.length],r=side*(s[i]-a),q=side*(t[i]-a);
     if(r>=0)out.push(s);
     if((r>=0)!==(q>=0))out.push(add(s,mul(sub(t,s),r/(r-q))));
   }
   pts=out;
 }
 return pts;
}
function overlay(c,cam,data,st,f){
 const {g,w,h}=surface(c),targets=[];
 if(w<2||h<2)return targets;
 const inside=p=>p&&(!f.clip||dot(p,f.normal)>=f.plane-1e-6);
 const path=(pts,color,width=1,dash=[],close=false)=>{
   if(pts.length<2)return;
   g.strokeStyle=color;g.lineWidth=width;g.setLineDash(dash);g.beginPath();
   pts.forEach((p,i)=>i?g.lineTo(...f.project(p)):g.moveTo(...f.project(p)));
   if(close)g.closePath();
   g.stroke();g.setLineDash([]);
 };
 function marker(p,r,color,style,detail,label=''){
   if(!inside(p))return;
   const [x,y]=f.project(p);
   if(x+r<0||x-r>w||y+r<0||y-r>h)return;
   g.beginPath();
   if(style==='diamond'){g.moveTo(x,y-r);g.lineTo(x+r,y);g.lineTo(x,y+r);g.lineTo(x-r,y);g.closePath()}
   else g.arc(x,y,r,0,Math.PI*2);
   if(style!=='ring'){g.fillStyle=color;g.fill();g.strokeStyle='#071522bf';g.lineWidth=1;g.stroke()}
   else{g.strokeStyle=color;g.lineWidth=label?1.6:1;g.stroke()}
   if(label){
     g.textAlign='left';g.font='600 11px Segoe UI, Microsoft YaHei, sans-serif';
     g.lineWidth=3;g.strokeStyle='#0c1723';g.strokeText(label,x+r+4,y+3);g.fillStyle=color;g.fillText(label,x+r+4,y+3);
   }
   if(detail)targets.push({x,y,p,...detail});
 }
 if(st.guide||f.clip){
   path(polygon(f,cam),f.clip?'#ffc06bbe':'#bcd3ec8c',1,f.clip?[]:[4,5],true);
 }
 const active=M.doseStudy(data,st),points=active.record.config.points,pairs=active.record.profiles?.pairs||[];
 if(st.ray){
   const {center,direction,radius}=st.ray,ab=intersect(f,center,direction);
   if(ab){
     const [a,b]=ab.map(k=>add(center,mul(direction,k)));
     path([a,b],'#ffe38242',Math.max(2,radius*2*f.px));
     path([a,b],'#ffe18d',1.5,[7,3]);
     const [x,y]=f.project(a),[u,v]=f.project(b),len=Math.hypot(x-u,y-v);
     if(len>12){
       g.save();g.translate((x+u)/2,(y+v)/2);g.rotate(Math.atan2(v-y,u-x));g.fillStyle='#ffe386';
       g.beginPath();g.moveTo(9,0);g.lineTo(-3,4);g.lineTo(-3,-4);g.fill();g.restore();
     }
   }
 }
 if(st.line?.length&&st.line.every(inside))path(st.line,'#fff282',1.65);
 const issues=st.showIssues?window.LmcAnalysis.outliers(active):null;
 for(const ball of active.balls){
   const i=ball.index-1,chosen=i===st.ball,flag=issues?.has(i);
   if(!(st.show3DBalls||chosen||flag))continue;
   marker(points[i],Math.max(2,ball.radius_mm*f.px),flag?'#ff9ede':chosen?'#ffe995':'#bceef8ab','ring',
          {ball:i,pair:-1,showBalls:true},chosen||flag?'#'+(i+1):'');
 }
 pairs.forEach((pair,i)=>{
   const hot=i===st.pair;
   if(!st.showPeaks&&!hot)return;
   const rec=pair.arms[active.arm];
   const pts=['peak_a','valley','peak_b'].map(k=>M.profilePoint(data.geometry,rec?.[k]));
   if(hot&&pts.every(inside))path(pts,'#f2f8ffdc',1.4,[3,2]);
   pts.forEach((p,j)=>{
     if(!p)return;
     marker(p,hot?4.7:2.6,j===1?'#6ee3ff':'#ff7353',j===1?'diamond':'dot',
       {pair:i,ball:-1,showPairs:true,tab:'pairs'},hot?['峰 A','谷','峰 B'][j]:'');
   });
 });
 if(st.guide){
   const [x,y]=f.project(st.p);
   g.beginPath();g.arc(x,y,4.5,0,Math.PI*2);g.strokeStyle='#08121a';g.lineWidth=3;g.stroke();
   g.strokeStyle='#fef3c5';g.lineWidth=1.4;g.stroke();
   g.beginPath();g.moveTo(x-9,y);g.lineTo(x-3,y);g.moveTo(x+3,y);g.lineTo(x+9,y);
   g.moveTo(x,y-9);g.lineTo(x,y-3);g.moveTo(x,y+3);g.lineTo(x,y+9);g.stroke();
 }
 const x=40,y=h-39;
 g.font='bold 11px Segoe UI, sans-serif';g.textAlign='center';g.textBaseline='middle';
 for(let a=0;a<3;a++){
    const a1=f.right[a],a2=-f.up[a];
    if(Math.abs(a1)+Math.abs(a2)<.08)continue;
    g.strokeStyle=g.fillStyle=['#73d9ec','#ffbf7b','#76e3c6'][a];g.lineWidth=1.7;
    g.beginPath();g.moveTo(x,y);g.lineTo(x+19*a1,y+19*a2);g.stroke();
    g.fillText(['L','P','S'][a],x+28*a1,y+28*a2);
 }
 g.fillStyle='#f4f8ff';g.beginPath();g.arc(x,y,2,0,2*Math.PI);g.fill();
 if(w>300){
   const size=[.1,.5,1,2,5,10,20,50,100,200].filter(d=>d*f.px<78).at(-1)||.1;
   const t=size*f.px,u=w-t-17;
   g.lineWidth=1;g.strokeStyle='#adc9d9';g.fillStyle='#c0d8e5';
   g.font='11px Segoe UI, sans-serif';g.fillText(size+' mm',u+t/2,h-24);
   g.beginPath();g.moveTo(u,h-17);g.lineTo(u,h-12);g.lineTo(u+t,h-12);g.lineTo(u+t,h-17);g.stroke();
 }
 return targets;
}
class Scene{
 constructor(root,change,note){
   this.root=root;this.c=root.querySelector('canvas');this.hud=root.querySelector('canvas:last-of-type');
   this.change=change;this.note=note;
   this.events();this.pending=0;this.timer=0;
 }
 fallback(){
   if(this.engine instanceof CpuVolume)return;
   this.release();
   this.engine=new CpuVolume(this.c);
 }
 release(){
   this.engine?.close();
   this.engine=null;
   // A canvas bound to WebGL cannot also supply a 2D context.
   const old=this.c;this.c=old.cloneNode(false);old.replaceWith(this.c);
   this.lastKey=null;
 }
 destroy(){
   this.dead=true;clearTimeout(this.timer);cancelAnimationFrame(this.pending);
   this.abort.abort();this.release();this.data=this.st=null;this.targets=[];
 }
 preset(code){
   if(!this.data)return;
   const angle={oblique:[.53,.3],front:[0,0],side:[Math.PI/2,0],top:[0,-Math.PI/2]}[code];
   if(angle)[this.cam.theta,this.cam.elev]=angle;
   if(['reset','focus','full'].includes(code)){
     Object.assign(this.cam,fit(this.data,this.st,code==='full'));
     if(code==='reset'){this.cam.theta=.53;this.cam.elev=.30}
   }
   if(code==='center')this.cam.focus=this.st.p.slice();
   this.queue(false);
 }
 frame(){
   const {width,height}=this.root.getBoundingClientRect();
   return frame(this.cam,this.data,this.st,width,height);
 }
 draw(data,st,quick=false){
   if(this.dead)return;
   if(this.data!==data){
     if(this.engine)this.engine.last=null;
     this.data=data;this.cam={...fit(data,st,false),theta:.53,elev:.30};this.lastKey=null;
   }
   this.st=st;
   this.queue(quick);
 }
 queue(quick){
   if(this.dead||!this.st||!this.root.clientWidth)return;
   this.fast=quick;
   clearTimeout(this.timer);
   if(quick)this.timer=setTimeout(()=>this.queue(false),175);
   if(this.pending)return;
   this.pending=requestAnimationFrame(()=>{
     this.pending=0;
     if(this.dead||!this.root.clientWidth)return;
     const f=this.frame(),s=this.st;
     if(!this.engine){
       try{
         this.engine=new GpuVolume(this.c);
         this.c.addEventListener('webglcontextlost',e=>{
           e.preventDefault();if(this.dead||e.target!==this.c)return;
           this.fallback();this.queue(false);
         },{signal:this.abort.signal});
       }catch(e){console.warn('3D',e.message);this.fallback()}
     }
     // CT scrolling changes the cursor overlay, not the 3D volume unless clipped.
     const key=JSON.stringify([this.cam,f.w,f.h,s.mode,s.source,s.ref,s.cut,s.upper,s.hideUpper,s.sqrt,
       s.mesh,s.opaque,s.density,s.levels,s.rseMax,s.diffMax,s.diffCut,f.clip?[f.normal,f.plane]:false]);
     if(key!==this.lastKey||(!this.fast&&this.lastFast)){
       try{this.engine.draw(f,s,this.fast)}
       catch(e){console.warn('3D',e.message);this.fallback();this.engine.draw(f,s,this.fast)}
       this.lastKey=key;this.lastFast=this.fast;
     }
     this.targets=overlay(this.hud,this.cam,this.data,s,f);
     this.note(this.engine.label,f.mode===1&&!f.iso.length?'请启用显示范围内的等剂量等级':'',this.lastFast);
   });
 }
 events(){
   const ac=this.abort=new AbortController(),c=this.root;
   const on=(k,fn)=>c.addEventListener(k,fn,{signal:ac.signal});
   let drag;
   on('contextmenu',e=>e.preventDefault());
   on('pointerdown',e=>{
     if(!this.data)return;
     drag={id:e.pointerId,x:e.clientX,y:e.clientY,dist:0,pan:e.button!==0||e.shiftKey};
     c.setPointerCapture(e.pointerId);c.focus({preventScroll:true});
   });
   on('pointermove',e=>{
     if(!drag||drag.id!==e.pointerId)return;
     const dx=e.clientX-drag.x,dy=e.clientY-drag.y;
     drag.x=e.clientX;drag.y=e.clientY;drag.dist+=Math.hypot(dx,dy);
     if(drag.dist<3)return;
     if(drag.pan){
       const f=this.frame();
       this.cam.focus=add(f.focus,add(mul(f.right,-dx/f.px),mul(f.up,dy/f.px)));
     }else{
       this.cam.theta-=dx*.009;
       this.cam.elev=clamp(this.cam.elev+dy*.009,-Math.PI/2,Math.PI/2);
     }
     this.queue(true);
   });
   on('pointerup',e=>{
     if(!drag||drag.id!==e.pointerId)return;
     if(!drag.pan&&drag.dist<3){
       const r=c.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top;
       let q=null,best=7;
       for(const t of this.targets||[]){
         const d=Math.hypot(t.x-x,t.y-y);if(d<=best){best=d;q=t}
       }
       if(q){const {x,y,...rest}=q;this.change(rest)}
       else{
         const p=pick(this.frame(),x,y);
         if(p)this.change({p});
         else this.note(this.engine?.label||'','此方向没有可见剂量');
       }
     }
     drag=null;this.queue(false);
   });
   for(const k of ['pointercancel','lostpointercapture'])on(k,()=>{drag=null;this.queue(false)});
   on('wheel',e=>{
     if(!this.cam)return;
     e.preventDefault();this.cam.zoom=clamp(this.cam.zoom*Math.exp(-clamp(e.deltaY,-180,180)*.00165),.15,12);this.queue(true);
   });
   on('keydown',e=>{
     if(!this.cam)return;
     if(e.key==='Enter'){e.preventDefault();this.change({solo:this.st.solo===3?-1:3});return}
     if(e.key==='0'){this.preset('reset');return}
     const a={ArrowLeft:[-.1,0],ArrowRight:[.1,0],ArrowUp:[0,.1],ArrowDown:[0,-.1]}[e.key];
     if(a){e.preventDefault();this.cam.theta+=a[0];this.cam.elev=clamp(this.cam.elev+a[1],-Math.PI/2,Math.PI/2);this.queue(true)}
   });
   on('dblclick',()=>this.change({solo:this.st.solo===3?-1:3}));
 }
}
window.LmcDoseScene={create:(...args)=>new Scene(...args),frame,pick,intersect,sampler};
})();
