'use strict';

// Native CT and scored voxels share a physical frame (mm relative to CT centre).
// In both arrays XYZ is the file order and Z is the contiguous dimension.
(()=>{
const clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
const planeAxes=[[1,2],[0,2],[0,1]];
const directions=[['A','P','S','I'],['R','L','S','I'],['R','L','A','P']];
const stride=shape=>[shape[1]*shape[2],shape[2],1];
const stepIndex=(ct,a,v)=>clamp(Math.floor((v+ct.half_mm[a])/ct.spacing_mm[a]),0,ct.shape[a]-1);
function cell(edges,mm){
  if(!(mm>=edges[0]&&mm<edges[edges.length-1]))return -1;
  let lo=0,hi=edges.length-1;
  while(hi-lo>1){
    const mid=(lo+hi)>>1;
    if(edges[mid]<=mm)lo=mid;
    else hi=mid;
  }
  return lo;
}
function bitmap(w,h){
  const c=document.createElement('canvas');
  c.width=w;c.height=h;
  return c;
}
function plane(array,shape,axis,k){
  const [u,v]=planeAxes[axis],w=shape[u],h=shape[v],s=stride(shape);
  const values=new array.constructor(w*h),dx=s[u];
  for(let row=0,i=0;row<h;row++){
    let offset=k*s[axis]+row*s[v];
    for(let col=0;col<w;col++,offset+=dx)values[i++]=array[offset];
  }
  return {w,h,values};
}
function windowCT(slice,width,level){
  const {w,h,values}=slice;
  const ctx=slice.image.getContext('2d'),pic=ctx.createImageData(w,h),pixels=pic.data;
  for(let i=0,j=0;i<values.length;i++,j+=4){
    if(!Number.isFinite(values[i]))continue;
    pixels[j]=pixels[j+1]=pixels[j+2]=(values[i]-level)*255/width+127.5;
    pixels[j+3]=255;
  }
  ctx.putImageData(pic,0,0);
  slice.width=width;slice.level=level;
}
// A cropped grid may end with partial cells. Group equal-width cells, never
// stretch the full image across an extent smaller than its nominal pitch.
function spans(edges){
  const out=[];
  for(let a=0;a<edges.length-1;){
    const step=edges[a+1]-edges[a];
    let b=a+1;
    while(b<edges.length-1&&Math.abs(edges[b+1]-edges[b]-step)<=step*1e-7)b++;
    out.push({index:a,count:b-a,mm:edges[a],length:edges[b]-edges[a]});
    a=b;
  }
  return out;
}
function tiles(g,slice,image){
  g.imageSmoothingEnabled=false;
  for(const row of slice.rows)for(const col of slice.cols)
    g.drawImage(image,col.index,row.index,col.count,row.count,col.mm,row.mm,col.length,row.length);
}
function dosePlane(field,axis,k){
  const [u,v]=planeAxes[axis],{edges,values,shape}=field;
  const slice=plane(values,shape,axis,k);
  slice.k=k;slice.source=values;
  slice.cols=spans(edges[u]);slice.rows=spans(edges[v]);
  const {w,h}=slice;
  slice.image=bitmap(w,h);
  // Keep unreported values separate from measured zeros and hidden colours.
  if(slice.values.some(value=>!Number.isFinite(value))){
    slice.missing=bitmap(w,h);
    const ctx=slice.missing.getContext('2d'),pic=ctx.createImageData(w,h);
    for(let i=0;i<slice.values.length;i++)
      if(!Number.isFinite(slice.values[i]))pic.data[4*i+3]=255;
    ctx.putImageData(pic,0,0);
  }
  return slice;
}
function colorize(slice,data,state){
  const {w,h,values}=slice,ctx=slice.image.getContext('2d'),pic=ctx.createImageData(w,h);
  const pixels=pic.data;
  for(let i=0,j=0;i<values.length;i++,j+=4){
    if(!Number.isFinite(values[i]))continue;
    const rgb=data.color(values[i],state);
    if(rgb<0)continue;
    pixels[j]=(rgb>>16)&255;pixels[j+1]=(rgb>>8)&255;pixels[j+2]=rgb&255;pixels[j+3]=255;
  }
  ctx.putImageData(pic,0,0);
  slice.paint=state.paint;slice.style=state.style;
}
function isodose(g,slice,field,state,axis,scale){
  if(!['A','B'].includes(state.source)||!(state.ref>0)||!(state.isolines||state.style==='lines'))return;
  const [u,v]=planeAxes[axis],levels=state.levels.filter(l=>
    l.on&&l.pct>0&&l.pct>=state.cut&&(!state.hideUpper||l.pct<=state.upper));
  const key=levels.map(l=>l.pct*state.ref/100).join('/');
  if(key!==slice.lineKey){
    slice.lines=levels.map(level=>{
      const path=new Path2D();
      doseIsoline(slice.values,field.axes[u],field.axes[v],level.pct*state.ref/100,path);
      return path;
    });
    slice.lineKey=key;
  }
  g.lineCap='round';g.lineWidth=1.45/scale;
  slice.lines.forEach((path,j)=>{g.strokeStyle=levels[j].color;g.stroke(path)});
}
// Emit native mask edges, including holes and contours touching image bounds.
// A run of neighbouring collinear edges is a single segment.
function outline(bits,ct,axis,k,smooth){
  const [u,v]=planeAxes[axis],s=stride(ct.shape),base=k*s[axis],path=new Path2D();
  const inside=i=>(bits[i>>3]>>(i&7))&1;
  if(smooth&&typeof reconstructedROI==='function'){
    // Use the same display-only contour interpolation as the original CT board.
    // Translate once from the slice corner to the shared CT centre. The mask
    // used for statistics, dose lookup and Hot/Cold clipping is never changed.
    const w=ct.shape[u],h=ct.shape[v],mask=new Uint8Array(w*h);
    for(let j=0;j<h;j++)for(let i=0,k=base+j*s[v];i<w;i++,k+=s[u])mask[j*w+i]=inside(k);
    const line=reconstructedROI({start:[0,0,0],size:[w,1,h]},mask,1,0,[ct.spacing_mm[u],1,ct.spacing_mm[v]]);
    if(line)path.addPath(line,new DOMMatrix().translate(-ct.half_mm[u],-ct.half_mm[v]));
    return path;
  }
  function pass(x,y,vertical){
    const width=ct.shape[x],height=ct.shape[y],dx=s[x],dy=s[y];
    for(let row=0;row<=height;row++){
      let start=-1,index=base+row*dy;
      for(let i=0;i<=width;i++,index+=dx){
        const edge=i<width&&((row?inside(index-dy):0)!==(row<height?inside(index):0));
        if(edge&&start<0)start=i;
        if(!edge&&start>=0){
          const a=start*ct.spacing_mm[x]-ct.half_mm[x],b=i*ct.spacing_mm[x]-ct.half_mm[x];
          const c=row*ct.spacing_mm[y]-ct.half_mm[y];
          if(vertical){path.moveTo(c,a);path.lineTo(c,b)}
          else{path.moveTo(a,c);path.lineTo(b,c)}
          start=-1;
        }
      }
    }
  }
  pass(u,v,false);pass(v,u,true);
  return path;
}

// Clip Hot/Cold in CT space, even when dose voxels cross an ROI boundary.
function regionPath(bits,ct,axis,k){
  const [u,v]=planeAxes[axis],s=stride(ct.shape),path=new Path2D();
  const du=ct.spacing_mm[u],dv=ct.spacing_mm[v],width=ct.shape[u];
  for(let j=0;j<ct.shape[v];j++){
    let start=-1,index=k*s[axis]+j*s[v];
    for(let i=0;i<=width;i++,index+=s[u]){
      const inside=i<width&&((bits[index>>3]>>(index&7))&1);
      if(inside&&start<0)start=i;
      if(!inside&&start>=0){
        path.rect(start*du-ct.half_mm[u],j*dv-ct.half_mm[v],(i-start)*du,dv);
        start=-1;
      }
    }
  }
  return path;
}

// Clip an oblique centre line to the displayed CT slab. Projecting both
// endpoints of a 3D pair would imply a false in-plane distance.
function slabSegment(a,b,axis,lo,hi){
  const dz=b[axis]-a[axis];
  if(!dz)return a[axis]>=lo&&a[axis]<hi?[a,b]:null;
  const t=(lo-a[axis])/dz,s=(hi-a[axis])/dz;
  const start=Math.max(0,Math.min(t,s)),end=Math.min(1,Math.max(t,s));
  if(!(start<end))return null;
  const at=f=>a.map((x,j)=>x+(b[j]-x)*f);
  return [at(start),at(end)];
}
function circle(g,x,y,r){
  g.beginPath();g.arc(x,y,r,0,2*Math.PI);
}
function label(g,x,y,text,tint='#e8f5fc'){
  g.strokeStyle='#050e19';g.lineWidth=3;g.strokeText(text,x,y);
  g.fillStyle=tint;g.fillText(text,x,y);
}
function guides(g,f){
  const {w,h,scale,axis}=f;
  if(w<65||h<45)return;
  g.save();g.font='600 12px "Segoe UI",sans-serif';g.textAlign='center';g.textBaseline='middle';
  [[11,h/2],[w-11,h/2],[w/2,11],[w/2,h-11]].forEach(([x,y],i)=>label(g,x,y,directions[axis][i]));
  if(w>155&&h>70){
    const limit=Math.min(86,w*.26)/scale,unit=10**Math.floor(Math.log10(limit));
    const mm=Number((unit*(limit>=5*unit?5:limit>=2*unit?2:1)).toPrecision(3));
    const left=12,base=h-10,right=left+mm*scale;
    g.beginPath();g.moveTo(left,base-4);g.lineTo(left,base);g.lineTo(right,base);g.lineTo(right,base-4);
    g.lineWidth=3;g.strokeStyle='#050e19';g.stroke();
    g.lineWidth=1;g.strokeStyle='#dfebf2';g.stroke();
    g.font='11px "Segoe UI",sans-serif';
    label(g,Math.max(30,(left+right)/2),base-12,mm+' mm');
  }
  g.restore();
}
function hatch(g,f,missing){
  // Stroke in CSS pixels so hatching remains legible at any magnification.
  const {w,h}=f;
  g.save();g.setTransform(f.rx,0,0,f.ry,0,0);
  g.strokeStyle=missing?'rgba(255,191,92,.48)':'rgba(155,182,208,.26)';
  g.beginPath();g.lineWidth=1;
  for(let x=-h;x<w;x+=missing?9:12){
    g.moveTo(x,missing?0:h);g.lineTo(x+h,missing?h:0);
  }
  g.stroke();g.restore();
}
function peaks(g,f,data,study,pairs){
  const {axis,u,v,scale,lo,hi}=f;
  const mark=(item,valley)=>{
    const p=window.LmcEvalModel.profilePoint(data.geometry,item);
    if(!p||p[axis]<lo||p[axis]>=hi)return;
    const x=p[u],y=p[v],r=3.5/scale;
    if(valley){
      g.beginPath();g.moveTo(x,y-r);g.lineTo(x+r,y);g.lineTo(x,y+r);g.lineTo(x-r,y);g.lineTo(x,y-r);
    }else circle(g,x,y,2.8/scale);
    g.fillStyle=valley?'#6ee3ff':'#ff7353';g.fill();
    g.strokeStyle='#11171f';g.lineWidth=1/scale;g.stroke();
  };
  for(const pair of pairs){
    const arm=pair.arms?.[study.arm];
    if(!arm)continue;
    mark(arm.peak_a,false);mark(arm.peak_b,false);mark(arm.valley,true);
  }
}
function lattice(g,f,data,study,state){
  const {u,v,axis,scale,lo,hi}=f,record=study.record,points=record.config.points;
  const pairs=record.profiles?.pairs||[];
  const cross=(center,radius,color,width)=>{
    const rr=radius*radius-(state.p[axis]-center[axis])**2;
    if(!(rr>0))return;
    circle(g,center[u],center[v],Math.sqrt(rr));
    g.strokeStyle=color;g.lineWidth=width/scale;g.stroke();
  };
  g.save();
  if(state.showPairs){
    g.lineCap='round';
    for(let j=0;j<pairs.length;j++){
      const pair=pairs[j],a=points[pair.a-1],b=points[pair.b-1];
      if(!a||!b)continue;
      const clipped=slabSegment(a,b,axis,lo,hi);
      if(!clipped)continue;
      const [p,q]=clipped,active=j===state.pair;
      g.beginPath();g.moveTo(p[u],p[v]);g.lineTo(q[u],q[v]);
      g.strokeStyle=active?'#ffea86':'#f3b460dc';g.lineWidth=(active?2.4:1.25)/scale;g.stroke();
    }
  }
  if(state.showShells){
    g.setLineDash([3/scale,3/scale]);
    for(const region of record.locations){
      if(region.role==='site'&&region.kind!=='core'&&region.b==null)
        cross(region.center,region.rmax_mm,'#bbd9f9ae',1);
    }
    g.setLineDash([]);
  }
  const issues=state.showIssues&&(data.outliers?.(study)??window.LmcAnalysis?.outliers(study));
  if(state.showBalls||issues)for(const ball of study.balls){
    const i=ball.index-1,center=points[i],chosen=state.ball===i,issue=issues&&issues.has(i);
    if(!center||(!issue&&!state.showBalls))continue;
    const width=chosen?2.5:issue?2:1.4;
    cross(center,ball.radius_mm,'#17171bcc',width+1.4);
    cross(center,ball.radius_mm,issue?'#ff9ede':chosen?'#ffffff':'#ffbc57',width);
  }
  if(state.showPeaks)peaks(g,f,data,study,pairs);
  g.restore();
}
function beam(g,f,ray,p){
  const {u,v,axis,scale,lo,hi}=f,{center,direction:d,radius:r}=ray;
  const reach=2*Math.hypot(...f.half);
  const a=center.map((x,i)=>x-d[i]*reach),b=center.map((x,i)=>x+d[i]*reach);
  const segment=slabSegment(a,b,axis,lo,hi);
  const dz=p[axis]-center[axis],normal=Math.abs(d[axis]);
  g.save();g.strokeStyle='#82eaff';g.lineWidth=1.5/scale;
  if(segment){
    const [x,y]=segment;
    g.setLineDash([5/scale,3/scale]);g.beginPath();
    g.moveTo(x[u],x[v]);g.lineTo(y[u],y[v]);g.stroke();g.setLineDash([]);
  }
  // Physical cylinder section: an ellipse or a strip parallel to the plane.
  g.translate(center[u],center[v]);g.rotate(Math.atan2(d[v],d[u]));
  g.beginPath();g.lineWidth=1/scale;
  if(normal<1e-8){
    if(Math.abs(dz)<r){
      const halfWidth=Math.sqrt(r*r-dz*dz);
      for(const t of [-halfWidth,halfWidth]){g.moveTo(-reach,t);g.lineTo(reach,t)}
    }
  }else{
    const x=dz/d[axis]*Math.hypot(d[u],d[v]);
    if(Math.abs(x)-r/normal<reach){
      g.ellipse(x,0,r/normal,r,0,0,2*Math.PI);
      g.moveTo(x-3/scale,0);g.lineTo(x+3/scale,0);
      g.moveTo(x,-3/scale);g.lineTo(x,3/scale);
    }
  }
  g.stroke();g.restore();
}
function annotations(g,f,state,preview){
  const {axis,lo,hi,w,h,project}=f,[x,y]=project(state.p);
  g.save();g.setTransform(f.rx,0,0,f.ry,0,0);
  g.setLineDash([5,4]);g.beginPath();
  g.moveTo(x,0);g.lineTo(x,y-6);g.moveTo(x,y+6);g.lineTo(x,h);
  g.moveTo(0,y);g.lineTo(x-6,y);g.moveTo(x+6,y);g.lineTo(w,y);
  g.strokeStyle='#061524a0';g.lineWidth=2.2;g.stroke();
  g.strokeStyle='#c5f0ffc7';g.lineWidth=1;g.stroke();g.setLineDash([]);
  circle(g,x,y,3.2);g.strokeStyle='#06101e';g.lineWidth=2.8;g.stroke();
  g.strokeStyle='#fff';g.lineWidth=1;g.stroke();
  const [a,b]=state.line;
  if(a){
    const end=b||preview,seg=end&&slabSegment(a,end,axis,lo,hi);
    if(seg){
      g.beginPath();g.moveTo(...project(seg[0]));g.lineTo(...project(seg[1]));
      g.strokeStyle='#090f1f';g.lineWidth=3.6;g.stroke();
      g.strokeStyle='#ffec79';g.lineWidth=1.8;g.stroke();
    }
    g.font='600 12px "Segoe UI",sans-serif';g.textAlign='left';g.textBaseline='bottom';
    for(const [name,pt] of [['A',a],['B',b]]){
      if(!pt||pt[axis]<lo||pt[axis]>=hi)continue;
      const [i,j]=project(pt);
      circle(g,i,j,3.8);g.fillStyle='#ffec79';g.fill();
      g.lineWidth=1.2;g.strokeStyle='#111c24';g.stroke();
      label(g,i+6,j-4,name,'#ffec79');
    }
  }
  g.restore();
}

function create(canvas,axis,change){
  const [u,v]=planeAxes[axis],sign=v===2?-1:1;
  const g=canvas.getContext('2d'),listeners=new AbortController();
  let data,state,frame,drag,preview,ctSlice,dose,source,maskLayer,region;
  let camera={x:0,y:0,zoom:1},wheel=0,last=0,ignoreDouble=false,focusStamp=-1;
  const paths=new Map();
  const listen=(event,fn)=>canvas.addEventListener(event,fn,{signal:listeners.signal,passive:false});
  const oldTouch=canvas.style.touchAction,oldCursor=canvas.style.cursor;
  canvas.style.touchAction='none';
  function makeFrame(){
    const w=canvas.clientWidth,h=canvas.clientHeight;
    if(w<8||h<8)return null;
    const dpr=Math.min(window.devicePixelRatio||1,2),cw=Math.round(w*dpr),ch=Math.round(h*dpr);
    if(canvas.width!==cw)canvas.width=cw;
    if(canvas.height!==ch)canvas.height=ch;
    const ct=data.geometry,half=ct.half_mm;
    const dx=2*half[u],dy=2*half[v],base=Math.min((w-6)/dx,(h-6)/dy);
    const focus=state.focus;
    if(focus&&focus.stamp!==focusStamp){
      focusStamp=focus.stamp;
      const scale=Math.min((w-6)/focus.span[u],(h-6)/focus.span[v]);
      const zoom=clamp(scale/base,1,3);
      camera=zoom>1?{x:focus.center[u],y:focus.center[v],zoom,follow:true}:{x:0,y:0,zoom:1};
    }
    const scale=camera.zoom*base;
    if(camera.follow){
      // Keep linked navigation in view at the edge of a focused crop.
      const follow=(a,old,span)=>clamp(old,state.p[a]-.42*span/scale,state.p[a]+.42*span/scale);
      camera.x=follow(u,camera.x,w);camera.y=follow(v,camera.y,h);
    }
    const ox=w/2-camera.x*scale,oy=h/2-camera.y*scale*sign;
    const k=stepIndex(ct,axis,state.p[axis]),lo=k*ct.spacing_mm[axis]-half[axis];
    return {w,h,rx:cw/w,ry:ch/h,u,v,axis,scale,k,lo,hi:lo+ct.spacing_mm[axis],ox,oy,dx,dy,half,
      project:p=>[ox+p[u]*scale,oy+sign*p[v]*scale],
      inverse:(x,y)=>[(x-ox)/scale,sign*(y-oy)/scale]};
  }
  function drawCT(f){
    const {k,dx,dy,half}=f;
    if(!state.ct||!data.scan)return;
    if(ctSlice?.k!==k||ctSlice.scan!==data.scan){
      ctSlice=plane(data.scan,data.geometry.shape,axis,k);
      ctSlice.image=bitmap(ctSlice.w,ctSlice.h);
      ctSlice.k=k;ctSlice.scan=data.scan;
    }
    if(ctSlice.width!==state.ww||ctSlice.level!==state.wl)windowCT(ctSlice,state.ww,state.wl);
    g.save();g.globalCompositeOperation='destination-over';g.imageSmoothingEnabled=true;
    g.drawImage(ctSlice.image,-half[u],-half[v],dx,dy);
    g.restore();
  }
  function layers(f){
    const {dx,dy,half,scale}=f,field=data.field(state.source);
    const k=field?cell(field.edges[axis],state.p[axis]):-1;
    if(k<0)dose=null;
    else if(source!==state.source||dose?.source!==field.values||dose.k!==k){
      dose=dosePlane(field,axis,k);source=state.source;
    }
    // Compose the unreported-value mask on the otherwise empty canvas, then
    // place the CT behind it. No interpolation across an unknown dose cell.
    if(dose?.missing){
      g.save();tiles(g,dose,dose.missing);
      g.globalCompositeOperation='source-in';hatch(g,f,true);g.restore();
    }
    drawCT(f);
    if(!dose){
      hatch(g,f,false);
      return field?'切面未计分':'无可用数据';
    }
    const x=field.edges[u],y=field.edges[v],right=x[x.length-1],top=y[y.length-1];
    if(x[0]>-half[u]+1e-6||y[0]>-half[v]+1e-6||right<half[u]-1e-6||top<half[v]-1e-6){
      g.save();g.beginPath();
      g.rect(-half[u],-half[v],dx,dy);g.rect(x[0],y[0],right-x[0],top-y[0]);g.clip('evenodd');
      hatch(g,f,false);g.restore();
      g.save();g.strokeStyle='#97c9efbf';g.lineWidth=1/scale;g.setLineDash([5/scale,4/scale]);
      g.strokeRect(x[0],y[0],right-x[0],top-y[0]);g.restore();
    }
    const colorDose=state.source==='A'||state.source==='B';
    const hotcold=state.style==='hotcold'&&colorDose;
    if(!hotcold||!data.selectedBits)region=null;
    if(state.opacity>0&&(!hotcold||data.selectedBits)&&(!colorDose||state.style!=='lines')){
      if(dose.paint!==state.paint||dose.style!==state.style)colorize(dose,data,state);
      g.save();
      if(hotcold){
        const bits=data.selectedBits;
        if(region?.bits!==bits||region.k!==f.k)
          region={bits,k:f.k,path:regionPath(bits,data.geometry,axis,f.k)};
        g.clip(region.path);
      }
      g.globalAlpha=state.opacity;tiles(g,dose,dose.image);g.restore();
    }
    isodose(g,dose,field,state,axis,scale);
    const i=cell(x,state.p[u]),j=cell(y,state.p[v]);
    if(i<0||j<0)return '定位点未计分';
    if(!Number.isFinite(dose.values[j*dose.w+i]))
      return state.source==='rse'?'RSE 无可用值':state.source==='delta'?'无有效差值':'剂量未存';
    return '';
  }
  function masks(f){
    const cacheKey=f.k+'/'+state.smooth;
    if(maskLayer!==cacheKey){paths.clear();maskLayer=cacheKey}
    const active=new Set();
    g.save();g.lineCap='square';
    for(const overlay of data.overlays){
      const {bits,index,color}=overlay;
      active.add(bits);
      if(!paths.has(bits))paths.set(bits,outline(bits,data.geometry,axis,f.k,state.smooth));
      const path=paths.get(bits);
      g.strokeStyle='#081224b0';g.lineWidth=(index===state.roi?3.5:2.4)/f.scale;g.stroke(path);
      g.strokeStyle=color;g.lineWidth=(index===state.roi?2:1.25)/f.scale;g.stroke(path);
    }
    g.restore();
    for(const bits of paths.keys())if(!active.has(bits))paths.delete(bits);
  }
  function paint(){
    if(!data||!state||listeners.signal.aborted)return;
    frame=makeFrame();
    if(!frame)return;
    const f=frame;
    g.setTransform(f.rx,0,0,f.ry,0,0);g.clearRect(0,0,f.w,f.h);
    g.save();
    let note;
    try{
      g.translate(f.ox,f.oy);g.scale(f.scale,sign*f.scale);
      g.beginPath();g.rect(-f.half[u],-f.half[v],f.dx,f.dy);g.clip();
      note=layers(f);
      masks(f);
      const study=data.studies[state.source==='B'?1:0];
      if(study)lattice(g,f,data,study,state);
      if(state.ray)beam(g,f,state.ray,state.p);
      annotations(g,f,state,preview);
    }finally{g.restore()}
    guides(g,f);
    if(note&&f.w>=205&&f.h>=75){
      g.save();g.font='12px "Microsoft YaHei UI",sans-serif';g.textBaseline='top';
      label(g,8,7,note,'#f6d5a1');g.restore();
    }
  }
  function draw(next,view){
    if(listeners.signal.aborted)return;
    if(!next||!view){
      data=state=frame=ctSlice=dose=region=drag=preview=null;paths.clear();
      g.setTransform(1,0,0,1,0,0);g.clearRect(0,0,canvas.width,canvas.height);
      return;
    }
    if(next.geometry!==data?.geometry){
      paths.clear();ctSlice=dose=region=drag=preview=null;
      camera={x:0,y:0,zoom:1};focusStamp=-1;
    }
    data=next;state=view;if(!state.focus)focusStamp=-1;
    if(!state.drawing||!state.line.length||preview?.[axis]!==state.p[axis])preview=null;
    canvas.style.cursor=drag?.mode==='pan'?'grabbing':'crosshair';
    paint();
  }
  function reset(){
    camera={x:0,y:0,zoom:1};preview=drag=null;wheel=0;
    paint();
  }

  function xy(e){
    const r=canvas.getBoundingClientRect();
    return [(e.clientX-r.left)*frame.w/r.width,(e.clientY-r.top)*frame.h/r.height];
  }
  function point(pos){
    const [x,y]=frame.inverse(...pos),p=state.p.slice();
    if(x< -frame.half[u]||x>=frame.half[u]||y< -frame.half[v]||y>=frame.half[v])return null;
    p[u]=x;p[v]=y;return p;
  }
  function locate(p){
    if(!p)return;
    if(!state.drawing){change({p,axis});return}
    const first=state.line.length===1?state.line[0]:null;
    if(first&&Math.hypot(...p.map((x,i)=>x-first[i]))<1e-7)return;
    preview=null;
    change({p,axis,line:first?[first,p]:[p],drawing:!first,tab:'line',pair:-1});
  }
  function layer(index){
    const ct=data.geometry,k=clamp(index,0,ct.shape[axis]-1);
    if(k===frame.k)return;
    const p=state.p.slice();
    p[axis]=(k+.5)*ct.spacing_mm[axis]-ct.half_mm[axis];
    preview=null;change({axis,p});
  }
  function move(x,y,zoom){
    const h=frame.half;
    camera={x:clamp(x,-h[u],h[u]),y:clamp(y,-h[v],h[v]),zoom};
    paint();
  }
  function zoomBy(factor,pos){
    const z=clamp(camera.zoom*factor,1,20),ratio=camera.zoom/z;
    const [x,y]=frame.inverse(...pos);
    if(z===1)move(0,0,1);
    else move(x+(camera.x-x)*ratio,y+(camera.y-y)*ratio,z);
  }
  function toggleSolo(){
    change({axis,solo:state.solo===axis?-1:axis});
  }
  listen('wheel',e=>{
    if(!frame||!e.deltaY)return;
    e.preventDefault();
    if(drag)return;
    if(e.ctrlKey||e.metaKey){
      zoomBy(Math.exp(-clamp(e.deltaY*(e.deltaMode?30:1),-160,160)*.0018),xy(e));return;
    }
    if(e.timeStamp>last+180||Math.sign(wheel)!==Math.sign(e.deltaY))wheel=0;
    last=e.timeStamp;
    let step=Math.sign(e.deltaY);
    if(!e.deltaMode&&Math.abs(e.deltaY)<40){
      wheel+=e.deltaY;step=Math.trunc(wheel/28);wheel-=28*step;
      if(!step)return;
    }else wheel=0;
    layer(frame.k-step);
  });
  listen('contextmenu',e=>e.preventDefault());
  listen('dblclick',e=>{
    if(!frame||ignoreDouble||e.button!==0||e.shiftKey)return;
    e.preventDefault();toggleSolo();
  });
  listen('keydown',e=>{
    if(!frame||e.ctrlKey||e.metaKey||e.altKey||drag)return;
    switch(e.key){
      case 'ArrowUp':case 'ArrowRight':layer(frame.k+1);break;
      case 'ArrowDown':case 'ArrowLeft':layer(frame.k-1);break;
      case 'Home':layer(0);break;
      case 'End':layer(data.geometry.shape[axis]-1);break;
      case '=':case '+':zoomBy(1.25,[frame.w/2,frame.h/2]);break;
      case '-':zoomBy(.8,[frame.w/2,frame.h/2]);break;
      case '0':reset();break;
      case 'Enter':if(!e.repeat)toggleSolo();break;
      default:return;
    }
    e.preventDefault();e.stopPropagation();
  });
  listen('pointerdown',e=>{
    if(!frame||drag||e.isPrimary===false||![0,1,2].includes(e.button))return;
    e.preventDefault();canvas.focus({preventScroll:true});
    const mode=e.button===2?'window':e.button===1||e.shiftKey?'pan':'pick';
    ignoreDouble=state.drawing||mode!=='pick';
    drag={mode,id:e.pointerId,start:xy(e),camera,scale:frame.scale,width:state.ww,level:state.wl};
    if(mode==='pan')canvas.style.cursor='grabbing';
    if(e.isTrusted)canvas.setPointerCapture(e.pointerId);
  });
  listen('pointermove',e=>{
    if(!frame)return;
    if(!drag){
      if(state.drawing&&state.line.length===1){preview=point(xy(e));paint()}
      return;
    }
    if(drag.id!==e.pointerId)return;
    const [x,y]=xy(e),dx=x-drag.start[0],dy=y-drag.start[1];
    if(drag.mode==='pick'&&Math.hypot(dx,dy)>4){
      drag.mode='pan';ignoreDouble=true;canvas.style.cursor='grabbing';
    }
    if(drag.mode==='window'){
      const step=Math.max(1,drag.width/240);
      const ww=clamp(Math.round(drag.width+dx*step),1,65536);
      const wl=clamp(Math.round(drag.level-dy*step),-32768,32767);
      if(ww!==state.ww||wl!==state.wl)change({ww,wl,axis});
    }else if(drag.mode==='pan'){
      move(drag.camera.x-dx/drag.scale,drag.camera.y-sign*dy/drag.scale,drag.camera.zoom);
    }
  });
  function stop(e){
    if(!drag||drag.id!==e.pointerId)return;
    const pick=drag.mode==='pick'&&e.type==='pointerup';
    drag=null;canvas.style.cursor='crosshair';
    if(pick&&frame)locate(point(xy(e)));
  }
  for(const event of ['pointerup','pointercancel','lostpointercapture'])listen(event,stop);
  listen('pointerleave',()=>{if(preview&&!drag){preview=null;paint()}});
  function destroy(){
    draw(null,null);listeners.abort();
    canvas.style.touchAction=oldTouch;canvas.style.cursor=oldCursor;
  }
  return {draw,reset,destroy};
}
window.LmcPlanes={create};
})();
