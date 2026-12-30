'use strict';

// CT and target pixels are indexed by the original grid. Editing and all
// projections use mm relative to the CT centre, including subvoxel moves.
(()=>{
const $=id=>document.getElementById(id);
const clamp=(x,l,h)=>Math.max(l,Math.min(h,x));
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const mm=p=>p.map(x=>Number(x.toFixed(3))).join('  ');
const colors=['#4ce1c4','#f8ba60','#9cb6ff','#e89ee9','#b0db73','#65c7ee'];
const tint=i=>colors[i%colors.length];
const planes=[[0,1,2],[0,2,1],[1,2,0]];
const names=['X','Y','Z'];
const directions=[['右','左','前','后'],['右','左','头','足'],['前','后','头','足']];
async function decode(b64,Type){
  const bytes=Uint8Array.from(atob(b64),x=>x.charCodeAt(0));
  const stream=new Blob([bytes]).stream().pipeThrough(new DecompressionStream('deflate'));
  return new Type(await new Response(stream).arrayBuffer());
}
function ring(g,x,y,r,fill,stroke,width=1){
  if(!(r>0))return;
  g.beginPath();g.arc(x,y,r,0,Math.PI*2);
  if(fill){g.fillStyle=fill;g.fill();}
  if(stroke){g.lineWidth=width;g.strokeStyle=stroke;g.stroke();}
}
function paintLabel(g,x,y,text,color='#eaf8ff'){
  g.save();g.font='bold 12px "Microsoft YaHei UI",sans-serif';g.textAlign='center';g.textBaseline='middle';
  g.lineWidth=2;g.strokeStyle='#092132';g.strokeText(text,x,y);g.fillStyle=color;g.fillText(text,x,y);g.restore();
}
// Intersect the actual circular cylinder with the current physical slice.
// An in-plane axis gives a strip. An oblique axis gives an ellipse.
function beamSlice(g,state,project,scale,sign,a,b,c,level,radius,w,h){
  const t=state.trace,ball=state.plan.spheres[state.selected];
  if(!t?.on||!ball)return;
  const beam=state.plan.beam,p=ball.center_mm,d=t.d,k=level-p[c];
  const r=(ball.beam_mm??(beam.linked?radius*2:beam.diameter_mm))/2;
  const [x,y]=project(p),u=Math.hypot(d[a],d[b]),v=Math.abs(d[c]);
  const range=(Math.hypot(w,h)+Math.hypot(x,y))/scale;
  if(Math.abs(k)*u>r+v*range)return;
  g.save();g.translate(x,y);g.rotate(Math.atan2(sign*d[b],d[a]));
  g.beginPath();
  if(v<1e-8){
    const half=Math.sqrt(Math.max(0,r*r-k*k))*scale;
    g.rect(-range*scale,-half,2*range*scale,2*half);
  }else g.ellipse(scale*k*u/d[c],0,scale*r/v,scale*r,0,0,2*Math.PI);
  g.fillStyle='#69e3ff2c';g.fill();
  g.lineWidth=1.1;g.strokeStyle='#7fe5fc';g.stroke();g.restore();
}
function orbit(g,state,project,extent,scale,w,h){
  const t=state.trace,ball=state.plan.spheres[state.selected];
  if(!t||!ball)return;
  // Incoming axes point from the source side (-d) to the chosen ball.
  // Radius is a drawing aid only, unrelated to a machine SAD.
  const center=ball.center_mm,[x,y]=project(center);
  const available=Math.min(x,w-x,y,h-y)-12;
  extent=Math.min(extent,Math.max(55,available)/scale);
  const mark=d=>project(center.map((v,i)=>v-d[i]*extent));
  g.save();
  if(t.list){
    const max=Math.max(...t.list.map(r=>r.w));
    for(const item of t.list){
      const [px,py]=mark(item.d);
      ring(g,px,py,1+1.9*Math.sqrt(item.w/max),'#7bd8ec',null);
    }
  }else{
    const {basis,start,sweep,u,v,profile}=t;
    // Other arcs show the envelope of approach directions. Keep the
    // selected path distinct from the other arcs' mid-elevation traces.
    g.strokeStyle='#93e0ee';g.lineWidth=1;g.globalAlpha=t.others.length>8 ? .22 : .48;
    for(const r of t.others){
      const stops=Math.max(2,Math.ceil(Math.abs(r.span)/5));
      g.beginPath();
      for(let i=0;i<=stops;i++){
        const [x,y]=mark(BeamPaths.direction(r.basis,r.start+r.span*i/stops,(r.low+r.high)*.5));
        if(i)g.lineTo(x,y);else g.moveTo(x,y);
      }
      g.stroke();
    }
    const weights=profile.length?profile:[1],max=Math.max(...weights);
    const path=(e,edge)=>{
      for(const [i,weight] of weights.entries()){
        g.strokeStyle=weight?'#77e6f8':'#9badbc';
        g.globalAlpha=edge ? .54 : .93;g.lineWidth=edge?1:1+2.5*weight/max;
        g.setLineDash(!weight?[2,5]:edge?[4,4]:[]);
        g.beginPath();
        const n=Math.max(2,Math.ceil(Math.abs(sweep)/weights.length/2));
        for(let j=0;j<=n;j++){
          const az=start+sweep*(i+j/n)/weights.length;
          const [px,py]=mark(BeamPaths.direction(basis,az,e));
          if(!j)g.moveTo(px,py);else g.lineTo(px,py);
        }
        g.stroke();
      }
    };
    if(u!==v){path(u,true);path(v,true);}
    path((u+v)*.5,false);
  }
  const [sx,sy]=mark(t.d),color=t.on?'#ffce70':'#afbdc5';
  g.setLineDash([]);g.globalAlpha=1;
  if(t.on){
    g.strokeStyle=color;g.lineWidth=1.7;g.beginPath();g.moveTo(sx,sy);g.lineTo(x,y);g.stroke();
    if(Math.hypot(x-sx,y-sy)>22){
      g.save();g.translate(.7*sx+.3*x,.7*sy+.3*y);g.rotate(Math.atan2(y-sy,x-sx));
      g.fillStyle=color;g.beginPath();g.moveTo(6,0);g.lineTo(-4,-4);g.lineTo(-4,4);g.fill();g.restore();
    }
  }
  ring(g,sx,sy,4,color,'#112735',1.2);g.restore();
}
// Input matches the verified disk format: XYZ, Z fastest, little-endian bits.
// Reformat just a requested plane, with the same order as layout_api.Slices.
class NativePlanes {
  constructor(shape,buffers){
    this.shape=shape;
    this.hu=new Int16Array(buffers[0]);
    this.masks=buffers.slice(1).map(b=>new Uint8Array(b));
    const n=shape[0]*shape[1]*shape[2];
    if(this.hu.length!==n||this.masks.some(m=>m.length!==Math.ceil(n/8)))
      throw new Error('影像网格与本机数据尺寸不匹配。');
    this.recent=planes.map(()=>new Map());
  }
  plane(i,k){
    const cache=this.recent[i];
    if(cache.has(k))return cache.get(k);
    const [a,b,c]=planes[i],w=this.shape[a],h=this.shape[b],stride=[this.shape[1]*this.shape[2],this.shape[2],1];
    const hu=new Int16Array(w*h);
    const first=k*stride[c], step=stride[a], next=stride[b];
    for(let y=0,t=0;y<h;y++){
      let src=first+y*next;
      for(let x=0;x<w;x++,src+=step)hu[t++]=this.hu[src];
    }
    // Extract a structure only when visible. Cached planes keep their bits
    // when the user changes the window or switches in and out of the editor.
    const masks=this.masks.map(()=>null);
    const readMask=j=>{
      if(masks[j])return masks[j];
      const mask=this.masks[j],out=new Uint8Array(Math.ceil(w*h/8));
      for(let y=0,t=0;y<h;y++){
        let src=first+y*next;
        for(let x=0;x<w;x++,src+=step,t++)
          if(mask[src>>3]&(1<<(src&7)))out[t>>3]|=1<<(t&7);
      }
      masks[j]=out;
      return out;
    };
    const plane={hu,masks,readMask};
    if(cache.size>=3)cache.delete(cache.keys().next().value);
    cache.set(k,plane);
    return plane;
  }
}
async function cacheVolume(scene,ui,stopped){
  if(!scene.volume?.length||!window.crypto?.subtle)return null;
  if(scene.volume.length!==1+scene.targets.length+(scene.organs?.length||0))throw new Error('影像数据块数量不符。');
  const buffers=[];
  for(const [i,item] of scene.volume.entries()){
    if(stopped())return null;
    const raw=await ui.volume(i);
    if(stopped())return null;
    if(raw.byteLength!==item.size)throw new Error('影像读取不完整。请重新载入。');
    const digest=new Uint8Array(await crypto.subtle.digest('SHA-256',raw));
    if(Array.from(digest,b=>b.toString(16).padStart(2,'0')).join('')!==item.sha256)
      throw new Error('影像或结构校验失败。请核对病例。');
    buffers.push(raw);
  }
  return new NativePlanes(scene.geometry.shape,buffers);
}
function raster(g,code,axis,owner,smooth,display){
  const [u,v]=planes[axis],w=g.shape[u],h=g.shape[v];
  const img=document.createElement('canvas');
  img.width=w;img.height=h;
  const ctx=img.getContext('2d'),pic=ctx.createImageData(w,h),data=pic.data;
  const rgba=new Uint32Array(data.buffer);
  if(code.hu.length!==w*h)throw new Error('CT 切片尺寸不匹配。');
  for(let i=0;i<w*h;i++){
    const x=clamp(Math.round((code.hu[i]-display.level)*255/display.width+127.5),0,255);
    rgba[i]=0xff000000|x*0x010101;
  }
  display.hospital?.blend(data,g,axis,display.indices()[planes[axis][2]]);
  const order=code.masks.map((_,i)=>i).filter(i=>i!==owner);
  if(owner>=0&&owner<code.masks.length)order.push(owner);
  code.paths=[];
  for(const i of order){
    if(display.hidden.has(i))continue;
    const bits=code.readMask?code.readMask(i):code.masks[i],rgb=tint(i).slice(1).match(/../g).map(t=>parseInt(t,16));
    if(bits.length!==Math.ceil(w*h/8))throw new Error('靶区切片尺寸不匹配。');
    const inside=k=>(bits[k>>3]>>(k&7))&1;
    if(smooth){
      const row=new Uint8Array(w*h);
      for(let k=0;k<row.length;k++)row[k]=inside(k);
      const path=reconstructedROI({start:[0,0,0],size:[w,1,h]},row,1,0,[g.spacing_mm[u],1,g.spacing_mm[v]]);
      if(path)code.paths.push({path,i});
      continue;
    }
    for(let k=0;k<w*h;k++){
      if(!inside(k))continue;
      const boundary=k<w||k>=w*(h-1)||k%w===0||k%w===w-1||
        !inside(k-1)||!inside(k+1)||!inside(k-w)||!inside(k+w);
      const alpha=boundary?(i===owner?1:.74):(i===owner?.22:.09);
      for(let c=0;c<3;c++)data[4*k+c]=Math.round(data[4*k+c]*(1-alpha)+rgb[c]*alpha);
    }
  }
  ctx.putImageData(pic,0,0);
  return img;
}

class Views{
  constructor(scene,ui){
    this.ui=ui;this.scene=scene;this.g=scene.geometry;
    this.cross=[0,0,0];this.focus=[0,0,0];this.zoom=1;this.pitch=.27;this.yaw=.68;
    this.cache=[];this.key='';this.serial=0;this.tool='pick';this.disposed=false;
    this.surface=[];this.rendered=[];
    this.regions=scene.targets.concat(scene.organs||[]);
    this.hidden=new Set();
    this.width=540;this.level=50;this.revision=0;
    this.aborter=new AbortController();
    this.loading=true;
    this.observer=new ResizeObserver(()=>this.redraw());
    this.canvas=[0,1,2,3].map(i=>$('lpView'+i));
    const listen=(el,event,fn)=>el.addEventListener(event,fn,{signal:this.aborter.signal,passive:false});
    this.canvas.forEach((canvas,i)=>{
      this.observer.observe(canvas);
      listen(canvas,'pointerdown',ev=>this.start(i,ev));
      listen(canvas,'pointermove',ev=>this.drag(i,ev));
      listen(canvas,'pointerup',ev=>this.end(i,ev));
      if(i<3)listen(canvas,'contextmenu',ev=>ev.preventDefault());
      listen(canvas,'pointercancel',()=>{this.gesture=null;this.redraw();});
      listen(canvas,'wheel',ev=>{ev.preventDefault();this.scroll(i,Math.sign(ev.deltaY),ev.ctrlKey);});
      listen(canvas,'dblclick',()=>{
        if(this.tool!=='pick')return;
        $('lpGrid').classList.toggle('single');
        this.canvas.forEach(c=>c.parentElement.classList.toggle('enlarged',c===canvas));
        this.redraw();
      });
      listen(canvas,'keydown',ev=>{
        if(['ArrowUp','ArrowDown'].includes(ev.key)){ev.preventDefault();this.scroll(i,ev.key==='ArrowUp'?-1:1,false);}
        if(ev.key.toLowerCase()==='r'&&!ev.ctrlKey&&!ev.metaKey){
          this.fit(null);this.setWindow(540,50);this.pitch=.27;this.yaw=.68;
        }
      });
    });
    listen($('lpZoom'),'input',()=>{this.zoom=Number($('lpZoom').value);this.redraw();});
    for(const id of ['lpSkin','lpSurface','lpLabels','lpShells','lpSmooth'])listen($(id),'change',()=>this.redraw());
    listen($('lpFit'),'click',()=>this.fit(null));
    listen($('lpFocus'),'click',()=>this.fit(this.ui.state().owner));
    $('lpFocus').disabled=!scene.targets.length;
    $('lpRegions').hidden=!this.regions.length;
    $('lpRegions').open=true;
    $('lpRoiList').replaceChildren(...this.regions.map((r,i)=>{
      const row=document.createElement('div'),box=document.createElement('input'),name=document.createElement('button');
      row.style.setProperty('--roi',tint(i));
      row.dataset.kind=i<scene.targets.length?'靶区':'器官';
      box.type='checkbox';box.checked=i<scene.targets.length;
      if(!box.checked)this.hidden.add(i);
      box.setAttribute('aria-label','显示 '+r.name);
      name.textContent=r.name;name.title='定位'+(i<scene.targets.length?'靶区':'器官')+' '+r.name;
      name.type='button';
      name.disabled=box.disabled=!r.center;
      listen(box,'change',()=>{
        if(box.checked)this.hidden.delete(i);else this.hidden.add(i);
        this.revision++;this.redraw();
      });
      listen(name,'click',()=>{
        if(!box.checked)box.click();
        this.focus=r.center.slice();this.seek(r.center);
      });
      if(i===scene.targets.length)row.className='organ-start';
      row.append(box,name);
      return row;
    }));
    const setWindow=(width,level)=>{
      this.width=width;this.level=level;
      $('lpWW').value=width;$('lpWL').value=level;
      $('lpPreset').value=[width,level].join(',');
      this.revision++;this.redraw();
    };
    this.setWindow=setWindow;
    setWindow(540,50);
    listen($('lpPreset'),'change',()=>{if($('lpPreset').value)setWindow(...$('lpPreset').value.split(',').map(Number));});
    for(const id of ['lpWW','lpWL'])listen($(id),'change',()=>{
      setWindow(clamp(Number($('lpWW').value),1,65536),clamp(Number($('lpWL').value),-32768,32767));
    });
    $('lpZoom').value=1;
    for(const id of ['lpSkin','lpSurface','lpLabels','lpSmooth'])$(id).checked=true;
    $('lpShells').checked=false;
  }
  init(point){
    this.loading=false;
    $('lpGrid').dataset.source='slices';
    this.seek(point);
  }
  async background(){
    if(this.disposed||this.started)return;
    this.started=true;
    try{
      const volume=await cacheVolume(this.scene,this.ui,()=>this.disposed);
      if(this.disposed)return;
      if(volume){
        this.local=volume;this.serial++;clearTimeout(this.timer);
        this.current=null;this.cache=[];
        $('lpGrid').dataset.source='volume';
        this.redraw();
      }
    }catch(e){if(!this.disposed)this.ui.error(e.message);}
    if(this.disposed)return;
    try{
      const scene=await this.ui.scene();
      if(this.disposed)return;
      [this.body,this.clouds,this.layer]=await Promise.all([
        decode(scene.body,Float32Array),Promise.all(scene.targets.map(t=>decode(t.cloud,Float32Array))),
        LayoutSurface.load(scene,decode)
      ]);
      this.scene.threshold=scene.threshold;
      this.redraw();
    }catch(e){if(!this.disposed){this.ui.error(e.message);$('lpCaption3').textContent='三维读取失败';}}
  }
  close(){
    this.disposed=true;clearTimeout(this.timer);this.serial++;
    this.observer.disconnect();this.aborter.abort();
    if(this.frame)cancelAnimationFrame(this.frame);
    this.local=this.current=this.layer=this.body=this.clouds=null;
    this.cache=[];
  }
  fit(owner){
    const t=this.scene.targets[owner];
    this.focus=t?t.center.slice():[0,0,0];
    this.zoom=t?clamp(Math.min(...this.g.half_mm.map((v,a)=>2*v/(t.hi[a]-t.lo[a]+25))),1,15):1;
    $('lpZoom').value=this.zoom;
    if(t)this.seek(t.center);
    else this.redraw();
  }
  seek(point){
    this.cross=point.map((v,i)=>clamp(v,-this.g.half_mm[i],this.g.half_mm[i]-1e-9));
    const index=this.indices();
    const key=index.join('/');
    if(this.local||this.loading){this.redraw();return;}
    if(key!==this.key){
      this.key=key;
      const id=++this.serial;
      clearTimeout(this.timer);
      const hit=this.cache.find(p=>p.key===key);
      this.current=hit||null;
      if(!hit)this.timer=setTimeout(async()=>{
        try{
          const response=await this.ui.planes(index);
          if(id!==this.serial)return;
          if(response.index.join('/')!==key)throw new Error('切片返回位置有误。');
          const data=await Promise.all(response.planes.map(async p=>({
            hu:await decode(p.hu,Int16Array),masks:await Promise.all(p.masks.map(b=>decode(b,Uint8Array)))
          })));
          if(this.disposed||id!==this.serial)return;
          this.current={key,data,index};
          this.cache.unshift(this.current);
          this.cache.length=Math.min(this.cache.length,4);
          this.redraw();
        }catch(e){
          if(!this.disposed&&id===this.serial){
            this.key='';this.ui.error(e.message);
            if(!this.started)this.background();
          }
        }
      },36);
    }
    this.redraw();
  }
  indices(){
    return this.cross.map((v,j)=>clamp(Math.floor((v+this.g.half_mm[j])/this.g.spacing_mm[j]),0,this.g.shape[j]-1));
  }
  scroll(i,sign,zoom){
    if(!sign)return;
    if(i===3||zoom){
      this.zoom=clamp(this.zoom*Math.pow(1.14,-sign),1,15);
      $('lpZoom').value=this.zoom;
      this.redraw();return;
    }
    const a=planes[i][2],index=clamp(this.indices()[a]-sign,0,this.g.shape[a]-1),p=this.cross.slice();
    p[a]=this.g.first_center_rel_mm[a]+this.g.spacing_mm[a]*index;
    this.seek(p);
  }
  redraw(){
    if(this.disposed||this.frame)return;
    this.frame=requestAnimationFrame(()=>{
      this.frame=null;
      if(this.disposed)return;
      const state=this.ui.state();
      if(!state?.plan)return;
      const lps=this.g.kind==='ct-native'&&this.g.center_mm?this.cross.map((v,a)=>v+this.g.center_mm[a]):null;
      const [x,y,z]=this.indices();
      this.hospital?.locate(lps);
      const value=this.local?this.local.hu[(x*this.g.shape[1]+y)*this.g.shape[2]+z]:
        this.current?.data[0].hu[y*this.g.shape[0]+x];
      $('lpPosition').textContent='相对 mm   '+mm(this.cross)+(lps?'   ·   患者 LPS mm   '+mm(lps):'')+
        (value===undefined?'   ·   载入切片…':'   ·   '+value+' '+this.scene.unit);
      this.canvas.forEach((canvas,i)=>{
        const w=canvas.clientWidth,h=canvas.clientHeight,dpr=Math.min(devicePixelRatio||1,2);
        if(w<8||h<8)return;
        const cw=Math.round(w*dpr),ch=Math.round(h*dpr);
        if(canvas.width!==cw||canvas.height!==ch){canvas.width=cw;canvas.height=ch;}
        const g=canvas.getContext('2d');
        g.setTransform(dpr,0,0,dpr,0,0);g.clearRect(0,0,w,h);
        if(i<3)this.slice(i,g,w,h,state);
        else if(this.hospital?.bev){
          this.surface[3]=null;
          this.hospital.paint(g,w,h,lps);
        }else this.volume(g,w,h,state);
      });
      if(this.current&&!this.started)requestAnimationFrame(()=>this.background());
    });
  }
  slice(i,g,w,h,state){
    const [a,b,c]=planes[i],half=this.g.half_mm;
    const scale=this.zoom*Math.max(.0001,Math.min((w-16)/(2*half[a]),(h-16)/(2*half[b])));
    const sign=b===2?-1:1;
    const ox=w/2-this.focus[a]*scale,oy=h/2-sign*this.focus[b]*scale;
    const project=p=>[ox+p[a]*scale,oy+sign*p[b]*scale];
    const back=(x,y,at)=>{
      const p=at.slice();p[a]=(x-ox)/scale;p[b]=sign*(y-oy)/scale;return p;
    };
    const index=this.indices()[c],level=this.g.first_center_rel_mm[c]+index*this.g.spacing_mm[c];
    const cap=$('lpCaption'+i);
    cap.textContent=names[c]+' '+Number(level.toFixed(3))+' mm · '+(index+1)+' / '+this.g.shape[c];
    this.surface[i]=null;
    if(!this.current&&!this.local){paintLabel(g,w/2,h/2,'载入切片…');return;}
    const data=this.local?this.local.plane(i,index):this.current.data[i];
    const smooth=i!==0&&$('lpSmooth').checked;
    if(!data.image||data.owner!==state.owner||data.smooth!==smooth||data.revision!==this.revision){
      data.image=raster(this.g,data,i,state.owner,smooth,this);data.owner=state.owner;data.smooth=smooth;
      data.revision=this.revision;
    }
    g.save();g.imageSmoothingEnabled=true;
    g.translate(ox,oy);g.scale(scale,scale*sign);
    g.translate(-half[a],-half[b]);
    g.drawImage(data.image,0,0,2*half[a],2*half[b]);
    this.hospital?.lines(g,this.g,i,index,2*half[a],2*half[b],scale);
    g.lineJoin='round';
    for(const row of data.paths){
      const color=tint(row.i),chosen=row.i===state.owner;
      g.fillStyle=color+(chosen?'36':'18');g.fill(row.path,'evenodd');
      g.strokeStyle=color;g.lineWidth=(chosen?1.7:1.1)/scale;g.stroke(row.path);
    }
    g.restore();
    this.hospital?.axis(g,this.g,a,b,c,level,project);
    if(state.trace&&state.plan.spheres[state.selected])
      beamSlice(g,state,project,scale,sign,a,b,c,level,this.radius(state.plan.spheres[state.selected],state.plan),w,h);
    const [x,y]=project(this.cross);
    g.save();g.strokeStyle='#9feef9b0';g.lineWidth=.8;g.setLineDash([5,4]);g.beginPath();
    g.moveTo(x,0);g.lineTo(x,h);g.moveTo(0,y);g.lineTo(w,y);g.stroke();g.restore();
    const hits=[];
    state.plan.spheres.forEach((ball,j)=>{
      const p=ball.center_mm,d=Math.abs(p[c]-level),radius=this.radius(ball,state.plan);
      const [x,y]=project(p);
      this.shells(g,x,y,radius,d,scale,state.plan.sampling);
      if(d>radius)return;
      const r=scale*Math.sqrt(Math.max(0,radius*radius-d*d)),chosen=state.selected===j;
      ring(g,x,y,r,chosen?'#fbaa384d':'#5bdcd435',chosen?'#ffcd70':tint(ball.target),chosen?2.4:1.6);
      if($('lpLabels').checked)paintLabel(g,x,y,String(j+1),chosen?'#ffdd94':'#fff');
      hits.push({x,y,r,j});
    });
    const dir=directions[i];
    const span=[100,50,20,10,5,2,1,.5,.2,.1].find(n=>n*scale<Math.min(105,w*.28));
    // In a shallow tile the usual ruler label lies on the left direction
    // marker. Inset the entire ruler, keeping its physical span unchanged.
    if(span&&w>190&&h>=40){
      const shallow=h<92,left=shallow?27:14,base=h-(shallow?6:13);
      const r=left+span*scale;
      g.strokeStyle='#d6edf8';g.lineWidth=1;g.beginPath();
      g.moveTo(left,base-5);g.lineTo(left,base);g.lineTo(r,base);g.lineTo(r,base-5);g.stroke();
      paintLabel(g,Math.max(left+20,(left+r)/2),base-13,span+' mm');
    }
    [[11,h/2],[w-11,h/2],[w/2,12],[w/2,h-12]].forEach(([u,v],k)=>paintLabel(g,u,v,dir[k],'#b5d3de'));
    this.surface[i]={back,hits};
  }
  radius(ball,p){
    return (ball.diameter_mm??p.targets[ball.target].diameter_mm)*.5;
  }
  shells(g,x,y,r,d,scale,s){
    if(!$('lpShells').checked)return;
    const ranges=s.mode==='custom'?s.ranges_mm:s.mode==='scaled'?[[0,r],[r,1.5*r]]:[[0,5],[5,7.5]];
    g.save();g.setLineDash([3,3]);
    for(const v of new Set(ranges.flat()))if(v>0&&r+v>d)
      ring(g,x,y,Math.sqrt((r+v)**2-d*d)*scale,null,'#9ed9ec91');
    g.restore();
  }
  volume(g,w,h,state){
    const ca=Math.cos(this.yaw),sa=Math.sin(this.yaw),cb=Math.cos(this.pitch),sb=Math.sin(this.pitch);
    const right=[ca,sa,0],down=[-sa*sb,ca*sb,-cb],depth=[sa*cb,-ca*cb,-sb];
    const scale=this.zoom*.92*Math.min(w,h)/(2*Math.max(...this.g.half_mm));
    const ox=w/2-dot(this.focus,right)*scale,oy=h/2-dot(this.focus,down)*scale;
    const project=p=>[ox+dot(p,right)*scale,oy+dot(p,down)*scale,dot(p,depth)];
    const back=(x,y,p)=>{
      const [x0,y0]=project(p);
      return p.map((v,i)=>v+((x-x0)*right[i]+(y-y0)*down[i])/scale);
    };
    const cloud=(arr,color,size)=>{
      if(!arr)return;
      g.fillStyle=color;
      for(let k=0;k<arr.length;k+=3){
        const x=arr[k],y=arr[k+1],z=arr[k+2];
        const u=ox+(x*right[0]+y*right[1])*scale,v=oy+(x*down[0]+y*down[1]+z*down[2])*scale;
        if(u>=0&&u<w&&v>=0&&v<h)g.fillRect(u,v,size,size);
      }
    };
    const body=$('lpSkin').checked,mesh=$('lpSurface').checked?this.layer:null;
    if(mesh)mesh.draw(g,{right,down,depth,ox,oy,scale},w,h,body,state.owner,tint,
                      this.gesture?.i===3&&this.gesture.drag,this.hidden);
    if(body&&!mesh?.skin)cloud(this.body,'#abc8dc28',1.38);
    this.clouds?.forEach((a,i)=>{
      if(!this.hidden.has(i)&&!mesh?.targets[i])cloud(a,tint(i)+(i===state.owner?'74':'34'),1.35);
    });
    orbit(g,state,project,Math.min(...this.g.half_mm)*.8,scale,w,h);
    const hits=state.plan.spheres.map((b,j)=>{
      const [x,y,z]=project(b.center_mm),r=this.radius(b,state.plan)*scale;
      return {x,y,z,r,j,ball:b};
    }).sort((a,b)=>a.z-b.z);
    for(const {x,y,r,j,ball} of hits){
      const chosen=j===state.selected;
      const color=chosen?'#ffbb50':tint(ball.target);
      this.shells(g,x,y,r/scale,0,scale,state.plan.sampling);
      const fill=g.createRadialGradient(x-r*.4,y-r*.38,0,x,y,r);
      fill.addColorStop(0,'#fafffc');fill.addColorStop(.45,color);fill.addColorStop(1,chosen?'#8b3c08':'#123d4c');
      ring(g,x,y,r,fill,color,1.3);
      if(chosen)ring(g,x,y,r+3,null,'#fff3db',1.4);
      if($('lpLabels').checked)paintLabel(g,x,y,String(j+1));
    }
    const [x,y]=project(this.cross);
    ring(g,x,y,4,null,'#fff',1.2);
    const base=[36,h<72?h/2:h-36],arm=Math.max(0,Math.min(23,h/2-9));
    for(let i=0;i<3;i++){
      const x=base[0]+right[i]*arm,y=base[1]+down[i]*arm;
      g.beginPath();g.moveTo(...base);g.lineTo(x,y);g.strokeStyle=colors[i];g.lineWidth=1.6;g.stroke();
      paintLabel(g,x,y,names[i],colors[i]);
    }
    if(!this.clouds){paintLabel(g,w/2,h/2,'正在准备三维…');return;}
    const bodyLabel=body?' · 体表 > '+this.scene.threshold+' '+this.scene.unit:'';
    $('lpCaption3').textContent=state.trace&&state.plan.spheres[state.selected]?
      '理想入射 · 球 '+(state.selected+1)+' · '+state.trace.label:
      (mesh?'抽样曲面':'点云')+bodyLabel+' · '+state.plan.spheres.length+' 球';
    this.surface[3]={back,hits};
  }
  start(i,e){
    if((![0,1].includes(e.button)&&!(i<3&&e.button===2))||!this.surface[i])return;
    e.preventDefault();
    const el=e.currentTarget;
    el.focus({preventScroll:true});
    el.setPointerCapture(e.pointerId);
    const rect=el.getBoundingClientRect(),x=e.clientX-rect.left,y=e.clientY-rect.top;
    const hits=this.surface[i].hits.slice().reverse().filter(q=>Math.hypot(x-q.x,y-q.y)<=Math.max(6,q.r));
    this.gesture={i,x,y,id:e.pointerId,yaw:this.yaw,pitch:this.pitch,rect,hit:hits[0],drag:false};
    if(e.button===2){this.gesture.window=[this.width,this.level];return;}
    if(e.button===1||e.shiftKey||(i<3&&this.tool==='pick'&&!hits.length)){
      this.gesture.pan={focus:this.focus.slice(),back:this.surface[i].back,only:e.button===1||e.shiftKey};
    }
  }
  drag(i,e){
    const a=this.gesture;
    if(!a||a.id!==e.pointerId||i!==a.i)return;
    const dx=e.clientX-a.rect.left-a.x,dy=e.clientY-a.rect.top-a.y;
    if(a.window){
      const [ww,wl]=a.window,step=Math.max(ww/240,1);
      this.setWindow(clamp(Math.round(ww+dx*step),1,65536),clamp(Math.round(wl-dy*step),-32768,32767));
      return;
    }
    if(Math.hypot(dx,dy)>4)a.drag=true;
    if(a.pan&&a.drag){
      const {focus,back}=a.pan,p=back(a.x,a.y,focus),q=back(a.x+dx,a.y+dy,focus);
      this.focus=focus.map((v,j)=>v+p[j]-q[j]);this.redraw();return;
    }
    if(i===3&&a.drag&&!(this.tool==='move'&&a.hit)){
      this.yaw=a.yaw+.014*dx;
      this.pitch=clamp(a.pitch+.014*dy,-1.55,1.55);
      this.redraw();
    }
  }
  end(i,e){
    const a=this.gesture;
    if(!a||e.pointerId!==a.id||a.i!==i)return;
    this.gesture=null;
    if(a.window||(a.pan&&(a.pan.only||a.drag)))return;
    if(!this.surface[i])return;
    const state=this.ui.state(),hit=a.hit;
    const tool=this.tool;
    const dragMove=a.drag&&tool==='move'&&hit;
    if(a.drag&&!dragMove){if(i===3)this.redraw();return;}
    const x=e.clientX-a.rect.left,y=e.clientY-a.rect.top;
    if(tool==='remove'){
      if(hit)this.ui.edit('remove',hit.j);
      else this.ui.error('请点击要删除的球。');
      return;
    }
    if(hit&&(tool==='pick'||(tool==='move'&&!a.drag))){
      this.ui.edit('pick',hit.j);
      return;
    }
    const index=dragMove?hit.j:state.selected;
    const base=tool==='move'?state.plan.spheres[index]?.center_mm:this.cross;
    if(!base){this.ui.error('请先选中要移动的球。');return;}
    const p=this.surface[i].back(dragMove?hit.x+x-a.x:x,dragMove?hit.y+y-a.y:y,base);
    if(p.some((v,k)=>v< -this.g.half_mm[k]||v>=this.g.half_mm[k])){
      this.ui.error('该点超出 CT，未进行编辑。');return;
    }
    if(tool==='pick'){this.seek(p);return;}
    this.ui.edit(tool,index,p);
  }
}
window.LatticePlanViews=Views;
})();
