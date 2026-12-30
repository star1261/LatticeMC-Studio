'use strict';

// Both canvases on a comparison plane share the same physical transform.
// All coordinates in the interaction layer are millimetres relative to CT centre.
function reportViewport(s){
 const {$,node,nf,ct,grid,cfg,review,ids,scan,axes,online,stored,lower,upper,cursor,
        cellCenter,point,offset,engines,primary}=s;
 const {table,levels,lineColors,gradient}=HospitalDose.display;
 const geometryColors=Array.from({length:257},(_,i)=>{
   const anchors=[[57,69,137],[22,194,216],[255,245,171]];
   const k=i<=128?0:1,t=i/128-k;
   return anchors[k].map((v,j)=>v+(anchors[k+1][j]-v)*t);
 });
 const titles=['矢状面 YZ','冠状面 XZ','横断面 XY'];
 const clamp=(x,a,b)=>Math.min(b,Math.max(a,x));
 const side=800,mid=side/2;
 let visible=[],tool='point',drag=null,preview=null,first=null,path=null,marker=null;
 const cameras=axes.map(()=>({z:1,x:0,y:0}));
 let current=2;
 let [ww,wl]=$('window').value.split(',').map(Number);
 $('cut').parentNode.style.background=gradient;
 function sample(mm,d,ctImage){
   if(!ctImage&&(mm<lower[d]||mm>=upper[d]))return -1;
   const count=(ctImage?ct:grid).shape[d];
   const k=ctImage?Math.floor((mm+ct.half_mm[d])/ct.spacing_mm[d]):offset(mm,d);
   const n=(ctImage?scan:ids)[d].length;
   return count===1?0:clamp(Math.round(k*(n-1)/(count-1)),0,n-1);
 }
 function coordinates(p,e){
   const r=p.canvas.getBoundingClientRect();
   return [(e.clientX-r.left)*side/r.width,(e.clientY-r.top)*side/r.height];
 }
 function position(p,xy){
   const cam=cameras[p.a],q=point();
   const h=(xy[0]-mid-cam.x)/cam.z/p.sx,v=(xy[1]-mid-cam.y)/cam.z/p.sy;
   if(Math.abs(h)>ct.half_mm[p.x]||Math.abs(v)>ct.half_mm[p.y])return null;
   q[p.x]=h;q[p.y]=v;return q;
 }
 function setTool(next){
   tool=next;drag=first=preview=null;
   $('views').dataset.tool=tool;
   for(const btn of $('mouseMode').children)btn.setAttribute('aria-pressed',String(btn.dataset.tool===tool));
   $('clearPath').hidden=!path&&tool!=='line';
   repaint();
 }
 function setCamera(a,z,x,y){
   const limit=mid*(z-.4);
   cameras[a]={z,x:clamp(x,-limit,limit),y:clamp(y,-limit,limit)};
   current=a;
   syncZoom();
   repaint();
 }
 function syncZoom(){
   const z=cameras[current].z;
   $('zoomText').textContent=Math.round(z*100)+'%';
   $('grow').disabled=z>=8;$('shrink').disabled=z<=1;
 }
 function zoom(a,by,xy=[mid,mid]){
   const cam=cameras[a],z=clamp(cam.z*by,1,8);
   const centered=(v,d)=>(v-mid)-(v-mid-d)*z/cam.z;
   setCamera(a,z,z===1?0:centered(xy[0],cam.x),z===1?0:centered(xy[1],cam.y));
 }
 $('fit').onclick=()=>{
   cameras.forEach(c=>Object.assign(c,{x:0,y:0,z:1}));syncZoom();repaint();
 };
 $('grow').onclick=()=>zoom(current,1.25);
 $('shrink').onclick=()=>zoom(current,.8);
 for(const b of $('mouseMode').children)b.onclick=()=>setTool(b.dataset.tool);

 function previewLine(p,a,b){
   preview={a:p.a,layer:cursor[p.a],from:a,to:b};repaint();
 }
 function finishLine(p,a,b){
   if(!a||!b)return;
   if(Math.hypot(...a.map((v,i)=>b[i]-v))<1e-5){
     first={pane:p,a,layer:cursor[p.a]};previewLine(p,a,a);return;
   }
   path={a:p.a,layer:cursor[p.a],from:a,to:b};marker=null;
   setTool('point');
   s.measure(path);
 }
 function clearLine(){
   path=first=preview=marker=null;
   setTool('point');
 }
 function setLine(line){
   path=line;marker=null;
   setTool('point');
 }
 function interact(p){
   const {canvas,slider,a}=p;
   let wheel=0,last=0;
   const step=k=>{
     slider.value=clamp(k,0,+slider.max);slider.oninput();
   };
   slider.oninput=()=>{
     current=a;syncZoom();
     s.slice(a,online?+slider.value:stored[p.axis][+slider.value]);
   };
   canvas.addEventListener('wheel',e=>{
     if(!e.deltaY)return;
     e.preventDefault();
     if(e.ctrlKey||e.metaKey){zoom(a,e.deltaY<0?1.15:1/1.15,coordinates(p,e));return}
     if(drag)return;
     if(last+180<e.timeStamp||Math.sign(wheel)!==Math.sign(e.deltaY))wheel=0;
     last=e.timeStamp;
     let amount=Math.sign(e.deltaY);
     if(!e.deltaMode&&Math.abs(e.deltaY)<40){
       wheel+=e.deltaY;amount=Math.trunc(wheel/28);wheel-=28*amount;
       if(!amount)return;
     }else wheel=0;
     const k=online?cursor[a]:stored[p.axis].indexOf(cursor[a]);
     step(k-amount);
   },{passive:false});
   canvas.oncontextmenu=e=>e.preventDefault();
   canvas.onkeydown=e=>{
     if(['ArrowUp','ArrowDown'].includes(e.key)){
       e.preventDefault();step(+slider.value+(e.key==='ArrowUp'?1:-1));
     }else if(e.key==='Escape')setTool('point');
     else if(e.key==='+'||e.key==='=')zoom(a,1.25);
     else if(e.key==='-')zoom(a,.8);
   };
   canvas.onpointerdown=e=>{
     if(!e.isPrimary||!p.data||p.data.k!==cursor[a])return;
     current=a;syncZoom();
     const xy=coordinates(p,e),mm=position(p,xy);
     const mode=e.button===1||e.button===2||e.shiftKey?'pan':tool;
     if(mode==='line'&&!mm)return;
     if(mode!=='point'){
       const prev=first&&first.pane.a===a&&first.layer===cursor[a]?first.a:null;
       drag={p,xy,mode,id:e.pointerId,cam:cameras[a],start:prev||mm,prev};
       if(canvas.hasPointerCapture(e.pointerId)===false&&e.isTrusted)canvas.setPointerCapture(e.pointerId);
       if(mode==='line')previewLine(p,drag.start,mm);
       e.preventDefault();
     }
   };
   canvas.onpointermove=e=>{
     if(!drag||drag.p!==p||drag.id!==e.pointerId){
       if(!drag&&tool==='line'&&first?.pane.a===a&&first.layer===cursor[a]){
         const end=position(p,coordinates(p,e));if(end)previewLine(p,first.a,end);
       }
       return;
     }
     const xy=coordinates(p,e);
     if(drag.mode==='pan'){
       const c=drag.cam;setCamera(a,c.z,c.x+xy[0]-drag.xy[0],c.y+xy[1]-drag.xy[1]);
     }else{
       const end=position(p,xy);if(end)previewLine(p,drag.start,end);
     }
   };
   canvas.onpointercancel=()=>{drag=preview=first=null;repaint()};
   canvas.onpointerup=e=>{
     if(!drag||drag.p!==p||drag.id!==e.pointerId)return;
     const d=drag;drag=null;
     if(d.mode!=='line')return;
     const xy=coordinates(p,e),end=position(p,xy)||preview?.to;
     if(!d.prev&&Math.hypot(xy[0]-d.xy[0],xy[1]-d.xy[1])<3){
       first={pane:p,a:d.start,layer:cursor[a]};previewLine(p,d.start,d.start);
     }else finishLine(p,d.start,end);
   };
   canvas.onclick=e=>{
     if(tool!=='point'||!p.data||p.data.k!==cursor[a]||e.shiftKey||p.ignoreClick)return;
     const mm=position(p,coordinates(p,e));
     if(mm)s.locate(mm,p);
   };
   // A completed drag also dispatches click, after the tool returns to point.
   canvas.addEventListener('pointerdown',e=>{
     p.ignoreClick=tool!=='point'||e.button!==0||e.shiftKey;
   },true);
 }
 function make(a,rt){
   const axis=axes[a],[x,y]=[...axis].map(v=>'xyz'.indexOf(v));
   const pane=node('div',undefined,rt?'pane rt':'pane');
   const title=node('div',undefined,'line mapTitle'),name=node('strong'),probe=node('output','','probe');
   const canvas=node('canvas'),label=node('span'),line=node('div',undefined,'line'),slider=node('input');
   const z=clamp(Math.max(ct.shape[x],ct.shape[y],grid.shape[x],grid.shape[y]),600,1152)/Math.max(ct.half_mm[x],ct.half_mm[y]);
   const w=Math.max(1,Math.round(ct.half_mm[x]*z)),h=Math.max(1,Math.round(ct.half_mm[y]*z));
   const sx=(mid-8)/Math.max(ct.half_mm[x],ct.half_mm[y]),sy=a===2?sx:-sx;
   const width=2*ct.half_mm[x]*sx,height=2*ct.half_mm[y]*sx;
   const map=(d,n,sign,material)=>Int32Array.from({length:n},(_,i)=>sample(sign*(2*(i+.5)/n-1)*ct.half_mm[d],d,material));
   canvas.width=canvas.height=side;canvas.tabIndex=0;
   const caption=(rt?'医院 ':'模拟 ')+titles[a];
   canvas.setAttribute('aria-label',caption+' 剂量图');
   title.append(name,probe);
   line.append(node('b',titles[a]),label);
   slider.type='range';slider.min=0;slider.max=(online?grid.shape[a]:stored[axis].length)-1;
   slider.setAttribute('aria-label',caption+' 切片');
   pane.append(title,canvas,line,slider);
   pane.hidden=true;
   const p={a,axis,x,y,rt,pane,canvas,slider,label,probe,name,w,h,width,height,sx,sy,
     cx:map(x,w,1,true),cy:map(y,h,Math.sign(sy),true),
     dx:map(x,w,1,false),dy:map(y,h,Math.sign(sy),false)};
   interact(p);return p;
 }
 const views=axes.map((_,a)=>make(a,false));
 const references=axes.map((_,a)=>make(a,true));
 function show(pair,a,cover=false){
   visible=pair?[views[a],references[a]]:views;
   for(const p of [...views,...references]){
     p.pane.hidden=!visible.includes(p);
     if(p.pane.hidden||p.cover!==(cover&&p.rt))clear(p);
     p.cover=cover&&p.rt;
     if(p.rt){
       p.pane.classList.toggle('beam',cover);
       const caption=(cover?'直射几何 ':'医院 ')+titles[p.a];
       p.canvas.setAttribute('aria-label',caption+(cover?' 覆盖图':' 剂量图'));
       p.slider.setAttribute('aria-label',caption+' 切片');
     }
   }
   $('views').replaceChildren(...visible.map(p=>p.pane));
   $('views').classList.toggle('paired',pair);
   first=drag=preview=null;
   if(pair)current=a;
   syncZoom();
 }
 function clear(p){
   p.data=null;p.cache=null;p.probe.textContent=p.label.textContent=p.name.textContent='';
   p.canvas.getContext('2d').clearRect(0,0,side,side);
 }
 function raster(p){
   const {a,x,y,w,h,cx,cy,dx,dy,rt}=p;
   const {frame,mask,field,peak}=p.data;
   const bitmap=node('canvas');bitmap.width=w;bitmap.height=h;
   const ctx=bitmap.getContext('2d'),im=ctx.createImageData(w,h),img=im.data;
   const root=$('doseScale').value==='sqrt',lo=+$('doseLow').value/100,hi=+$('doseHigh').value/100;
   const alpha=+$('opacity').value/100;
   const outline=$('contour').checked,smooth=outline&&a!==2&&$('smooth').checked&&
    (!!mask||(scan[x].length===ct.shape[x]&&scan[y].length===ct.shape[y]));
   const u=rt?cx:dx,v=rt?cy:dy,pitch=(rt?scan:ids)[x].length,ctPitch=scan[x].length;
   for(let j=0;j<h;j++)for(let i=0;i<w;i++){
     const k=4*(j*w+i),ci=cx[i]+cy[j]*ctPitch;
     const gray=clamp(Math.round((frame.hu[ci]-wl)*255/ww+127.5),0,255);
     let r=gray,g=gray,b=gray;
     if(p.cover){
       const weight=field[ci];
       if(weight>0){
         const t=Math.min(1,Math.log1p(weight*1e4)/Math.log1p(1e4));
         const rgb=geometryColors[Math.round(t*256)],opacity=alpha*Math.min(1,t*4);
         r+=opacity*(rgb[0]-gray);g+=opacity*(rgb[1]-gray);b+=opacity*(rgb[2]-gray);
       }
     }else if(peak>0&&alpha&&u[i]>=0&&v[j]>=0){
       const t=field[u[i]+v[j]*pitch]/peak;
       if(t>0&&t>=lo){
         const f=Math.min(1,t/hi),rgb=table[Math.round(255*(root?Math.sqrt(f):f))];
         r=gray*(1-alpha)+rgb[0]*alpha;
         g=gray*(1-alpha)+rgb[1]*alpha;
         b=gray*(1-alpha)+rgb[2]*alpha;
       }
     }
     if(outline&&!smooth&&((i&&frame.target[ci]!==frame.target[cx[i-1]+cy[j]*ctPitch])||
        (j&&frame.target[ci]!==frame.target[cx[i]+cy[j-1]*ctPitch]))){r=116;g=255;b=186}
     img[k]=r;img[k+1]=g;img[k+2]=b;img[k+3]=255;
   }
   ctx.putImageData(im,0,0);
   if(smooth&&!('outline' in frame)){
     const k=clamp(Math.floor((point()[a]+ct.half_mm[a])/ct.spacing_mm[a]),0,ct.shape[a]-1);
     const row=mask?doseMaskPlane(mask,ct.shape,a,k):frame.target;
     frame.outline=reconstructedROI({start:[0,0,0],size:[ct.shape[x],1,ct.shape[y]]},row,1,0,
         [ct.spacing_mm[x],1,ct.spacing_mm[y]]);
   }
   return {bitmap,outline:smooth&&frame.outline};
 }
 function contours(p){
   const {x,y,rt,sx,sy}=p,{field,peak}=p.data;
   const steps=d=>(rt?scan:ids)[d].map(k=>rt?ct.first_center_mm[d]-ct.center_mm[d]+k*ct.spacing_mm[d]:cellCenter(k,d));
   const xx=steps(x).map(v=>mid+v*sx),yy=steps(y).map(v=>mid+v*sy);
   return levels.map(v=>{
     const iso=new Path2D();doseIsoline(field,xx,yy,v*peak,iso);return iso;
   });
 }
 function paint(p){
   if(!p.data)return;
   const {a,x,y,sx,sy,width,height,canvas,rt}=p,cam=cameras[a],z=cam.z;
   const g=canvas.getContext('2d'),q=p.data.pos,X=v=>mid+sx*v,Y=v=>mid+sy*v;
   const u=mid-width/2,v=mid-height/2;
   g.clearRect(0,0,side,side);g.save();
   g.translate(mid+cam.x,mid+cam.y);g.scale(z,z);g.translate(-mid,-mid);
   g.imageSmoothingEnabled=false;
   g.drawImage(p.cache.bitmap,u,v,width,height);
   g.beginPath();g.rect(u,v,width,height);g.clip();
   if(!p.cover&&$('iso').checked&&p.data.peak>0){
     p.cache.lines??=contours(p);
     g.lineWidth=1.7/z;
     p.cache.lines.forEach((line,i)=>{g.strokeStyle=lineColors[i];g.stroke(line)});
   }
   if(p.cache.outline){
     g.save();g.translate(u,v+height);g.scale(sx,-sx);
     g.lineWidth=2/(sx*z);g.strokeStyle='#74ffba';g.stroke(p.cache.outline);g.restore();
   }
   if(!grid.full){
     g.strokeStyle='#99ceff';g.lineWidth=1.7/z;
     if(rt)g.setLineDash([6/z,4/z]);
     g.strokeRect(X(lower[x]),Y(lower[y]),X(upper[x])-X(lower[x]),Y(upper[y])-Y(lower[y]));g.setLineDash([]);
   }
   if((!rt||p.cover)&&$('spots').checked)cfg.points.forEach((ctr,j)=>{
     const radius=(review?.balls[j].diameter_mm??10)/2,delta=q[a]-ctr[a];
     if(Math.abs(delta)>=radius)return;
     g.strokeStyle=cfg.plan&&+$('spotSelect').value===j?'#fff':'#ffb342';
     g.lineWidth=2/z;g.beginPath();g.arc(X(ctr[x]),Y(ctr[y]),Math.sqrt(radius*radius-delta*delta)*sx,0,Math.PI*2);g.stroke();
   });
   g.strokeStyle='#ffffffb0';g.lineWidth=1.25/z;g.setLineDash([5/z,6/z]);g.beginPath();
   g.moveTo(X(q[x]),v);g.lineTo(X(q[x]),v+height);g.moveTo(u,Y(q[y]));g.lineTo(u+width,Y(q[y]));
   g.stroke();g.setLineDash([]);
   const l=preview||path;
   const inSlice=pos=>pos&&offset(pos[a],a)===p.data.k;
   // An oblique 3D pair must not look like a coplanar line. Only mark the
   // actual sample on the current slab when the endpoints span slices.
   const inline=l?.pair?inSlice(l.from)&&inSlice(l.to):l&&l.a===a&&l.layer===p.data.k;
   if(inline||(l?.pair&&inSlice(marker))){
     const A=l.from,B=l.to;
     if(inline){
       g.beginPath();g.moveTo(X(A[x]),Y(A[y]));g.lineTo(X(B[x]),Y(B[y]));
       g.strokeStyle='#061726cb';g.lineWidth=4/z;g.stroke();
       g.strokeStyle='#ffeb80';g.lineWidth=2/z;g.stroke();
     }
     function dot(pt,label){
       const i=X(pt[x]),j=Y(pt[y]);
       g.fillStyle=label?'#ffe678':'white';g.strokeStyle='#0d1b27';
       g.beginPath();g.arc(i,j,(label?5:7)/z,0,Math.PI*2);g.fill();g.stroke();
       if(label){
         g.font='bold '+19/z+'px system-ui';
         g.strokeText(label,i+8/z,j-7/z);g.fillText(label,i+8/z,j-7/z);
       }
     }
     if(inline){dot(A,'A');dot(B,'B')}
     if(marker&&!preview)dot(marker);
   }
   g.restore();
 }
 function repaint(){visible.forEach(paint)}
 function invalidate(){
   // Retain the last complete frame and its label until the replacement is
   // ready, including during fast scrolling. Do not show a stale probe.
   for(const p of visible)if(p.data&&p.data.k!==cursor[p.a]){
     p.probe.textContent='…';$('readout').textContent='';
   }
   if(first&&first.layer!==cursor[first.pane.a])first=preview=null;
 }
 function render(rows,mask,raw,reference){
   const q=point(),lps=q.map((v,d)=>v+ct.center_mm[d]);
   const settings=['doseScale','doseLow','doseHigh','opacity'].map(k=>$(k).value)
      .concat(ww,wl,$('smooth').checked,$('contour').checked).join('|');
   for(const p of visible){
     const {a,axis,rt}=p,k=cursor[a],frame=rows[a];
     const peak=p.cover?null:rt?reference.peak:s.peak();
     const field=p.cover?reference.plane(a,q[a],scan):
       rt?reference.plane(ct,2-a,k,scan,lps[a]).values:frame.dose[s.arms.indexOf(primary())];
     const value=p.cover?null:rt?reference.sample(...lps):raw,unit=rt?reference.unit:'µGy / 10⁶';
     const reuse=p.data?.field===field&&p.data?.settings===settings&&p.data?.frame===frame;
     p.data={frame,field,peak,mask,k,settings,pos:q};
     p.slider.value=online?k:stored[axis].indexOf(k);
     p.label.textContent=(k+1)+' / '+grid.shape[a]+' · '+nf(lps[a],6)+' mm';
     p.name.textContent=p.cover?(reference.candidate?'候选几何 · 未重算':'直射几何'):rt?'医院 · RTDOSE':'模拟 · '+engines[primary()];
     p.probe.replaceChildren();
     if(p.cover){
       p.probe.textContent=reference.probe(q).text;
     }else if(Number.isFinite(value)){
       const pc=peak>0?100*value/peak:null;
       p.probe.append(node('b',pc===null?'—':pc.toFixed(2)+'%'),'　'+nf(value,6)+' '+unit);
       if(value===0||pc<+$('doseLow').value)p.probe.append(node('small',value===0?'零值':'低于阈值'));
     }else p.probe.textContent=rt?'未覆盖':online?'未计分':'未嵌入该点';
     if(!reuse)p.cache=raster(p);
     paint(p);
   }
 }
 return {show,render,clear:()=>visible.forEach(clear),clearLine,setLine,invalidate,
   marker(point){marker=point;repaint()},
   setWindow(width,level){ww=width;wl=level}};
}
