'use strict';
const ReviewView = (() => {
  const axes={xy:[0,1,2],xz:[0,2,1],yz:[1,2,0]};
  const names={xy:'横断位',xz:'冠状位',yz:'矢状位'};
  const colors=['#61dcce','#ffc56c','#a0b3ff'];
  const clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
  const fmt=v=>v==null?'未计分':v!==0&&Math.abs(v)<1e-5?v.toExponential(2):v.toFixed(5);
  function palette(stops){
    return Array.from({length:1025},(_,n)=>{
      const f=(stops.length-1)*n/1024, k=Math.min(stops.length-2,Math.floor(f));
      return stops[k].map((v,c)=>Math.round(v+(f-k)*(stops[k+1][c]-v)));
    });
  }
  const dose=palette([[21,40,97],[40,116,219],[39,207,201],[134,226,99],[255,212,74],[250,117,37],[201,34,39]]);
  const diff=palette([[62,146,255],[174,211,229],[241,244,240],[255,209,176],[251,108,68]]);

  async function unpack(body,count){
    const stream=body.pipeThrough(new DecompressionStream('deflate'));
    const data=await new Response(stream).arrayBuffer();
    const n=new DataView(data).getUint32(0,true);
    const meta=JSON.parse(new TextDecoder().decode(new Uint8Array(data,4,n)));
    const pixels=meta.width*meta.height;
    let offset=4+Math.ceil(n/4)*4;
    function part(){
      const plane=new Float32Array(data,offset,pixels);
      offset+=pixels*4;return plane;
    }
    const hu=part(),fields=Array.from({length:count},part);
    if(count===2){
      const delta=new Float32Array(pixels);
      for(let i=0;i<pixels;i++)delta[i]=fields[1][i]-fields[0][i];
      fields.push(delta);
    }
    const mask=meta.mask_shape?new Uint8Array(data,offset):null;
    if(mask&&mask.length!==meta.mask_shape[0]*meta.mask_shape[1])throw Error('轮廓尺寸和切片不符。');
    return {meta,hu,fields,mask};
  }

  function paintSlice(frame,source,opt){
    const {meta:m,fields,hu}=frame, field=fields[source], {width:w,height:h}=m;
    const key=[source,opt.ww,opt.wc,opt.opacity,opt.max,opt.ceiling,opt.diff,opt.iso].join('/');
    frame.cache??=new Map();
    const old=frame.cache.get(source);
    if(old?.key===key)return old;
    const layer=document.createElement('canvas');
    layer.width=w;layer.height=h;
    const g=layer.getContext('2d'), image=g.createImageData(w,h), pixels=image.data;
    const delta=source===2, ceiling=delta?opt.diff:opt.ceiling;
    for(let i=0,p=0;i<field.length;i++,p+=4){
      const gray=clamp(((hu[i]-opt.wc)/opt.ww+.5)*255,0,255), val=field[i];
      if(!Number.isFinite(val)){
        const v=gray*.63+(((i%w+Math.floor(i/w))%22)<3?44:0);
        pixels[p]=v;pixels[p+1]=v+5;pixels[p+2]=v+13;
      }else{
        const f=clamp(val/ceiling,delta?-1:0,1);
        const a=opt.opacity*Math.min(1,Math.abs(f)*(delta?4:9));
        const rgb=delta?diff[Math.round((f+1)*512)]:dose[Math.round(f*1024)];
        for(let c=0;c<3;c++)pixels[p+c]=(1-a)*gray+a*rgb[c];
      }
      pixels[p+3]=255;
    }
    g.putImageData(image,0,0);
    if(opt.iso&&!delta){
      const x=Array.from({length:w},(_,i)=>i+.5),y=Array.from({length:h},(_,i)=>i+.5);
      for(const [level,color] of [[.2,'#6dd6fc'],[.5,'#f7fe70'],[.8,'#ff8d73']]){
        const path=new Path2D();doseIsoline(field,x,y,opt.max*level,path);
        g.lineWidth=1.8;g.strokeStyle=color;g.stroke(path);
      }
    }
    const entry={key,layer};
    frame.cache.set(source,entry);
    return entry;
  }

  function roiPath(frame,spacing){
    if(frame.path!==undefined)return frame.path;
    const {mask,meta:m}=frame;
    if(!mask)return null;
    const [h,w]=m.mask_shape, [u,v,n]=axes[m.axis];
    if(n!==2){
      // reconstructedROI expects x-fastest, then y, then z. This plane
      // contains one column in the normal direction.
      const size=n===0?[1,w,h]:[w,1,h];
      return frame.path=reconstructedROI({start:[0,0,0],size},mask,n,0,spacing);
    }
    const path=new Path2D(),dx=spacing[u],dy=spacing[v];
    for(let y=0;y<h;y++)for(let x=0;x<w;x++){
      const k=y*w+x;
      if(!mask[k])continue;
      const x0=x*dx,x1=(x+1)*dx,y0=y*dy,y1=(y+1)*dy;
      if(x===0||!mask[k-1]){path.moveTo(x0,y0);path.lineTo(x0,y1);}
      if(x===w-1||!mask[k+1]){path.moveTo(x1,y0);path.lineTo(x1,y1);}
      if(y===0||!mask[k-w]){path.moveTo(x0,y0);path.lineTo(x1,y0);}
      if(y===h-1||!mask[k+w]){path.moveTo(x0,y1);path.lineTo(x1,y1);}
    }
    return frame.path=path;
  }

  function drawShape(g,shape,axes,center,fixed,color,width){
    const [a,b,d]=axes,p=shape.center_mm.map((v,i)=>v-center[i]);
    const off=Math.abs(fixed-p[d]);
    g.strokeStyle=color;g.lineWidth=width;
    if(shape.kind==='box'){
      const size=shape.size_mm;
      if(off<=size[d]/2)g.strokeRect(p[a]-size[a]/2,p[b]-size[b]/2,size[a],size[b]);
    }else{
      for(const r of [shape.radius_mm,shape.inner_mm]){
        if(!(off<r))continue;
        g.beginPath();g.arc(p[a],p[b],Math.sqrt(r*r-off*off),0,Math.PI*2);g.stroke();
      }
    }
  }

  function draw(widget,frame,source,model,opt){
    const m=frame.meta, axis=m.axis,[a,b,d]=axes[axis],geom=model.geometry;
    const flipped=d!==2,center=geom.center_mm,point=m.point_mm.map((v,i)=>v-center[i]);
    const [[u0,u1],[v0,v1]]=m.bounds;
    const el=widget.canvas,rect=el.getBoundingClientRect();
    if(!rect.width||!rect.height)return;
    const ratio=Math.min(window.devicePixelRatio||1,2);
    el.width=Math.round(rect.width*ratio);el.height=Math.round(rect.height*ratio);
    const g=el.getContext('2d'),s=Math.min(rect.width/(u1-u0),rect.height/(v1-v0));
    const w=s*(u1-u0),h=s*(v1-v0),left=(rect.width-w)/2,top=(rect.height-h)/2;
    widget.coord=(x,y)=>{
      if(x<left||y<top||x>=left+w||y>=top+h)return null;
      const p=m.point_mm.slice();
      p[a]=center[a]+u0+(x-left)/s;
      p[b]=center[b]+(flipped?Math.min(v1-1e-8,v1-(y-top)/s):v0+(y-top)/s);
      return p;
    };
    g.scale(ratio,ratio);g.imageSmoothingEnabled=false;
    g.drawImage(paintSlice(frame,source,opt).layer,left,top,w,h);
    g.save();g.beginPath();g.rect(left,top,w,h);g.clip();
    g.translate(left-u0*s,flipped?top+v1*s:top-v0*s);
    g.scale(s,flipped?-s:s);
    if(opt.outline&&frame.mask){
      const path=roiPath(frame,geom.spacing_mm);
      if(path){
        g.save();g.translate(-geom.half_mm[a],-geom.half_mm[b]);
        g.lineWidth=1.6/s;g.strokeStyle='#5be6ab';g.stroke(path);g.restore();
      }
    }
    if(opt.spots){
      for(let j=0;j<model.studies.length;j++){
        if(j!==source&&source!==2)continue;
        g.setLineDash(source===2&&j?[3/s,2/s]:[]);
        for(const ball of model.studies[j].balls)drawShape(g,ball,axes[axis],center,point[d],colors[j],1.35/s);
      }
    }
    if(opt.shape){
      g.setLineDash([5/s,3/s]);
      drawShape(g,opt.shape,axes[axis],center,point[d],'#f697df',2/s);
    }
    g.setLineDash([]);g.lineWidth=1/s;g.strokeStyle='#d2ecff99';g.beginPath();
    g.moveTo(u0,point[b]);g.lineTo(u1,point[b]);g.moveTo(point[a],v0);g.lineTo(point[a],v1);g.stroke();
    g.restore();
    g.fillStyle='#e3edf9';g.shadowColor='#071422';g.shadowBlur=2;
    g.font='bold 12px system-ui';g.textAlign='center';g.textBaseline='middle';
    for(const [label,x,y] of [[a===0?'R':'A',11,rect.height/2],[a===0?'L':'P',rect.width-11,rect.height/2],
        [flipped?'S':'A',rect.width/2,13],[flipped?'I':'P',rect.width/2,rect.height-12]]){
      g.fillText(label,x,y);
    }
    const v=m.readings.map(r=>r.dose);
    const level=source===2?(v.includes(null)?null:v[1]-v[0]):v[source];
    widget.el.dataset.focus=String(axis===opt.active);
    widget.source.textContent=['A','B','B − A'][source];
    widget.source.className=['a','b','d'][source];
    widget.text.textContent=names[axis];
    widget.label.textContent=['X','Y','Z'][d]+' '+m.point_mm[d].toFixed(2)+' mm';
    widget.dose.textContent=(source===2&&level>0?'+':'')+fmt(level);
    widget.el.setAttribute('aria-label',widget.source.textContent+' '+names[axis]+' '+fmt(level));
    widget.el.title=m.readings.map((r,i)=>String.fromCharCode(65+i)+' '+(r.cell?
      '网格索引 '+r.cell.join(', ')+' · 体素中心 '+r.center_mm.map(v=>v.toFixed(3)).join(', ')+' mm':'未计分')).join('\n');
  }
  return {axes,unpack,draw,clamp};
})();
