'use strict';

window.mountRawDose = function ({$, bind, click, clamp, text, num, fmt, openDialog, safeLocal,
  perPacket, photonText, geometryOf, gridCost, gridSpacing, getState}) {
  // Read the existing verified plane endpoint. No job submission, interpolation,
  // re-normalization or change to historical offline reports.
  const rawMaps=[$('rawLeft'),$('rawRight')], rawCache=new Map();
  let rawSelection=null,rawFrames=null,rawSerial=0,rawTimer;
  const rawColors=[[17,40,94],[32,96,178],[25,186,194],[133,220,123],[254,218,78],[251,121,36],[197,32,30]];
  const rawLut=Array.from({length:1024},(_,k)=>{
    const j=6*k/1023,i=Math.min(5,Math.floor(j));
    return rawColors[i].map((v,c)=>Math.round(v+(j-i)*(rawColors[i+1][c]-v)));
  });
  function canReadDose(j) {
    if(!(j?.state==='complete'&&j.config?.phantom==='case'&&/^[0-9]{8}-[0-9]{6}-[0-9a-f]{8}$/.test(j.id)))return false;
    if(!j.config.scoring)return true;
    const dims=jobGeometry(j).shape.slice().sort((a,b)=>b-a);
    return dims[0]<=16384&&dims[0]*dims[1]<=8000000;
  }
  function rawLabel(j,arm) {
    const n=j.live?.photons||(!j.config.adaptive?perPacket(j.config)*j.config.packets:null);
    return arm.toUpperCase()+' · '+(n?photonText(n):'按误差停止')+' · '+(j.started||j.id).slice(5);
  }
  const rawH={xy:0,xz:0,yz:1},rawV={xy:1,xz:2,yz:2},rawN={xy:2,xz:1,yz:0};
  function rawDims(g,axis){return axis==='xy'?[g.shape[0],g.shape[1]]:axis==='xz'?[g.shape[0],g.shape[2]]:[g.shape[1],g.shape[2]];}
  function rawMm(g,a,i){
    if(!g.bounds)return -g.half[a]+(i+0.5)*g.spacing[a];
    const lo=g.bounds[a][0]+i*g.spacing[a];
    return (lo+Math.min(lo+g.spacing[a],g.bounds[a][1]))/2;
  }
  function rawNote(g){
    return '两图使用同一色标和'+(g.native?'原始体素读数（'+g.spacing.join(' × ')+' 毫米）':'原始 1 毫米读数')+
      '。叠加图的低剂量颜色会淡化，纯剂量图保留深蓝底色。粉色只标记靶内恰好为零的格子。点击图像可看读数，色标上限只影响颜色。';
  }
  function jobGeometry(job){
    const entry=(getState().cases||[]).find(x=>x.id===job?.config?.case_id);
    const g=geometryOf(entry||null),spec=job?.config?.scoring?.grid;
    if(!spec)return g;
    const {shape}=gridCost(g,spec),bounds=spec.bounds_rel_mm||g.half.map(h=>[-h,h]);
    return {...g,shape,bounds,spacing:gridSpacing(g,spec),half:bounds.map(pair=>-pair[0])};
  }
  function rawVoxel(s){
    const {x,y,z,axis}=s,nz=s.geom.shape[2];
    return ({xy:[x,y,z],xz:[x,z,nz-1-y],yz:[z,x,nz-1-y]})[axis];
  }
  function rawOpen(job){
    if(!canReadDose(job))return;
    const arm=job.config.engine==='cpu'?'cpu':'gpu';
    const peers=[{job,arm,overlay:true}];
    for(const other of [job,...getState().history.filter(o=>o.id!==job.id)]){
      if(!canReadDose(other)||other.config.case_id!==job.config.case_id||
        other.config.spectrum!==job.config.spectrum||
        JSON.stringify(other.config.scoring?.grid)!==JSON.stringify(job.config.scoring?.grid)||
        JSON.stringify(other.config.points)!==JSON.stringify(job.config.points))continue;
      for(const otherArm of other.config.engine==='pair'?['gpu','cpu']:[other.config.engine]){
        if(other.id!==job.id||otherArm!==arm)peers.push({job:other,arm:otherArm});
      }
    }
    const g=jobGeometry(job);
    const entry=(getState().cases||[]).find(x=>x.id===job.config.case_id);
    const z=Number.isFinite(entry?.z_mm)?entry.z_mm:0;
    const points=job.config.points;
    const i=points.reduce((best,p,j)=>Math.abs(p[2]-z)<Math.abs(points[best][2]-z)?j:best,0);
    const valid=points.map(p=>!g.bounds||p.every((x,a)=>x>=g.bounds[a][0]&&x<g.bounds[a][1]));
    rawSelection={job,arm,peers,geom:g,x:Math.floor(g.shape[0]/2),y:Math.floor(g.shape[1]/2),
                  axis:'xy',z:Math.floor(g.shape[2]/2)};
    $('rawAxis').value='xy';
    $('rawMax').value='0.18';
    $('rawZero').checked=false;
    $('rawOutline').checked=true;
    text('rawNote',rawNote(g));
    $('rawSlice').min='0';$('rawSlice').max=String(g.shape[2]-1);
    $('rawPeer').replaceChildren(...peers.map((p,j)=>new Option(j?rawLabel(p.job,p.arm):'本次 · CT 叠加',j)));
    $('rawSite').replaceChildren(...points.map((p,j)=>new Option('核心 '+(j+1),j)),new Option('自由切片','-1'));
    valid.forEach((ok,index)=>{$('rawSite').options[index].disabled=!ok});
    $('rawSite').value=String(valid[i]?i:valid.indexOf(true));
    openDialog('rawDialog');
    rawFocus();
  }
  function rawFocus(){
    const s=rawSelection,axis=$('rawAxis').value,g=s.geom,shape=g.shape,half=g.half,spacing=g.spacing;
    let ijk;
    if($('rawSite').value==='-1')ijk=rawVoxel(s);
    else ijk=s.job.config.points[+$('rawSite').value].map((v,a)=>clamp(Math.floor((v+half[a])/spacing[a]),0,shape[a]-1));
    const h=rawH[axis];
    s.x=clamp(ijk[h],0,shape[h]-1);
    s.y=axis==='xy'?clamp(ijk[1],0,shape[1]-1):clamp(shape[2]-1-ijk[2],0,shape[2]-1);
    const slice=ijk[rawN[axis]],slider=$('rawSlice');
    slider.min='0';slider.max=String(shape[rawN[axis]]-1);
    slider.value=clamp(slice,0,shape[rawN[axis]]-1);
    rawRead();
  }
  async function rawFetch(job,arm,axis,z,geom) {
    const key=job.id+'/'+axis+'/'+z;
    let data=rawCache.get(key);
    const dual=job.config.engine==='pair';
    const [W,H]=rawDims(geom,axis),P=W*H,stride=4+4*(dual?2:1);
    if(!data){
      const url=safeLocal('results/'+job.id+'/plane/'+(job.config.scoring?'raw-':'')+axis+'/'+z);
      if(!url||!window.DecompressionStream)throw Error();
      const reply=await fetch(url,{cache:'no-store',redirect:'error',headers:{'X-Lattice':'1'}});
      if(!reply.ok)throw Error();
      data=await new Response(reply.body.pipeThrough(new DecompressionStream('deflate'))).arrayBuffer();
      if(data.byteLength!==stride*P&&data.byteLength!==(stride+5)*P)throw Error();
      if(rawCache.size>=12)rawCache.delete(rawCache.keys().next().value);
      if($('rawDialog').open)rawCache.set(key,data);
    }
    return {dose:new Float32Array(data,(dual&&arm==='cpu'?8:4)*P,P),
            target:new Uint8Array(data,3*P,P),ct:new Int16Array(data,0,P),mat:new Uint8Array(data,2*P,P)};
  }
  async function rawRead(wait=0){
    const seq=++rawSerial,s=rawSelection,axis=$('rawAxis').value,z=+$('rawSlice').value;
    const peer=s.peers[+$('rawPeer').value];
    s.axis=axis;s.z=z;
    clearTimeout(rawTimer);
    rawFrames=null;
    const g=s.geom,shape=g.shape,normal=rawN[axis],[W,H]=rawDims(g,axis);
    for(const c of rawMaps){
      if(c.width!==W)c.width=W;if(c.height!==H)c.height=H;
      c.style.aspectRatio=W+' / '+H;
      c.getContext('2d').clearRect(0,0,W,H);
    }
    const box=$('rawDialog').querySelector('.raw-maps');
    box.setAttribute('aria-busy','true');
    text('rawValue','点击图像或用方向键查看原始读数');
    text('rawLeftCount','');text('rawRightCount','');
    text('rawCoord',({xy:'Z',xz:'Y',yz:'X'})[axis]+' = '+num(rawMm(g,normal,z),4)+' mm');
    text('rawLeftName',rawLabel(s.job,s.arm));
    text('rawRightName',peer.overlay?'同一张剂量图 · CT 叠加':rawLabel(peer.job,peer.arm));
    $('rawBack').disabled=z<=0;$('rawForward').disabled=z>=shape[normal]-1;
    text('rawStatus','正在读取已保存的切片，首次打开会核对结果文件…');
    rawTimer=setTimeout(async()=>{
      try{
        const a=await rawFetch(s.job,s.arm,axis,z,g);
        if(seq!==rawSerial)return;
        const b=peer.overlay?a:await rawFetch(peer.job,peer.arm,axis,z,g);
        if(seq!==rawSerial)return;
        if(a!==b&&a.target.some((v,i)=>v!==b.target[i]||a.ct[i]!==b.ct[i]))throw Error();
        rawFrames=[a,b];
        text('rawStatus',peer.overlay?'':'同层、同色标的独立读图。跨任务画面只用于观察分布。');
        rawPaint();
      }catch{
        if(seq===rawSerial)text('rawStatus','未能核对并加载同一切片，请检查本机工作台和原始记录。');
      }finally{if(seq===rawSerial)box.setAttribute('aria-busy','false')}
    },wait);
  }
  function rawPaint(){
    if(!rawFrames)return;
    const high=+$('rawMax').value,mark=$('rawZero').checked;
    text('rawPeak',String(high));
    const g=rawSelection.geom,[W,H]=rawDims(g,rawSelection.axis),P=W*H;
    rawFrames.forEach(({dose,ct,target},panel)=>{
      const overlay=panel===1&&$('rawPeer').value==='0',outline=$('rawOutline').checked;
      const ctx=rawMaps[panel].getContext('2d'),im=ctx.createImageData(W,H),rgb=im.data;
      let zero=0,n=0;
      for(let k=0;k<P;k++){
        const d=dose[k],t=clamp(d/high,0,1);
        const gray=clamp((ct[k]+230)/530,0,1)*219+10;
        const opacity=overlay?0.84*Math.min(1,t*14):1;
        const col=rawLut[Math.round(t*1023)],i=4*k;
        for(let c=0;c<3;c++)rgb[i+c]=gray+opacity*(col[c]-gray);
        rgb[i+3]=255;
        if(!target[k])continue;
        n++;
        const r=Math.floor(k/W),c=k%W;
        if(outline&&((c===0||!target[k-1])||(c===W-1||!target[k+1])||(r===0||!target[k-W])||(r===H-1||!target[k+W]))){
          rgb[i]=66;rgb[i+1]=237;rgb[i+2]=211;
        }
        if(d===0){
          zero++;
          if(mark){rgb[i]=255;rgb[i+1]=57;rgb[i+2]=198}
        }
      }
      ctx.putImageData(im,0,0);
      text(panel?'rawRightCount':'rawLeftCount',n?'本层靶内零值 '+fmt.format(zero)+' / '+fmt.format(n)+' 格':'当前层没有靶区');
    });
    rawShow();
  }
  function rawShow(){
    if(!rawFrames)return;
    const s=rawSelection,g=s.geom,[W,H]=rawDims(g,s.axis),{x,y}=s,i=y*W+x;
    const ijk=rawVoxel(s),xyz=ijk.map((v,a)=>num(rawMm(g,a,v),4));
    for(const c of rawMaps){
      const dot=c.nextElementSibling;
      dot.style.left=(x+.5)/W*100+'%';dot.style.top=(y+.5)/H*100+'%';
    }
    const vals=rawFrames.map(f=>f.dose[i]===0?'0（零值）':f.dose[i].toPrecision(6));
    text('rawValue','坐标 ('+xyz.join(', ')+') mm　'+(rawFrames[0].target[i]?'靶内':'靶外')+'　左图 '+vals[0]+'　右图 '+vals[1]);
  }
  for(const c of rawMaps){
    c.onpointerdown=c.onpointermove=e=>{
      if(!rawFrames||e.type==='pointermove'&&e.pointerType==='touch')return;
      const r=c.getBoundingClientRect(),[W,H]=rawDims(rawSelection.geom,rawSelection.axis);
      rawSelection.x=clamp(Math.floor(W*(e.clientX-r.left)/r.width),0,W-1);
      rawSelection.y=clamp(Math.floor(H*(e.clientY-r.top)/r.height),0,H-1);
      rawShow();
    };
    c.onkeydown=e=>{
      const d={ArrowLeft:[-1,0],ArrowRight:[1,0],ArrowUp:[0,-1],ArrowDown:[0,1]}[e.key];
      if(!d||!rawFrames)return;
      e.preventDefault();
      const [W,H]=rawDims(rawSelection.geom,rawSelection.axis);
      rawSelection.x=clamp(rawSelection.x+d[0],0,W-1);
      rawSelection.y=clamp(rawSelection.y+d[1],0,H-1);rawShow();
    };
  }
  bind('rawDialog','close',()=>{clearTimeout(rawTimer);rawSerial++;rawFrames=null;rawSelection=null;rawCache.clear();
    for(const c of rawMaps)c.getContext('2d').clearRect(0,0,c.width,c.height);
  });
  for(const name of ['rawZero','rawOutline','rawMax'])bind(name,'change',rawPaint);
  bind('rawAxis','change',rawFocus);
  bind('rawSite','change',()=>{if($('rawSite').value!=='-1')rawFocus()});
  bind('rawPeer','change',()=>rawRead());
  bind('rawSlice','input',()=>{$('rawSite').value='-1';rawRead(125)});
  for(const [key,step] of [['rawBack',-1],['rawForward',1]])click(key,()=>{
    $('rawSlice').value=+$('rawSlice').value+step;$('rawSite').value='-1';rawRead(75);
  });
  return {canReadDose, rawOpen};
};
