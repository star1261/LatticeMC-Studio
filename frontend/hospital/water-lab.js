'use strict';
// The browser sends an imported reference and a selection only. Display
// interpolation never feeds coordinates or energies to the particle source.
window.WaterLab=(()=>{
const el=k=>document.getElementById('wl'+k), dialog=document.getElementById('waterLab');
const text=(k,v)=>el(k).textContent=v;
const fmt=(n,d=2)=>Number(n.toFixed(d)).toLocaleString('zh-CN',{maximumFractionDigits:d});
const fill=(k,list,fn)=>el(k).replaceChildren(...list.map((v,i)=>new Option(fn(v,i),i)));
const show=(k,on)=>el(k).hidden=!on;
const engine=k=>({gpu:'GPU',cpu:'Geant4',both:'双端'})[k];
const scope=n=>n==null?'整组':'射束 '+n;
const groupName=(p,g,b)=>[p?'合成示例':'医院计划','组 '+g,scope(b)].join(' · ');
const lockable=['Beam','Spectrum','Engine','Photons','Seed'];
let request, session;
function reportError(e){
  text('Error',e.message||'本机请求未完成。');show('Error',true);
}
function on(k,kind,fn){el(k).addEventListener(kind,()=>session?.invoke(fn));}
function lerp(a,b,t){
  const f={positions:{}};
  for(const k of ['gantry','collimator','couch'])f[k]=(a[k]+a[k+'_delta']*t+360)%360;
  for(const [name,row] of Object.entries(a.positions))
    f.positions[name]=row.map((v,i)=>v+(b.positions[name][i]-v)*t);
  return f;
}
function orbit(angle,delta,on){
  const g=el('Orbit').getContext('2d');
  g.clearRect(0,0,172,172);g.save();g.translate(86,86);
  g.strokeStyle='#c9d6dc';g.lineWidth=2.5;g.beginPath();g.arc(0,0,63,0,2*Math.PI);g.stroke();
  g.fillStyle='#345368';g.textAlign='center';g.font='19px system-ui';g.fillText('0°',0,-68);
  g.fillStyle='#d9eeef';g.fillRect(-24,-24,48,48);
  g.rotate(angle*Math.PI/180);
  g.strokeStyle=g.fillStyle=on?'#007871':'#a16b0c';
  g.fillRect(-12,-70,24,15);g.beginPath();g.moveTo(0,-55);g.lineTo(0,0);g.stroke();
  g.beginPath();g.arc(0,0,4.5,0,2*Math.PI);g.fill();
  if(delta){
    g.scale(Math.sign(delta),1);g.beginPath();g.arc(0,0,63,-1.25,-.53);g.stroke();
    g.beginPath();g.moveTo(60,-24);g.lineTo(48,-32);g.lineTo(60,-38);g.closePath();g.fill();
  }
  g.restore();
}
function scale(canvas){
  const ratio=Math.min(2,devicePixelRatio||1);
  const w=canvas.clientWidth,h=canvas.clientHeight;
  if(!w||!h)return null;
  if(canvas.width!==Math.round(w*ratio))canvas.width=Math.round(w*ratio);
  if(canvas.height!==Math.round(h*ratio))canvas.height=Math.round(h*ratio);
  const g=canvas.getContext('2d');
  g.setTransform(ratio,0,0,ratio,0,0);g.clearRect(0,0,w,h);
  return [g,w,h];
}
function download(data,name,type){
  const a=document.createElement('a'),url=URL.createObjectURL(new Blob([data],{type}));
  a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),10000);
}
const palette=[[7,20,33],[21,69,144],[0,170,166],[242,227,107],[255,112,55],[255,246,231]];
const colors=Array.from({length:256},(_,i)=>{
  const t=i/255*5,k=Math.min(4,Math.floor(t));
  return palette[k].map((x,c)=>Math.round(x+(palette[k+1][c]-x)*(t-k)));
});
const axes=[[0,1,2],[0,2,1],[1,2,0]];
const panes=[...el('Slices').children].map(p=>[p.querySelector('canvas'),p.querySelector('input')]);
const clamp=(x,n)=>Math.max(0,Math.min(n-1,Math.floor(x)));
class Session{
  constructor(){
    this.req=0;this.out=0;this.pollId=0;this.historyId=0;this.status=null;this.coords=[60,60,60];
    this.row=null;this.map=null;this.submitting=false;
    this.timer=null;this.beams=[];this.view=[];this.noPlan=false;
    for(const k of ['Plan','Group','Beam','View','Photons'])el(k).replaceChildren();
    this.reset();this.tab(false);
    text('Status','正在核对计划…');show('Error',false);show('Cancel',false);show('Progress',false);
    el('Run').disabled=el('Play').disabled=true;
    this.clearResult();el('History').replaceChildren(new Option('水箱记录',''));
  }
  current(){return session===this&&dialog.open;}
  async invoke(fn){try{await fn(this);}catch(e){if(this.current())reportError(e);}}
  api(action,data={},binary=false){return request('linac',{action,...data},binary);}
  async open(caseId,selected,group,beam){
    this.refs=[{demo:true}];
    const labels=['合成示例 · 三种射束'];
    if(caseId){
      const catalog=await request('hospital',{action:'catalog',case_id:caseId});
      if(!this.current())return;
      catalog.plans.forEach((p,i)=>{
        if(!p.controls)return;
        this.refs.push({case_id:caseId,bundle:p.bundle,plan:p.plan});
        labels.push('医院计划 '+(i+1)+' · '+p.beams+' 束');
      });
    }
    if(!labels.length){this.noPlan=true;this.controls();return;}
    fill('Plan',labels,v=>v);
    const ix=selected?this.refs.findIndex(p=>p.bundle===selected.bundle&&p.plan===selected.plan):Math.min(1,this.refs.length-1);
    if(ix<0)throw Error('当前计划已改变，请重新选择。');
    el('Plan').value=ix;
    await this.load(group,beam);
  }
  async history(){
    const version=++this.historyId;
    const {history}=await this.api('history');
    if(!this.current()||version!==this.historyId)return;
    const select=el('History'),id=select.value;
    select.replaceChildren(new Option('水箱记录 · '+history.length,''),
      ...history.map(h=>new Option(h.id.slice(4,15)+' · #'+h.id.slice(-8)+' · '+groupName(h.demo,h.group,h.beam)+' · '+
      engine(h.engine)+' · '+fmt(h.photons/1e4)+' 万',h.id)));
    select.value=id;
    if(id&&select.value!==id){
      ++this.out;this.clearResult();this.tab(false);
      throw Error('所选水箱记录已不可用，请重新选择。');
    }
  }
  reset(){
    this.stop();this.delivery=null;this.beam=null;
    el('Run').disabled=true;el('Play').disabled=true;
    for(const k of ['Head','Exposure','Angles','Segment','Point','Hint','MU','Area','Active','Off'])text(k,'—');
    for(const k of ['Field','Weights'])scale(el(k));
    el('Orbit').getContext('2d').clearRect(0,0,172,172);
    show('Error',false);
  }
  async load(group,beam){
    if(!el('Plan').options.length)return;
    const epoch=++this.req;this.reset();this.plan=null;this.beams=[];this.view=[];
    el('Group').replaceChildren();el('Beam').replaceChildren();el('View').replaceChildren();
    this.controls();
    const ref=this.ref=this.refs[Number(el('Plan').value)];
    let p;
    try{p=await this.api('plan',{ref});}
    catch(e){if(epoch===this.req)throw e;return;}
    if(!this.current()||epoch!==this.req)return;
    this.plan=p;
    const last=Number(el('Photons').value);
    el('Photons').replaceChildren(...p.photons.map(n=>new Option(fmt(n/10000)+' 万',n)));
    el('Photons').value=p.photons.includes(last)?last:960000;
    fill('Group',p.groups,g=>'组 '+g.no+' · '+(g.fractions??'未标注')+' 次');
    if(!p.groups.length)throw Error('未找到分次组，无法分配机器跳数。');
    el('Group').value=Math.max(0,p.groups.findIndex(g=>g.no===group));
    await this.group(beam);
  }
  async group(beam){
    const group=this.plan?.groups[Number(el('Group').value)];
    if(!group)return;
    this.reset();++this.req;this.groupNo=group.no;
    this.beams=this.plan.beams.filter(b=>Object.hasOwn(group.metersets,b.no));
    el('Beam').replaceChildren(new Option('整组 · '+this.beams.length+' 束',''),
      ...this.beams.map(b=>new Option('射束 '+b.no+' · '+b.kind+' · '+(group.metersets[b.no]??'—')+' MU',b.no)));
    if(!this.beams.length){
      this.view=[];el('View').replaceChildren();this.controls();
      throw Error('所选分次组没有可回放的治疗束。');
    }
    if(beam!==undefined&&this.beams.some(b=>b.no===beam))el('Beam').value=beam;
    else if(this.plan.demo)el('Beam').value=this.beams[0].no;
    await this.preview(true);
  }
  async preview(auto){
    if(!this.beams.length)return;
    const epoch=++this.req;this.reset();
    const beam=el('Beam').value===''?null:Number(el('Beam').value);
    this.view=this.beams.filter(b=>beam===null||beam===b.no);
    fill('View',this.view,b=>'射束 '+b.no+' · '+b.kind);
    if(!this.view.length)throw Error('请选择有效的射束。');
    if(auto){
      const modes=this.view.map(b=>b.source_hints?.fluence);
      el('Spectrum').value=modes.includes('fff')?'6fff':'6mv';
    }
    this.selection={ref:this.ref,plan_sha:this.plan.plan_sha,group:this.groupNo,beam,spectrum:el('Spectrum').value};
    this.choose();this.controls();
    let d,reference;
    try{({delivery:d,reference}=await this.api('preview',this.selection));}
    catch(e){if(epoch===this.req)throw e;return;}
    if(!this.current()||epoch!==this.req)return;
    this.delivery=d;
    text('MU',fmt(d.mu,3));text('Area',fmt(d.mu_mm2/d.mu/100)+' cm²');
    text('Active',d.segments.length-d.no_mu);text('Off',d.no_mu);
    const hints=['每分次按 MU 和开口面积分配光子。'];
    if(d.beams.some(b=>b.fluence==='unknown'))hints.push('束流模式未知，请核对虚拟能谱。');
    if(d.beams.some(b=>b.mu_mm2===0))hints.push('有全程闭合的射束，不产生透射光子。');
    if(d.excluded)hints.push('已排除 '+d.excluded+' 条非治疗束。');
    const doses=reference?.doses||[];
    if(doses.length){
      const states=new Set(doses.map(e=>e.state));
      const status=states.has('matched')?'范围相符，体模不同':
        states.has('medium')?'介质不符或未注明':states.has('unit')?'单位不符':
        states.has('correction')?'校正项不明':states.has('unverified')?'引用待核实':'分次或射束范围不同';
      hints.push('医院剂量 · '+status+'，仅供查看。');
    }
    text('Hint',hints.join(' '));
    this.choose();this.controls();
  }
  choose(){
    this.stop();
    const b=this.beam=this.view[Number(el('View').value)];
    if(!b)return;
    this.span=HospitalField.extent(b);
    this.parts=this.delivery?.segments.filter(s=>s.beam===b.no)||[];
    this.maxPart=Math.max(1,...this.parts.map(s=>s.mu_mm2));
    const mlc=Object.keys(b.devices).find(k=>k.startsWith('MLC'));
    text('Head','SAD '+fmt(b.sad_mm)+' mm · '+(mlc?mlc+' '+b.devices[mlc].pairs+' 对':'仅铅门')+
      '\n'+b.frames.length+' 控制点 · 行程 '+fmt(b.travel_deg)+'°');
    el('Slider').max=b.frames.length-1;el('Slider').value=0;
    el('Play').disabled=!this.delivery;
    this.draw();
  }
  draw(){
    const b=this.beam,s=scale(el('Field'));
    if(!b||!s||this.resultTab)return;
    const x=Number(el('Slider').value),i=Math.min(b.frames.length-2,Math.floor(x));
    const a=b.frames[i],end=b.frames[i+1],f=lerp(a,end,x-i);
    const part=this.parts[i],active=a.step>0;
    HospitalField.field(...s,b,f,this.span);
    text('Point','CP '+i+' → '+(i+1)+' · '+fmt(100*(x-i),0)+'%');
    orbit(f.gantry,a.gantry_delta,active);
    text('Exposure',(!active?'停束移位 · ':part&&part.mu_mm2===0?'全闭合 · ':'')+'机架 '+fmt(f.gantry,1)+'°');
    el('Exposure').dataset.off=String(!active);
    text('Angles','准直器 '+fmt(f.collimator,1)+'° · 床 '+fmt(f.couch,1)+'°');
    if(!part)return;
    text('Segment',fmt(part.mu,3)+' MU · '+fmt(100*part.mu_mm2/this.delivery.mu_mm2,3)+'%');
    const chart=scale(el('Weights'));if(!chart)return;
    const [g,w,h]=chart,step=(w-28)/this.parts.length;
    this.parts.forEach((p,j)=>{
      g.fillStyle=i===j?'#ffb660':p.mu_mm2?'#3aafa8':'#5c7486';
      const bar=Math.max(2,p.mu_mm2/this.maxPart*(h-2));
      g.fillRect(14+j*step,h-bar,Math.max(.5,step-2),bar);
    });
    g.fillStyle='#fff';g.fillRect(14+step*x-1,0,1.5,h);
  }
  play(){
    if(this.raf){this.stop();return;}
    const s=el('Slider'),n=Number(s.max),start=Number(s.value)>=n?0:Number(s.value);
    const speed=Math.max(1.6,n/24),t0=performance.now();
    const move=now=>{
      if(!this.current()||this.resultTab)return this.stop();
      s.value=Math.min(n,start+(now-t0)*speed/1000);this.draw();
      if(Number(s.value)>=n)this.stop();else this.raf=requestAnimationFrame(move);
    };
    text('Play','暂停');this.raf=requestAnimationFrame(move);
  }
  stop(){cancelAnimationFrame(this.raf);this.raf=null;text('Play','播放');}
  controls(){
    const s=this.status,job=s?.task,busy=!!s?.busy||this.submitting;
    const canStart=this.delivery&&s?.ready&&!s.other&&!busy;
    el('Plan').disabled=busy||!el('Plan').options.length;
    el('Group').disabled=busy||!el('Group').options.length;
    for(const k of lockable)el(k).disabled=busy||!this.beams.length;
    el('View').disabled=!this.view.length;el('Slider').disabled=!this.beam;
    el('Run').disabled=!canStart;show('Run',!this.resultTab&&!busy);
    show('Cancel',!!s?.busy);el('Cancel').disabled=job?.state!=='running'||job.progress>=94;
    show('Progress',!!s?.busy);el('Progress').value=job?.progress||0;
    const label=this.submitting?'正在提交…':s?.busy?job.detail:
      this.noPlan&&!this.resultTab?'请先导入带控制点的 RTPLAN。仍可查看历史记录。':
      s?.other?'请先完成工作台当前任务':!s?.ready?'请先等计算环境就绪':
      job&&job.id===this.tracking?job.detail:'300 mm 水箱 · 仅研究用';
    text('Status',label+(job?.cleanup_warning?' '+job.cleanup_warning:''));
  }
  async poll(){
    const call=++this.pollId;
    const s=await this.api('status');
    if(!this.current()||call!==this.pollId)return;
    this.status=s;
    if(s.busy)this.tracking=s.task.id;
    this.controls();
    if(!s.busy&&s.task&&s.task.id===this.tracking&&s.task.id!==this.shown){
      this.shown=s.task.id;
      if(s.task.result){
        const seq=this.out;
        await this.history();
        if(this.current()&&seq===this.out)await this.result(s.task.result);
      }else if(s.task.state==='error')reportError(Error(s.task.detail));
    }
  }
  async run(){
    if(!this.delivery||!el('Seed').reportValidity())return;
    show('Error',false);this.stop();this.submitting=true;this.controls();
    try{
      const s=await this.api('start',{...this.selection,engine:el('Engine').value,
        photons:Number(el('Photons').value),seed:el('Seed').valueAsNumber});
      if(!this.current())return;
      this.status=s;this.tracking=s.task.id;
    }finally{
      this.submitting=false;if(this.current())this.controls();
    }
    await this.poll();
  }
  tab(result){
    this.stop();this.resultTab=result;
    el('SourceTab').setAttribute('aria-pressed',String(!result));
    el('ResultTab').setAttribute('aria-pressed',String(result));
    show('Source',!result);show('Results',result);
    if(!result){
      if(!this.row)++this.out;
      this.draw();el('History').value='';
    }
    else if(this.row)el('History').value=this.row.id;
    this.controls();
  }
  clearGrid(){
    this.map=null;this.mapArm=null;
    el('Profiles').disabled=el('Grid').disabled=true;
    for(const [c] of panes)c.getContext('2d').clearRect(0,0,c.width,c.height);
    text('Peak','');text('Value','');
  }
  clearResult(){
    this.row=null;this.clearGrid();
    for(const k of ['Arm','ResultTab','Json','Csv'])el(k).disabled=true;
    el('Arm').replaceChildren();el('Output').replaceChildren();
    text('Name','');text('Diff','');
  }
  selectedResult(){
    return this.resultTab&&this.row&&this.row.id===el('History').value;
  }
  selectedGrid(){
    return this.selectedResult()&&this.map&&this.mapArm===el('Arm').value;
  }
  async result(id){
    if(!id)return this.tab(false);
    const seq=++this.out;
    // Invalidate the previous report before awaiting the new selection.
    this.clearResult();show('Error',false);
    el('History').value=id;this.tab(true);text('Name','正在核对水箱报告…');
    let r;
    try{
      if(el('History').value!==id)throw Error('所选水箱记录已不可用，请重新选择。');
      ({report:r}=await this.api('report',{id}));
      if(!this.current()||seq!==this.out)return;
      if(r?.id!==id)throw Error('水箱报告与所选记录不一致，请重新选择。');
    }catch(e){
      if(!this.current()||seq!==this.out)return;
      this.clearResult();this.tab(false);throw e;
    }
    this.row=r;show('Error',false);
    text('Name',groupName(r.identity.demo,r.delivery.group,r.delivery.beam)+' · '+
         (r.request.spectrum==='6fff'?'6 MV FFF':'6 MV')+' · '+fmt(r.request.photons)+' 光子');
    el('Arm').replaceChildren(...Object.keys(r.results).map(k=>new Option(engine(k),k)));
    if(r.results.gpu)el('Arm').value='gpu';
    text('Diff',r.results.gpu&&r.results.cpu?'同源对照 · 全水箱总能量差 (GPU − Geant4) / Geant4 为 '+
      fmt(100*(r.results.gpu.deposit_mev/r.results.cpu.deposit_mev-1),4)+'%':'');
    for(const k of ['Arm','ResultTab','Json','Csv'])el(k).disabled=false;
    this.tab(true);
    this.coords=[60,60,60];await this.volume();
  }
  async volume(){
    if(!this.selectedResult())return;
    const r=this.row,k=el('Arm').value,m=r.results[k],seq=++this.out;
    this.clearGrid();show('Error',false);
    text('Value','正在核对三维数据…');
    el('Output').replaceChildren(...[
      ['全水箱沉积',fmt(m.deposit_mev,1)+' MeV'],
      ['平均每个透射光子',fmt(m.kev_per_transmitted,3)+' keV'],
      ['总能量相对标准误',m.total_rse==null?'批次不足':fmt(m.total_rse*100,3)+'%'],
      ['输运与回传',fmt(m.transport_s,3)+' s']
    ].map(([a,b])=>{
      const item=document.createElement('div'),label=document.createElement('small'),val=document.createElement('b');
      label.textContent=a;val.textContent=b;item.append(label,val);return item;
    }));
    try{
      const raw=await this.api('volume',{id:r.id,arm:k},true);
      if(!this.current()||this.out!==seq)return;
      const hash=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',raw)),x=>x.toString(16).padStart(2,'0')).join('');
      if(!this.current()||this.out!==seq)return;
      if(hash!==m.grid_sha256||raw.byteLength!==8*r.grid.n**3)throw Error('三维计分文件与报告不一致。');
      this.map=new Float64Array(raw);this.mapArm=k;
    }catch(e){
      if(!this.current()||this.out!==seq)return;
      text('Value','三维数据未载入');throw e;
    }
    this.peak=Math.max(...Object.values(r.results).map(x=>x.peak_mev));
    text('Peak',fmt(this.peak,3)+' MeV');
    el('Profiles').disabled=el('Grid').disabled=false;this.drawSlices();
  }
  drawSlices(){
    if(!this.map)return;
    const n=this.row.grid.n,a=this.coords;
    const value=([x,y,z])=>this.map[(x*n+y)*n+z];
    const xyz=a.map(i=>fmt((i+.5)*300/n-150)).join(' / ');
    text('Value','XYZ '+xyz+' mm · '+fmt(value(a),5)+' MeV');
    panes.forEach(([c,slider],i)=>{
      const [u,v,z]=axes[i],pixel=[...a],g=c.getContext('2d');
      const tmp=document.createElement('canvas');tmp.width=tmp.height=n;
      const t=tmp.getContext('2d'),im=t.createImageData(n,n);
      for(let y=0;y<n;y++){
        pixel[v]=i?n-1-y:y;
        for(let x=0;x<n;x++){
          pixel[u]=x;
          const q=(x+n*y)*4,C=colors[Math.min(255,Math.round(255*value(pixel)/this.peak))];
          im.data[q]=C[0];im.data[q+1]=C[1];im.data[q+2]=C[2];im.data[q+3]=255;
        }
      }
      t.putImageData(im,0,0);g.imageSmoothingEnabled=false;g.drawImage(tmp,0,0,c.width,c.height);
      slider.value=a[z];const x=(a[u]+.5)*c.width/n,y=((i?n-1-a[v]:a[v])+.5)*c.height/n;
      g.strokeStyle='#f5fcffb0';g.lineWidth=1.5;g.setLineDash([6,5]);
      g.beginPath();g.moveTo(0,y);g.lineTo(c.width,y);g.moveTo(x,0);g.lineTo(x,c.height);g.stroke();
      g.fillStyle='#fff';g.font='18px system-ui';g.textAlign='center';
      g.fillText(i?'S':'A',240,24);g.fillText(i?'I':'P',240,472);
      g.fillText(i===2?'A':'R',14,240);g.fillText(i===2?'P':'L',466,240);
    });
  }
  export(kind){
    if(!this.selectedResult())return;
    const r=this.row,base='water-'+r.id;
    if(kind==='grid'&&this.selectedGrid())download(this.map,base+'-'+this.mapArm+'-MeV.f64','application/octet-stream');
    if(kind==='json')download(JSON.stringify(r,null,2),base+'.json','application/json');
    if(kind==='csv'){
      const rows=['beam,cp_from,cp_to,gantry_start_deg,gantry_delta_deg,mu,mean_area_mm2,mu_mm2,expected_fraction,photons'];
      r.delivery.segments.forEach((s,i)=>rows.push([s.beam,s.cp,s.cp+1,s.gantry,s.delta,s.mu,s.area_mm2,s.mu_mm2,
        s.mu_mm2/r.delivery.mu_mm2,r.counts[i]].join(',')));
      download(rows.join('\r\n')+'\r\n',base+'-segments.csv','text/csv');
    }
  }
}
function open(caseId,selected,group,beam){
  if(dialog.open)return;
  dialog.showModal();session=new Session();
  session.invoke(s=>s.open(caseId,selected,group,beam));
  session.invoke(s=>s.history());
  session.invoke(s=>s.poll());
  session.timer=setInterval(()=>session?.invoke(s=>s.poll()),1000);
}
function bind(handler){
  request=handler;
  window.HeadReview.bind(handler);
  window.WaterProfiles.bind(handler,download);
  on('Profiles','click',s=>{if(s.selectedGrid())window.WaterProfiles.open(s.row,s.mapArm);});
  dialog.addEventListener('close',()=>{
    if(session){session.stop();clearInterval(session.timer);session=null;}
  });
  on('Close','click',()=>dialog.close());
  on('Plan','change',s=>s.load());on('Group','change',s=>s.group());
  on('Beam','change',s=>s.preview(true));on('View','change',s=>s.choose());
  on('Spectrum','change',s=>s.preview(false));on('Play','click',s=>s.play());
  on('Slider','input',s=>{s.stop();s.draw();});
  el('Weights').onclick=e=>{
    if(!session?.beam)return;
    session.stop();el('Slider').value=(e.offsetX-14)/(el('Weights').clientWidth-28)*Number(el('Slider').max);
    session.draw();
  };
  on('Run','click',s=>s.run());on('Cancel','click',async s=>{
    if(s.status?.busy){await s.api('cancel',{id:s.status.task.id});await s.poll();}
  });
  on('History','change',s=>s.result(el('History').value));
  on('SourceTab','click',s=>s.tab(false));on('ResultTab','click',s=>s.tab(true));
  on('Arm','change',s=>s.volume());
  for(const k of ['Grid','Json','Csv'])on(k,'click',s=>s.export(k.toLowerCase()));
  new ResizeObserver(()=>session?.draw()).observe(el('Field'));
  panes.forEach(([c,slider],i)=>{
    const [u,v,z]=axes[i];
    slider.oninput=()=>{if(session?.map){session.coords[z]=Number(slider.value);session.drawSlices();}};
    c.addEventListener('wheel',e=>{
      if(!session?.map)return;e.preventDefault();
      session.coords[z]=clamp(session.coords[z]+Math.sign(e.deltaY),session.row.grid.n);session.drawSlices();
    },{passive:false});
    c.onclick=e=>{
      if(!session?.map)return;
      const n=session.row.grid.n,a=session.coords;
      a[u]=clamp(n*e.offsetX/c.clientWidth,n);
      const y=clamp(n*e.offsetY/c.clientHeight,n);a[v]=i?n-1-y:y;session.drawSlices();
    };
  });
}
return {open,bind};
})();
