'use strict';
// A read-only view on the board's existing CT and ROI buffers. A hospital
// plan never replaces the draft. The water lab accepts a reference only.
(()=>{
const el=id=>document.getElementById(id),$=name=>el('rt'+name);
const txt=(name,value)=>{$(name).textContent=value;};
const fmt=x=>Number.isFinite(x)?Number(x.toFixed(3)):'—';
const unit=d=>d.unit==='GY'?'Gy':'相对值';
function studyLabel(j){
  const grid=Array.isArray(j.grid)?j.grid.join('×')+' mm':'原生网格';
  const plan=j.name+(j.revision?' v'+j.revision:'');
  return [j.arm.toUpperCase(),'#'+j.id.slice(-8),'种子 '+j.seed,plan,j.balls+' 球',grid,j.id.slice(0,15)].join(' · ');
}
const select=(name,arr,fn)=>{
  $(name).replaceChildren(...arr.map((x,i)=>new Option(fn(x,i),i)));
};
const hide=(name,off)=>{$(name).hidden=!!off;};
const label3=()=>el('lpView3').parentNode.querySelector('.lp-tile-name');
// Shared plan, dose and chart sections stay live as the operator navigates.
function installReviewNav(){
  const scroller=$('Panel').querySelector('.rt-scroll'),nav=document.createElement('nav');
  nav.className='rt-nav';nav.hidden=true;
  nav.setAttribute('aria-label','医院计划分区');
  const groups=[
    [$('Selector'),'RTPLAN','计划与控制点'],
    [$('DoseSection'),'RTDOSE','剂量网格与叠加'],
    [$('Analysis'),'剂量分析','DVH 与剖面']
  ];
  let requested=null;
  function mark(){
    if(nav.hidden)return;
    const y=scroller.scrollTop,end=scroller.scrollHeight-scroller.clientHeight;
    // Two targets can share the last scroll position on a tall monitor.
    if(requested&&(requested.hidden||Math.abs(y-Math.min(end,requested.offsetTop))>1))requested=null;
    let current=requested;
    if(!current){
      for(const [part] of groups)if(!part.hidden&&(part.offsetTop<=y+1||y>=end-1))current=part;
    }
    groups.forEach(([part],i)=>{
      const button=nav.children[i];
      if(part===current)button.setAttribute('aria-current','location');
      else button.removeAttribute('aria-current');
    });
  }
  for(const [part,label,title] of groups){
    const button=document.createElement('button');
    button.type='button';button.textContent=label;button.title=title;
    button.setAttribute('aria-controls',part.id);
    part.setAttribute('role','group');part.setAttribute('aria-label',title);part.tabIndex=-1;
    button.onclick=()=>{
      if(part.hidden)return;
      requested=part;part.focus({preventScroll:true});
      scroller.scrollTop=part.offsetTop;mark();
    };
    nav.append(button);
  }
  scroller.before(nav,$('Notice'));
  scroller.addEventListener('scroll',mark,{passive:true});
  // Schedule layout changes outside resize delivery to avoid a feedback loop.
  let pending=false;
  function update(){
    pending=false;
    let last=null;
    groups.forEach(([part],i)=>{
      nav.children[i].disabled=part.hidden;
      if(!part.hidden)last=part;
    });
    if(!last||!scroller.clientHeight)requested=null;
    nav.hidden=!last||last===groups[0][0]||
      last.offsetTop+last.offsetHeight<=scroller.clientHeight+nav.offsetHeight+1;
    mark();
  }
  const resize=new ResizeObserver(()=>{
    if(!pending){pending=true;requestAnimationFrame(update);}
  });
  resize.observe(scroller);
  for(const part of scroller.children)resize.observe(part);
}
installReviewNav();

async function verify(info,raw){
  const sha=await crypto.subtle.digest('SHA-256',raw);
  if(Array.from(new Uint8Array(sha),x=>x.toString(16).padStart(2,'0')).join('')!==info.sha)
    throw Error('剂量数据摘要有误。');
}
const scope={PLAN:'全计划',FRACTION:'分次组全程',FRACTION_SESSION:'分次组单次',BEAM:'射束全程',
  BEAM_SESSION:'射束单次',CONTROL_POINT:'控制点区间',BRACHY:'近距离全程',BRACHY_SESSION:'近距离单次'};
function doseReference(d){
  const ref=d.reference;
  if(!ref)return '旧档 · 重新导入可核对分次与介质';
  const medium=({DOSE_TO_WATER:'水剂量',DOSE_TO_MEDIUM:'介质剂量',INVALID:'介质标记异常'})[ref.medium]||'介质未注明';
  if(!ref.verified)return '引用未核实 · 仅预览 · '+medium;
  const details=ref.groups.map(g=>{
    const count=ref.period==='course'?(g.fractions?g.fractions+' 次':'次数未注明'):ref.period==='session'?'单次':'区间';
    const beams=g.segments.length?g.segments.map(([b,i,j])=>'束 '+b+' CP '+i+'–'+j).join('、'):
      (g.beams.length<=3?'束 '+g.beams.join('、'):g.beams.length+' 束');
    return '组 '+g.no+' · '+count+' · '+beams;
  });
  return details.join(' / ')+' · '+medium;
}
let session=null,context=null,turn=0;
// Expanded CT hides the side panel. Mirror the current session only, without
// duplicating patient names or holding a reference to a closed CT or dose.
function installExpandedReview(){
  const workspace=el('workspace'),strip=document.createElement('div');
  strip.id='rtExpanded';strip.hidden=true;
  strip.setAttribute('role','group');strip.setAttribute('aria-label','医院计划核验状态');
  el('ctBoard').querySelector('.card-head').after(strip);
  function part(name,tag='span'){
    const node=document.createElement(tag);
    node.id='rtExpanded'+name;strip.append(node);
    return node;
  }
  const source=part('Source'),gate=part('Gate'),play=part('Play','button'),
        motion=part('Motion'),alerts=part('Alerts');
  play.type='button';
  play.onclick=()=>{
    if(!strip.hidden&&session?.cp&&!session.closed&&!session.opening)$('Play').click();
  };
  alerts.setAttribute('role','status');
  function show(node,text){
    if(node.textContent!==text)node.textContent=text;
    node.hidden=!text;
  }
  function clear(){
    strip.hidden=true;
    for(const child of strip.children)show(child,'');
    alerts.scrollTop=0;
  }
  function sync(){
    const s=session;
    if(!s||s.closed||s.view.disposed||s.view.hospital!==s||
       !workspace.classList.contains('rt-mode')||!workspace.classList.contains('expanded')){
      if(!strip.hidden)clear();
      return;
    }
    const info=s.hospital?.info,items=['只读',s.row?'RTPLAN '+($('Plan').selectedIndex+1):'医院计划'];
    const warnings=[$('Notice').hidden?'':$('Notice').textContent];
    if(s.comparing){
      const ref=s.studyRef;
      items.push('模拟剂量 '+ref.arm.toUpperCase()+' '+ref.id.slice(0,15),s.dose.unit+' 入射光子');
    }else if(info){
      items.push('医院 RTDOSE '+(s.ref.dose+1),scope[info.scope]||info.scope,s.dose.unit);
      if(!info.reference?.verified||info.reference.medium==='INVALID')warnings.push($('Reference').textContent);
    }else if(s.row){
      items.push(s.doseIssue?'剂量未载入':s.row.doses.length?'剂量读取中':'无剂量');
    }
    if(s.study)items.push('仅比较分布形状');
    else if(info&&!$('StudyInfo').hidden)warnings.push($('StudyInfo').textContent);
    if(s.cp&&!s.comparing&&!s.cp.projection)warnings.push('患者方向投影受限');
    if(s.opening&&!s.map)warnings.push($('Opening').textContent);
    show(source,items.join(' · '));
    show(gate,$('Gate').textContent);
    show(play,s.cp&&!s.opening?$('Play').textContent:'');
    const frame=s.opening?'累计开口 · 非剂量':$('Frame').textContent+' · '+$('Segment').textContent;
    show(motion,s.cp?(s.fractions?'组 '+s.fractions.no+' · ':'')+'束 '+s.beam.no+' · '+frame:'');
    const warning=warnings.filter(Boolean).join(' · ');
    if(alerts.textContent!==warning)alerts.scrollTop=0;
    show(alerts,warning);
    strip.hidden=false;
  }
  // Watch only state transitions and frame labels, never the image or cursor.
  const observer=new MutationObserver(sync);
  observer.observe(workspace,{attributes:true,attributeFilter:['class']});
  for(const name of ['Notice','Reference','DoseTitle','StudyInfo','Opening','Play','Frame','Segment']){
    observer.observe($(name),{childList:true,attributes:true,attributeFilter:['hidden']});
  }
  return clear;
}
const clearExpanded=installExpandedReview();
class Session{
  constructor(view,ct,request){
    this.ct=ct;this.view=view;this.request=request;
    this.state={selected:-1,owner:0,plan:{spheres:[]}};
    this.abort=new AbortController();
    this.epoch=0;this.change=0;this.studySerial=0;this.closed=false;
    this.openings=new Map();
    this.initial={p:view.cross.slice(),focus:view.focus.slice(),zoom:view.zoom};
    this.on('Close','click',close);
    this.on('Water','click',()=>{
      this.stop();
      if(this.plan&&this.beam)window.WaterLab.open(this.ct.id,this.ref,this.fractions?.no,this.beam.no);
    });
    this.on('Plan','change',()=>this.load());
    this.on('Group','change',()=>this.group());
    this.on('Beam','change',()=>this.choose());
    this.on('Dose','change',()=>this.grid());
    this.on('Study','change',()=>this.compare());
    this.on('ShowHospital','click',()=>this.layer(false));
    this.on('ShowStudy','click',()=>this.layer(true));
    this.on('Index','input',()=>this.move(Number($('Index').value)));
    this.on('Prev','click',()=>this.move(this.index-1));
    this.on('Next','click',()=>this.move(this.index+1));
    this.on('Play','click',()=>this.timer?this.stop():this.play());
    this.on('Speed','change',()=>{if(this.timer){this.stop();this.play();}});
    this.on('Iso','click',()=>this.center());
    this.on('Leaf','change',()=>this.details());
    this.on('Bank','change',()=>this.leaves());
    this.on('ExportBeam','click',()=>this.exportBeam());
    this.on('Axis','change',()=>view.redraw());
    this.on('Footprint','change',()=>view.redraw());
    this.on('Bev','change',()=>this.mode());
    for(const name of ['Opacity','Threshold','Lines'])this.on(name,'input',()=>this.palette());
    document.addEventListener('visibilitychange',()=>{if(document.hidden)this.stop();},{signal:this.abort.signal});
    view.hospital=this;
    el('workspace').classList.add('rt-mode');
    (el('ctHeading')||el('ctBoard').querySelector('h2')).textContent='计划与剂量';
    $('Panel').hidden=false;$('Open').setAttribute('aria-pressed','true');
    txt('Open','返回模拟');
    for(const name of ['Selector','Motion','DoseSection','Analysis'])hide(name,true);
    $('Bev').value='field';$('Axis').checked=$('Footprint').checked=true;
    $('Panel').querySelector('.rt-scroll').scrollTop=0;
    this.notice('正在核验医院计划…');
    this.chart=new HospitalChart(this);
    this.mode();this.palette();
  }
  on(name,event,fn){$(name).addEventListener(event,fn,{signal:this.abort.signal});}
  api(action,data={},binary=false){
    return this.request('hospital',{action,case_id:this.ct.id,...data},binary);
  }
  notice(message){
    const msg=[message,...(this.beam?.warnings||[]),this.issue,this.doseIssue].filter(Boolean).join(' ');
    txt('Notice',msg);hide('Notice',!msg);
  }
  async start(){
    try{
      const catalog=await this.api('catalog');
      if(this.closed)return;
      $('Gate').title=catalog.reason;
      this.plans=catalog.plans;
      this.studies=catalog.studies;
      $('Study').replaceChildren(new Option('对照已完成的模拟…',''),...this.studies.map((j,i)=>
        new Option(studyLabel(j),i)));
      select('Plan',this.plans,(p,i)=>'计划 '+(i+1)+'  ·  '+p.beams+' 束  ·  '+p.controls+' 点  ·  '+p.doses.length+' 份剂量');
      hide('Selector',false);
      await this.load();
    }catch(e){if(!this.closed)this.notice(e.message);}
  }
  async load(){
    this.stop();this.change++;
    const batch=++this.epoch,row=this.plans[Number($('Plan').value)];
    this.row=row;this.ref={bundle:row.bundle,plan:row.plan};
    this.plan=this.beam=this.cp=this.dose=null;hide('Water',true);
    this.resetCompare();
    this.chart.reset();
    this.doseIssue='';this.issue=[row.issue,row.skipped?'另有 '+row.skipped+' 份剂量未通过校验。':''].filter(Boolean).join(' ');
    for(const name of ['Motion','DoseSection','Analysis','Group','Beam','Hardware'])hide(name,true);
    this.notice(row.issue?'':'读取控制点…');
    this.mode();this.rebuild();
    if(!row.issue){
      try{
        const result=await this.api('plan',this.ref);
        if(this.closed||batch!==this.epoch)return;
        this.plan=result;
        if(result.excluded)this.issue+=' 已略过 '+result.excluded+' 条非治疗射束。';
        const groups=result.groups;
        select('Group',groups,g=>'分次组 '+g.no+'   ·   '+(g.fractions??'未标注')+' 次');
        hide('Group',!groups.length);
        this.group();
      }catch(e){if(this.closed||batch!==this.epoch)return;this.issue=e.message;}
    }
    this.notice();
    if(!row.doses.length)return;
    select('Dose',row.doses,(d,i)=>'剂量 '+(i+1)+'  ·  '+(scope[d.scope]||d.scope)+'  ·  '+unit(d));
    hide('DoseSection',false);
    await this.grid();
  }
  group(){
    this.stop();
    this.fractions=this.plan.groups[Number($('Group').value)];
    this.beams=this.plan.beams.filter(b=>!this.fractions||Object.hasOwn(this.fractions.metersets,b.no));
    select('Beam',this.beams,b=>'射束 '+b.no+'   ·   '+b.kind+'   ·   '+b.frames.length+' 点');
    hide('Beam',!this.beams.length);
    this.choose();
  }
  choose(){
    this.stop();
    const b=this.beam=this.beams[Number($('Beam').value)];
    hide('Water',!b||!this.fractions);
    hide('Motion',!b);hide('Hardware',!b);
    this.cp=this.aperture=null;this.setProjection();
    if(!b){this.notice('当前分次组没有可回放的光子束。');this.mode();return;}
    this.span=HospitalField.extent(b);
    this.mu=b.mu_unit?this.fractions?.metersets[b.no]:null;
    const banks=Object.keys(b.devices).filter(n=>n.startsWith('MLC'));
    const type=banks.map(k=>k+' '+b.devices[k].pairs+' 对').join(' + ');
    this.banks=banks;select('Bank',banks,n=>n);hide('LeafRow',!banks.length);
    this.leaves();
    txt('Hardware',['SAD '+b.sad_mm+' mm',type||'准直器',b.position].filter(Boolean).join(' · '));
    $('Index').max=b.frames.length-1;
    this.move(0);this.mode();this.center();this.notice();
  }
  leaves(){
    const bank=this.banks[Number($('Bank').value)];
    this.bank=bank;
    if(bank){
      const n=this.beam.devices[bank].pairs;
      select('Leaf',Array.from({length:n},(_,i)=>i+1),i=>'第 '+i+' 对');
      $('Leaf').selectedIndex=Math.floor((n-1)/2);
    }
    this.details();
  }
  details(){
    const p=this.cp;
    if(!p)return;
    const items=['DICOM 索引 '+this.index+' · '+fmt(p.energy)+' MV',p.rate!=null&&this.beam.mu_unit?'设定 '+fmt(p.rate)+' MU/min':'',
      '等中心 LPS '+p.iso.map(fmt).join(' / ')+' mm',
      '累积权重 '+fmt(p.weight)+' / '+fmt(this.beam.final_weight)];
    if(p.projection){
      items.push('源点 LPS '+p.projection.source.map(fmt).join(' / ')+' mm',
        '入射方向 LPS '+p.projection.normal.map(v=>fmt(-v)).join(' / '));
    }
    const check=p.entry_check,err=this.beam.entry_error_mm;
    if(check)items.push('本点入射偏差 '+fmt(check.error_mm)+' mm · 横向 '+fmt(check.transverse_mm)+' mm');
    items.push(Number.isFinite(err)?'全束最大入射偏差 '+fmt(err)+' mm':'无可核验的入射点与源皮距配对');
    for(const [k,v] of Object.entries(p.positions)){
      if(!k.startsWith('MLC'))items.push(k+'  '+v.map(fmt).join(' / ')+' mm');
    }
    const gap=this.bank&&p.positions[this.bank];
    if(gap){
      const i=Number($('Leaf').value),a=gap[i],b=gap[i+gap.length/2];
      txt('Gap','A '+fmt(a)+'   ·   B '+fmt(b)+'   ·   开口 '+fmt(Math.max(0,b-a))+' mm');
    }else txt('Gap','');
    txt('Details',items.filter(Boolean).join('\n'));
  }
  exportBeam(){
    if(!this.beam)return;
    const b=this.beam,names=Object.keys(b.devices),mu=this.mu;
    const header=['FractionGroup','Beam','CP_index','Gantry_deg','Gantry_direction','BLD_deg',
      'BLD_direction','Couch_deg','Couch_direction','Energy_MV','Isocenter_L_mm','Isocenter_P_mm',
      'Isocenter_S_mm','CumulativeWeight','FinalWeight','FractionToNext','Cumulative_MU','MU_to_next'];
    for(const name of names){
      const n=b.devices[name].pairs;
      for(const side of ['A','B'])for(let i=1;i<=n;i++)header.push(name+'_'+side+i+'_mm');
    }
    header.push('Gantry_delta_deg','BLD_delta_deg','Couch_delta_deg','Projection_valid',
      'Source_L_mm','Source_P_mm','Source_S_mm','Propagation_L','Propagation_P','Propagation_S',
      'Entry_error_mm','Entry_transverse_mm','Entry_axial_towards_source_mm');
    const rows=b.frames.map((p,i)=>[this.fractions?.no??'',b.no,i,p.gantry,p.gantry_dir,p.collimator,
      p.collimator_dir,p.couch,p.couch_dir,p.energy,...p.iso,p.weight,b.final_weight,p.step,
      Number.isFinite(mu)?p.fraction*mu:'',Number.isFinite(mu)?p.step*mu:'',
      ...names.flatMap(name=>p.positions[name]),p.gantry_delta,p.collimator_delta,p.couch_delta,
      Number(!!p.projection),...(p.projection?.source??['','','']),
      ...(p.projection?.normal.map(x=>-x)??['','','']),p.entry_check?.error_mm,
      p.entry_check?.transverse_mm,p.entry_check?.axial_mm].join(','));
    const link=document.createElement('a');
    link.href=URL.createObjectURL(new Blob([[header.join(','),...rows].join('\r\n')],{type:'text/csv;charset=utf-8'}));
    link.download='RTPLAN-beam-'+b.no+'.csv';link.click();
    setTimeout(()=>URL.revokeObjectURL(link.href),1000);
  }
  move(index,playing=false){
    if(!playing)this.stop();
    const b=this.beam,i=this.index=index;
    const p=this.cp=b.frames[i],last=i===b.frames.length-1;
    $('Index').value=i;$('Prev').disabled=!i;$('Next').disabled=last;
    txt('Frame','控制点  '+(i+1)+' / '+b.frames.length);
    $('Segment').dataset.off=String(p.step===0);
    txt('Segment',last?'终点':p.step===0?'下一段未出束':
      Number.isFinite(this.mu)?'下一段 '+fmt(p.step*this.mu)+' MU':'下一段 '+fmt(p.step*100)+'%');
    txt('Gantry',fmt(p.gantry)+'° '+(last?'':({CW:'↻',CC:'↺',NONE:''}[p.gantry_dir])));
    txt('Coll',fmt(p.collimator)+'°');
    txt('Couch',fmt(p.couch)+'°');
    txt('Mu',Number.isFinite(this.mu)?'累计 '+fmt(p.fraction*this.mu)+' / '+fmt(this.mu)+' MU':
      '累计权重 '+fmt(p.fraction*100)+'%');
    this.aperture=HospitalField.aperture(b,p);this.setProjection();
    $('Iso').disabled=!this.inside();
    this.details();this.view.redraw();
  }
  inside(){
    return this.cp.iso.every((x,i)=>Math.abs(x-this.view.g.center_mm[i])<this.view.g.half_mm[i]);
  }
  center(){
    if(!this.cp||!this.inside())return;
    const point=this.cp.iso.map((v,i)=>v-this.view.g.center_mm[i]);
    this.view.focus=point.slice();this.view.seek(point);
  }
  play(){
    if($('Bev').value==='opening'){$('Bev').value='field';this.mode();}
    if(this.index===this.beam.frames.length-1)this.move(0);
    txt('Play','暂停');
    this.timer=setInterval(()=>{
      this.move(this.index+1,true);
      if(this.index===this.beam.frames.length-1)this.stop();
    },1000/Number($('Speed').value));
  }
  stop(){clearInterval(this.timer);this.timer=null;txt('Play','播放');}
  mode(){
    this.bev=!!this.beam&&$('Bev').value!=='3d';
    this.opening=this.bev&&$('Bev').value==='opening';
    hide('Opening',!this.opening);
    label3().textContent=this.opening?'累计开口 · 非剂量':this.bev?'医院射束 · BEV':'三维视图';
    el('workspace').classList.toggle('rt-bev',this.bev);
    el('lpView3').setAttribute('aria-label',this.opening?'出束权重累计开口':this.bev?'射束视角 · 限束装置开口':'三维视图 · 拖动旋转');
    if(this.opening){this.stop();this.exposure();}
    this.view.redraw();
  }
  async exposure(){
    const beam=this.beam,ref=this.ref;
    this.map=null;
    txt('Opening','正在按出束权重积分…');
    try{
      if(!this.openings.has(beam)){
        if(this.openings.size>=4)this.openings.delete(this.openings.keys().next().value);
        const index=this.plan.beams.indexOf(beam);
        this.openings.set(beam,this.api('opening',{bundle:ref.bundle,plan:ref.plan,beam:index})
          .then(HospitalField.texture));
      }
      const map=await this.openings.get(beam);
      if(this.closed||this.beam!==beam||!this.opening)return;
      this.map=map;
      txt('Opening',map.segments+' 个出束段 · 加权开口面积 '+fmt(map.area_cm2)+' cm²\n准直器坐标系 · 按累积权重线性插值');
      this.view.redraw();
    }catch(e){
      this.openings.delete(beam);
      if(!this.closed&&this.beam===beam&&this.opening)txt('Opening',e.message);
    }
  }
  paint(ctx,w,h,lps){
    if(this.opening){
      el('lpCaption3').textContent=this.map?'开口占比 0–100% · '+this.map.pitch+' mm 采样':'';
      if(this.map)HospitalField.opening(ctx,w,h,this.map);
      return;
    }
    HospitalField.field(ctx,w,h,this.beam,this.cp,this.span,lps);
    el('lpCaption3').textContent='等中心面 · '+fmt(this.cp.energy)+' MV · '+fmt(this.cp.gantry)+'°';
  }
  setProjection(){
    $('Axis').disabled=$('Footprint').disabled=!!this.comparing||!this.cp?.projection;
    hide('Geometry',this.comparing||!this.cp);
    txt('Geometry',this.cp?.projection?'':'患者方向投影受限');
  }
  axis(ctx,...args){
    if(this.comparing||!this.cp?.projection)return;
    if($('Footprint').checked)HospitalGeometry.draw(ctx,this.beam,this.cp,this.aperture,...args);
    if($('Axis').checked)HospitalField.axis(ctx,this.cp,...args,this.beam.sad_mm);
  }
  async grid(){
    const id=++this.change,ix=Number($('Dose').value);
    this.ref.dose=ix;
    const info=this.row.doses[ix];
    this.resetCompare();this.doseIssue='';this.chart.reset();hide('Analysis',true);
    this.rebuild();this.notice();
    txt('Value','读取中…');txt('Grid','');txt('Hi','');txt('Lo','');txt('Reference','');
    $('DoseSection').classList.add('rt-pending');
    try{
      const raw=await this.api('dose',this.ref,true);
      if(id!==this.change||this.closed)return;
      await verify(info,raw);
      if(id!==this.change||this.closed)return;
      this.dose=this.hospital=new HospitalDose(info,raw);
      txt('Reference',doseReference(info));
      $('DoseSection').classList.remove('rt-pending');
      const [nz,ny,nx]=info.shape, [v,u]=info.spacing;
      const depth=nz===1?'单层':this.dose.uniform?fmt(this.dose.step):'不等距';
      this.hospitalGrid=[nx,ny,nz].join(' × ')+'   ·   '+[fmt(u),fmt(v),depth].join(' × ')+' mm';
      txt('Grid',this.hospitalGrid);
      hide('Study',!this.studies.length);
      hide('Analysis',false);
      this.palette();this.chart.refresh();
    }catch(e){
      if(id!==this.change||this.closed)return;
      this.doseIssue=e.message;
      txt('Value','未载入');this.notice();
    }
  }
  resetCompare(){
    this.studySerial++;this.study=this.dose=this.hospital=this.studyRef=null;
    this.comparing=false;
    (el('ctHeading')||el('ctBoard').querySelector('h2')).textContent='计划与剂量';
    this.setProjection();
    $('Study').value='';hide('Study',true);hide('StudyInfo',true);hide('Layers',true);hide('Key',true);
    txt('DoseTitle','医院剂量');hide('Reference',false);
  }
  async compare(){
    const id=++this.studySerial;
    this.study=this.studyRef=null;
    this.layer(false);hide('Layers',true);hide('StudyInfo',true);
    if($('Study').value==='')return;
    const row=this.studies[Number($('Study').value)],args={id:row.id,arm:row.arm};
    txt('StudyInfo','正在核验原始模拟归档…');hide('StudyInfo',false);
    try{
      const info=await this.api('study',args);
      if(this.closed||id!==this.studySerial)return;
      const ref={...args,digest:info.digest};
      txt('StudyInfo','正在读取已完成的模拟…');
      const raw=await this.api('study-volume',ref,true);
      if(this.closed||id!==this.studySerial)return;
      await verify(info,raw);
      if(this.closed||id!==this.studySerial)return;
      this.study=new ResearchDose(info,raw);
      this.studyRef=ref;
      hide('Layers',false);
      txt('StudyInfo',studyLabel(row)+' · '+Number(info.photons).toLocaleString('zh-CN')+' 入射光子 · 仅比较分布形状');
      this.layer(true);
    }catch(e){
      if(this.closed||id!==this.studySerial)return;
      txt('StudyInfo',e.message);$('Study').value='';
    }
  }
  layer(useStudy){
    this.comparing=!!this.study&&useStudy;
    this.dose=this.comparing?this.study:this.hospital;
    this.setProjection();
    (el('ctHeading')||el('ctBoard').querySelector('h2')).textContent=this.comparing?'模拟剂量对照':'计划与剂量';
    txt('DoseTitle',this.comparing?'模拟剂量':'医院剂量');hide('Reference',this.comparing);
    txt('Grid',this.comparing?this.study.info.shape.join(' × ')+' · 每百万入射光子':this.hospitalGrid);
    $('ShowStudy').setAttribute('aria-pressed',this.comparing);
    $('ShowHospital').setAttribute('aria-pressed',!this.comparing);
    hide('Key',!this.study);
    this.palette();this.chart.refresh();
  }
  locate(lps){
    if(lps&&!this.comparing&&this.cp?.projection){
      const spot=HospitalGeometry.projectPoint(this.beam,this.cp,lps);
      const where=!spot?'源点后方':HospitalGeometry.contains(this.aperture,...spot)?'野内':'野外';
      txt('Geometry','入射 '+HospitalGeometry.direction(this.cp)+' · 十字线在'+where);
    }
    const d=this.dose;
    if(!d||!lps)return;
    const v=d.sample(...lps);
    txt('Value',Number.isFinite(v)?fmt(v)+' '+d.unit:'未覆盖');
    this.chart.profile();
  }
  palette(){
    this.alpha=Number($('Opacity').value)/100;
    this.threshold=Number($('Threshold').value);
    txt('Cut',this.threshold+'%');txt('Alpha',$('Opacity').value+'%');
    if(this.dose){
      const d=this.dose;
      txt('Lo','0 '+d.unit);
      txt('Hi',fmt(d.peak)+' '+d.unit);
      $('Threshold').title='隐藏低于 '+fmt(d.peak*this.threshold/100)+' '+d.unit+' 的剂量';
    }
    this.rebuild();
  }
  blend(data,g,axis,index){this.dose?.blend(data,g,axis,index,this.alpha,this.threshold);}
  lines(...args){if($('Lines').checked)this.dose?.lines(...args);}
  rebuild(){this.view.revision++;this.view.redraw();}
  close(){
    this.closed=true;this.stop();this.abort.abort();this.chart.close();
    this.openings.clear();this.study=this.hospital=this.dose=this.cp=this.beam=this.plan=this.map=null;
    this.view.hospital=null;
    this.view.focus=this.initial.focus;
    this.view.zoom=this.initial.zoom;
    el('lpZoom').value=this.initial.zoom;
    this.view.seek(this.initial.p);
    this.mode();this.rebuild();
    el('workspace').classList.remove('rt-mode','rt-bev');
    (el('ctHeading')||el('ctBoard').querySelector('h2')).textContent='影像与布球';
    txt('Open','医院计划');$('Open').setAttribute('aria-pressed','false');
    hide('Panel',true);
  }
}
function close(){
  turn++;clearExpanded();
  if(!session)return;
  session.close();session=null;
  window.dispatchEvent(new Event('hospital-view'));
}
function bind(ct,request,getView){
  const key=ct?.hospital?[ct.id,ct.digest,ct.hospital.revision].join('/'):'';
  if(context?.key===key)return;
  close();context={key};
  hide('Open',!key);$('Open').disabled=!key;
  $('Open').onclick=async()=>{
    if(session){close();return;}
    if(!key||el('planDialog').open)return;
    const id=++turn;
    const view=await getView();
    if(id!==turn||!view||view.disposed||el('planDialog').open)return;
    if(el('workspace').classList.contains('expanded'))el('navHome').click();
    session=new Session(view,ct,request);
    window.dispatchEvent(new Event('hospital-view'));
    await session.start();
  };
}
window.HospitalReview={bind,close,active:()=>!!session};
})();
