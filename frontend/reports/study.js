'use strict';
(async () => {
const $=id=>document.getElementById(id);
if(!$('record').textContent){
 const id=location.pathname.split('/').at(-2);
 if(location.protocol!=='http:'||location.hostname!=='127.0.0.1')throw Error('请从工作台的运行记录重新打开。');
 const reply=await fetch('../../api/report',{method:'POST',cache:'no-store',redirect:'error',
    headers:{'X-Lattice':'1','Content-Type':'application/json'},body:JSON.stringify({action:'open',id})});
 if(!reply.ok)throw Error((await reply.json().catch(()=>null))?.error||'无法读取计分记录。');
 const values=await reply.json();
 for(const [name,field] of Object.entries({record:'RECORD',frames:'FRAMES',sheet:'CSV',profileExtra:'EXTRA',
    profileTable:'LINECSV',layoutInfo:'LAYOUT',frozenPlan:'PLAN'})){
   if(typeof values[field]!=='string')throw Error('计分报告缺少必要数据。');
   $(name).textContent=values[field];
 }
}
const read=id=>JSON.parse($(id).textContent);
const bytes=id=>Uint8Array.from(atob($(id).textContent),x=>x.charCodeAt(0));
const record=JSON.parse(new TextDecoder().decode(bytes('record'))),frames=read('frames');
const {grid,geometry:ct,config:cfg,status,locations,devices}=record;
const plan=cfg.plan,review=read('layoutInfo');
const arms=cfg.engine==='pair'?['gpu','cpu']:[cfg.engine];
const nf=(x,d=4)=>Number.isFinite(x)?(+x.toPrecision(d)).toString():'—';
const pct=x=>Number.isFinite(x)?nf(100*x,4)+'%':'—';
const integer=x=>x.toLocaleString('en-US');
const engines={cpu:'Geant4',gpu:({grouped:'GPU · 综合加速 · 优化调度',hybrid:'GPU · 综合加速',walk:'GPU · 同材料加速',woodcock:'GPU · Woodcock'})[cfg.flight]||'GPU'};
const mode={compact:'精简',standard:'标准',full:'完整研究'}[record.storage];
const state={full:'完整',partial:'局部',unscored:'未计分',unresolved:'无采样中心'};
const reason={partial:'部分覆盖',unscored:'未计分',zero:'均值为零',above:'超过目标',unresolved:'无采样中心'};
const node=(tag,value,cls)=>{
 const el=document.createElement(tag);
 if(value!==undefined)el.textContent=value;
 if(cls)el.className=cls;
 return el;
};
const fmt=(s,r)=>s==null?'—':nf(s.mean)+'  /  '+pct(s.rse);
const coverage=r=>state[r.state]+(r.coverage==null?'':' · '+pct(r.coverage));
const name=owner=>owner==null?'全局':locations.find(x=>x.role==='GTV'&&x.owner===owner)?.label||'靶区';
const targetTitle=locations.filter(r=>r.role==='GTV').length===1?locations.find(r=>r.role==='GTV').label:'靶区并集';
const regionTitle=r=>r.role==='target_union'?'靶区并集':r.label;
const primary=()=> $('arm').value;
function table(id,headers,rows){
 const area=$(id);
 area.replaceChildren();
 if(!rows.length)return;
 const sheet=node('table'),header=sheet.createTHead().insertRow(),body=sheet.createTBody();
 for(const key of headers)header.append(node('th',key));
 for(const values of rows){
  const tr=body.insertRow();
  for(const v of values)tr.append(node('td',v));
 }
 area.append(sheet);
}
const unbase=s=>Uint8Array.from(atob(s),x=>x.charCodeAt(0));
function download(data,type,name){
 const a=node('a'),url=URL.createObjectURL(new Blob([data],{type}));
 a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);
}
$('csv').onclick=()=>download(unbase(read('sheet')),'text/csv','positions.csv');
$('json').onclick=()=>download(bytes('record'),'application/json','measurement.json');
const colors=['#006d68','#ae5313'];
const options=(id,value,text)=>$(id).add(new Option(text,value));
for(const arm of arms)options('arm',arm,engines[arm]);
const roiRows=locations.filter(x=>['target_union','GTV','OAR'].includes(x.role));
for(const r of roiRows)if(r.volume)options('roi',r.index,regionTitle(r));
$('roi').disabled=!$('roi').length;
options('target','all','所有靶区');
for(const owner of new Set(locations.filter(x=>x.role==='site').map(x=>x.owner)))options('target',owner,name(owner));
$('run').textContent=(grid.full?'全域计分':'局部计分')+'　/　完整 CT 输运　/　'+arms.map(a=>engines[a]).join(' + ');
$('subtitle').textContent=grid.shape.join(' × ')+' 体素　·　'+grid.spacing_mm.join(' × ')+' mm　·　µGy / 百万入射光子';
const regional=status.regional?.schema==='regional-v1'?status.regional:null;
$('stop').textContent=regional?(status.met?'峰谷与区域联合达标':'已到上限，联合目标未满足'):
 cfg.adaptive?(status.met?'连续两次统计达标':'已到上限，目标未全部达到'):'固定样本完成';
if(cfg.adaptive&&!status.met)$('stop').classList.add('warn');
function metrics(){
 const gtv=locations[0],field=gtv.stats?.[primary()];
 const panels=[
  [arms.length===2?'每端入射光子':'入射光子',integer(status.photons),integer(status.blocks)+' 批 · '+status.segments+' 个计算段'],
  [targetTitle+' 均值',nf(field?.mean,5),coverage(gtv)],
  [targetTitle+' 相对标准误',pct(field?.rse),engines[primary()]+' · '+(status.blocks<6?'小样本试跑':'每批 50 包')],
  ['逐批保留体素',integer(record.cost.stored_cells),mode+' · '+pct(record.cost.stored_cells/record.cost.cells)]];
 $('metrics').replaceChildren(...panels.map(([a,b,c])=>{
  const box=node('div',undefined,'metric');
  box.append(node('span',a,'muted'),node('b',b),node('span',c,'note'));return box;
 }));
}
function comparison(r){
 const diff=r.stats?.difference;
 return [...arms.map(a=>fmt(r.stats?.[a])),...(record.paired?[diff?.pct==null?'—':nf(diff.pct)+'% ± '+nf(diff.pct_se)+' pp']:[])];
}
const headers=[...arms.map(a=>engines[a]+' 均值 / RSE'),...(record.paired?['相对差 ± SE']:[])];
function tables(){
 const arm=primary();
 table('organs',['结构','覆盖','体积 ml',...headers,'D2','D50','D95','D98','限值'],roiRows.map(r=>[
   regionTitle(r)+(r.inner_slices?.length?'（已扣内圈）':''),coverage(r),nf(r.volume_ml),...comparison(r),...[2,50,95,98].map(k=>nf(r.volume?.[arm]?.['d'+k])),pct(r.limit)]));
 const pick=r=>$('target').value==='all'||String(r.owner)===$('target').value;
 const items=locations.filter(r=>['group','site'].includes(r.role)&&pick(r));
 table('sites',['取样','所属靶区','状态','半径 mm','体素',...headers,'限值'],items.map(r=>[
   r.label,name(r.owner),coverage(r),r.rmax_mm==null?'—':nf(r.rmin_mm)+' – '+nf(r.rmax_mm),
   integer(r.cells),...comparison(r),pct(r.limit)]));
 table('ratios',['核心 / 几何中点','范围',...headers],record.ratios.filter(pick).map(r=>[
   name(r.owner),r.complete?'完整':r.stats?'仅覆盖区':'不可用',...comparison(r)]));
}
const unfinished=status.pending.map(p=>{
 const item=locations[p.index];
 return [item.label,name(item.owner),engines[p.arm],reason[p.reason],pct(item.stats?.[p.arm]?.rse),pct(item.limit)];
});
table('pending',['末次未达项','所属结构','引擎','原因','RSE','目标'],unfinished);
if(regional){
 const r=regional;
 $('regionalResult').hidden=false;
 $('pending').hidden=!unfinished.length;
 $('decision').textContent='已完成 '+integer(status.segments)+' / '+integer(r.budget)+' 段，联合确认 '+r.streak+' / '+r.required+
  ' 次。区域标准误'+(r.legacy_met?'已连续达标。':unfinished.length?'尚有 '+unfinished.length+' 项未达标。':'等待再次确认。');
 $('regionalReason').textContent=[r.reason,r.warning].filter(Boolean).join(' ');
 const labels={target:'靶区',core:'核心球',shell:'球壳',midpoint:'中点球',organ:'器官',peak:'峰值',peak_a:'左端峰',peak_b:'右端峰',valley:'谷值',pvdr:'峰谷比'};
 const format=(x,mode)=>Number.isFinite(x)?nf(x,4)+(mode==='pct'?'%':' µGy / 10⁶'):'—';
 const worst=w=>[w.direction,w.id].filter(Boolean).join(' · ');
 table('regionalSummary',['指标','引擎','未达 / 总项','重点检查项','95% 半宽','保守误差估计','目标'],
  r.summary.map(s=>{const w=s.worst;return [
   labels[s.metric]||s.metric,s.arm==='cpu'?'CPU':'GPU',s.remaining+' / '+s.count,worst(w),
   format(w.error,w.mode),format(w.guard,w.mode),format(w.goal,w.mode)];}));
 const rows=$('regionalSummary').querySelectorAll('tbody tr');
 r.summary.forEach((s,i)=>{
   if(s.remaining)rows[i].cells[2].classList.add('warn');
   if(s.worst?.error>s.worst?.goal)rows[i].cells[4].classList.add('warn');
   if(s.worst?.guard>s.worst?.goal)rows[i].cells[5].classList.add('warn');
 });
 table('regionalChecks',['种子段','区域标准误','未达 / 总项','联合确认','结果'],r.checks.map(c=>[
  integer(c.segments),c.legacy_met?'通过':'未通过',c.remaining+' / '+c.total,c.streak+' / '+r.required,c.reason]));
}else{
 $('decision').textContent=(cfg.adaptive?'自适应任务':'固定样本，精度仅供检查')+'。累计 '+status.packets+
  ' 包，最近连续达标 '+status.streak+' 次。末次有 '+unfinished.length+' 个引擎与区域组合未满足目标。';
}
$('storage').textContent=mode+'模式。三维剂量和预设区域误差已保存。逐批能量占用 '+
 integer(record.cost.stored_cells*status.blocks*arms.length*8)+' 字节。新增区域仅在逐批数据覆盖完整时提供标准误。'+
 (record.storage==='standard'?'靶区保存外扩 '+(cfg.scoring.margin_mm??10)+' mm，另含晶格采样区域。':'');
for(const arm of arms){
 const d=devices[arm];
 $('arms').append(node('p',engines[arm]+'　网格内 '+nf(d.scored_mev,7)+' MeV　网格外 '+
 nf(d.unscored_mev,7)+' MeV　输运及拷贝 '+nf(d.transport_s)+' s'));
 const f=d.flight;
 if(f?.mode==='hybrid'||f?.mode==='grouped'){
  const details=node('details');
  details.id='flightDetails';
  details.append(node('summary','综合加速 · 实际追踪计数'),
    node('p','Woodcock　真实碰撞 '+integer(f.real)+'　虚碰撞 '+integer(f.nulls)+'　离开 CT '+integer(f.exits)),
    node('p','低能光子　合并同材料过界 '+integer(f.same_steps)+' 次　截面复用 '+integer(f.soft_hits)+' / '+integer(f.soft)));
  if(f.mode==='grouped'){
   details.append(node('p','优化调度　'+integer(f.sms)+' 个 SM　低能 / 高能线程块 '+integer(f.low_blocks)+' / '+integer(f.high_blocks)),
    node('p','处理次数　低能光子 '+integer(f.low_visits)+'　高能光子 '+integer(f.high_visits)+'　带电粒子 '+integer(f.charged_visits)));
  }
  $('arms').append(details);
 }
}
$('parameters').textContent=JSON.stringify({ct,grid,config:cfg},null,2);
function plot(id,series,labels,xmax,ymax,xUnit,yUnit){
 const c=$(id),g=c.getContext('2d'),w=760,h=255,left=87,bottom=310;
 g.clearRect(0,0,c.width,c.height);g.font='22px system-ui';g.fillStyle='#526777';
 for(let i=0;i<=4;i++){
  const y=bottom-h*i/4;
  g.strokeStyle='#dce6e7';g.beginPath();g.moveTo(left,y);g.lineTo(left+w,y);g.stroke();
  g.textAlign='right';g.fillText(nf(ymax*i/4,3),left-9,y+7);
  g.textAlign='center';g.fillText(nf(xmax*i/4,3),left+w*i/4,bottom+31);
 }
 g.textAlign='left';g.fillText(yUnit,left,28);g.textAlign='right';g.fillText(xUnit,left+w,380);
 let used=false;
 series.forEach((points,k)=>{
  g.strokeStyle=g.fillStyle=colors[k];g.lineWidth=4;g.beginPath();
  let start=true;
  for(const [x,y] of points){
   if(!Number.isFinite(y)){start=true;continue}
   used=true;
   const u=left+w*x/(xmax||1),v=bottom-h*y/(ymax||1);
   if(start)g.moveTo(u,v);else g.lineTo(u,v);
   if(points.length<20)g.fillRect(u-4,v-4,8,8);
   start=false;
  }
  g.stroke();g.textAlign='left';g.fillText(labels[k],left+250+k*260,28);
 });
 if(!used){g.fillStyle='#526777';g.fillText('暂无完整读数',left+240,bottom-100)}
}
function dvh(){
 const r=$('roi').value===''?null:locations[Number($('roi').value)];
 const lines=arms.map(a=>r?r.volume[a].dvh.map((d,i)=>[d,i]):[]);
 plot('dvh',lines,arms.map(a=>engines[a]),Math.max(0,...lines.flat().map(p=>p[0])),100,'µGy / 10⁶','体积 %');
 $('coverage').textContent=r?regionTitle(r)+' · '+coverage(r)+'。分位数表格采用 '+engines[primary()]+' 剂量图。':'没有覆盖的轮廓。';
}
const trends=['region_rse','worst_rse'].map(k=>status.checks.map(c=>[c.packets,c[k]==null?null:c[k]*100]));
plot('convergence',trends,['区域最大值','局部最大值'],status.packets,Math.max(0,...trends.flat().map(p=>p[1])),'光子包','RSE %');
 $('goal').textContent=regional?'曲线显示区域标准误。峰谷联合判断见下方停止判定。':
  '计入所有参与项及两端的最大误差。覆盖不足或相对误差不可用时曲线留空。自 600 包起每 100 包判定一次。';
const profiles=record.profiles||read('profileExtra');
const viewer=setupStudyView({$,node,nf,record,review,arms,engines,primary,frames,roiRows,regionTitle,unbase,download,profiles});
const {cursor,lower,upper,sync,offset,refresh,lps}=viewer;
function planDetails(){
 if(!plan||!review){$('spots').checked=false;return;}
 const b=plan.beam;
 const kind={sc:'简单立方',bcc:'体心立方',fcc:'面心立方',hcp:'六方密堆积',random:'随机约束',custom:'自定义'};
 const boundary={inside:'完整球体',center:'仅球心',inset:'额外内缩'};
 const source={manual:'手动',import:'导入',auto:'自动'};
 const spectrum=b.spectrum.length?'自定义能谱 · '+b.spectrum.length+' 点':{'6mv':'6 MV','6fff':'6 MV FFF',mono:'6 MeV'}[b.preset];
 const angles=b.mode==='sweep'?b.arcs.length+' 条连续弧 · 理想圆束':b.mode==='preset'?'XZ 平面 24 向，起始 7.5°':b.mode==='arc'?'XZ 平面 '+b.count+' 向，起始 '+nf(b.offset_deg)+'°':b.directions.length+' 个三维方向';
 const weights={area:'按射束面积',custom:'自定义权重',equal:'等光子数'}[b.fluence];
 const coords=p=>p.map(x=>nf(x,7)).join('  ');
 $('planPanel').hidden=false;
 $('planTitle').textContent=plan.name+' · v'+plan.revision;
 $('beamInfo').textContent=[plan.spheres.length+' 个球',spectrum,angles,weights,
   '最近球心距 '+nf(review.min_center_mm)+' mm','最小球面间距 '+nf(review.min_gap_mm)+' mm'].join('　·　');
 $('planHash').textContent='计算时的方案快照　'+plan.id+'　SHA-256　'+cfg.plan_sha256;
 $('planExport').onclick=()=>download(bytes('frozenPlan'),'application/json',plan.id+'-v'+plan.revision+'.json');
 const selection=$('spotSelect');
 options('spotSelect',-1,'选择球序');
 table('layoutTable',['球序','靶区','来源','锁定','球径 mm','束径 mm','光子分配','最近间距 mm','距边界 mm','球心 LPS mm'],
  plan.spheres.map((s,i)=>{
    const q=review.balls[i];
    options('spotSelect',i,'球 '+(i+1)+' · '+name(s.target));
    return [i+1,name(s.target),source[s.source],s.locked?'是':'否',nf(q.diameter_mm),nf(q.beam_mm),
             pct(q.fluence),nf(q.nearest_mm),nf(q.surface_clearance_mm),coords(lps(s.center_mm))];
  }));
 table('targetParams',['靶区','排列','球数','默认直径 mm','最近球心距 mm','三轴节距 mm','边界要求','随机种子'],
  plan.targets.map((t,i)=>{
   const r=review.targets[i];
   return [r.name,kind[t.kind]+(r.deformed?' · 变形':''),r.count,nf(t.diameter_mm),nf(r.nearest_mm),
     ['random','custom'].includes(t.kind)?'—':coords(r.pitch_mm),
     boundary[t.boundary]+(t.boundary==='inset'?' '+nf(t.inset_mm)+' mm':''),t.kind==='random'?t.seed:'—'];
  }));
 $('beamNotes').textContent='光子分配为设定的入射光子比例。每百万入射光子的剂量已统一归一化。负边界距离表示球面在靶区外。'+
  (b.mode==='sweep'?'连续弧在指定仰角范围内按立体角抽样，仅用于科研圆束。':b.mode==='vectors'?'向量为 LPS 传播方向，按相对权重抽取。':'共面方向从 +Z 朝 +X 旋转。');
 if(b.mode==='sweep')table('angles',['平面','起始 °','转角 °','仰角下限 °','仰角上限 °','相对权重','倾角 °','方位 °','分段强度'],
   b.arcs.map((r,i)=>[...r,...(b.tilts?.[i]??[0,0]),b.angular_weights?.[i]?.join(' / ')||'均匀']));
 if(b.mode==='vectors')table('angles',['X','Y','Z','相对权重'],b.directions);
 if(b.spectrum.length)table('spectrum',['能量 keV','相对权重'],b.spectrum);
 // Paired archives validate exact equality of both primary streams.
 const audit=devices[arms[0]].beam_sampling;
 const count=devices[arms[0]].photons;
 $('samplingStatus').textContent=audit?
   (audit.photons!==count?'部分分段有记录　':'实际计数　')+integer(audit.photons)+' / '+integer(count)+' 光子'+
   (arms.length>1?' · 两端一致':''):'旧记录未保存实际角度计数，仅列出计划份额。';
 try{
   const {summary,detail}=BeamPaths.sampleRows(b,audit);
   table('samplingTable',['路径','计划份额','实际光子','实际份额','偏差 · 百分点'],
    summary.map(q=>[q.label,pct(q.probability),audit?integer(q.observed):'—',
     audit?pct(q.observed/audit.photons):'—',audit?nf(100*(q.observed/audit.photons-q.probability),5):'—']));
   $('samplingCsv').disabled=!audit;
   $('samplingCsv').onclick=()=>{
     const rows=[['path','sector','plane','tilt_deg','heading_deg','start_deg','end_deg','el_min_deg',
       'el_max_deg','dir_x','dir_y','dir_z','nominal_fraction','observed_photons','observed_fraction','audited_photons','total_photons'],
       ...detail.map(r=>[r.path,r.sector,r.plane,r.tilt,r.heading,r.from,r.to,r.low,r.high,
         ...[0,1,2].map(i=>r.direction[i]),r.probability,r.observed,r.share,audit.photons,count])];
     download(rows.map(row=>row.join(',')).join('\r\n')+'\r\n','text/csv','beam-sampling.csv');
   };
 }catch(e){$('samplingStatus').textContent=e.message;$('samplingCsv').disabled=true;}
 selection.onchange=()=>{
   const j=+selection.value,p=cfg.points[j];
   if(!p){$('spotStatus').textContent='';refresh();return;}
   if(p.some((v,a)=>v<lower[a]||v>=upper[a])){
     $('spotStatus').textContent='球心位于计分区外，保留当前视图。';refresh();return;
   }
   p.forEach((v,a)=>sync(a,offset(v,a)));
   $('spots').checked=true;
   const approximate=cursor.some((k,a)=>k!==offset(p[a],a));
   $('spotStatus').textContent='球 '+(j+1)+' 的中心坐标为 '+coords(lps(p))+' mm。'+
     (approximate?'离线报告使用最近的可用切片。':'十字线显示包含球心的计分体素中心。');
   refresh();
 };
}
const curves=setupDoseProfiles({$,record,profiles,
 arms,primary,engines,colors,nf,table,name,download,bytes,coverage,locate(p){
   const desired=p.map((v,i)=>offset(v-ct.center_mm[i],i));
   desired.forEach((k,i)=>sync(i,k));refresh();
   return desired.every((k,i)=>k===cursor[i]);
 }});
$('arm').onchange=()=>{metrics();tables();dvh();curves.update();viewer.switchArm()};
$('target').onchange=()=>{tables();curves.filter()};
$('roi').onchange=dvh;
planDetails();metrics();tables();dvh();await viewer.start();
document.body.classList.remove('pending');
if(location.hash==='#beams'||frames.startCoverage)$('comparison').scrollIntoView({block:'start'});
})().catch(e=>{
 const panel=document.getElementById('reportLoading');
 panel.querySelector('h2').textContent='暂时无法打开报告';
 panel.querySelector('p').textContent=e.message;
 const retry=document.getElementById('retryOpen');
 retry.hidden=false;retry.onclick=()=>location.reload();
});
