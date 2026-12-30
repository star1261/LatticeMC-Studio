'use strict';

// No storage or network dependencies beyond this process's local URL prefix.
(() => {
const $ = id => document.getElementById(id);
const text = (id, value) => {
  const t=String(value);
  if ($(id).textContent!==t) $(id).textContent=t;
};
const visible = (id, yes) => { $(id).hidden=!yes; };
const message = (id, value='') => { text(id,value); visible(id,Boolean(value)); };
const bind = (id, event, handle) => $(id).addEventListener(event,handle);
const click = (id, handle) => bind(id,'click',handle);
const make = (tag, label, cls) => {
  const node=document.createElement(tag);
  if (label!==undefined) node.textContent=label;
  if (cls) node.className=cls;
  return node;
};
const openDialog = id => { if (!$(id).open) $(id).showModal(); };
const pressed = (id, attr, value) => {
  $(id).querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed',String(b.dataset[attr]===value)));
};
const buttons = (id, attr, fn) => {
  $(id).querySelectorAll('button').forEach(b=>b.addEventListener('click',()=>fn(b.dataset[attr])));
};
const clamp = (n,a,b) => Math.max(a,Math.min(b,n));
const copy = obj => JSON.parse(JSON.stringify(obj));
const num = (n,d=2) => Number(n.toFixed(d)).toString();
const mm = n => num(n,4);
const sizeText = mb => mb>=10?num(mb,0)+' MB':mb>=1?num(mb,1)+' MB':mb>=1/1024?num(mb*1024,1)+' KB':num(mb*1024*1024,0)+' B';
const pad = i => String(i+1).padStart(2,'0');
const dot = (a,b) => a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const distance = (a,b) => Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]);
const fmt = new Intl.NumberFormat('zh-CN');
const modes={gpu:'GPU 加速', pair:'GPU + CPU', cpu:'CPU（Geant4）'};
const spectra={'6mv':'常规 6 MV','6fff':'无均整器 6 MV',mono:'单能 6 MeV',custom:'自定义光子谱'};
const media={water:'均匀水箱',layers:'分层模型',case:'本机 CT'};
const labels={checking:'检查环境中',ready:'环境就绪',error:'环境异常'};
const jobStates={running:'计算中',complete:'已完成',cancelled:'已取消',error:'未完成',paused:'已暂停'};
const colors={water:'#b5ddeb',lung:'#fec981',tissue:'#efacb2',bone:'#b6abea',
              core:'#05998e',selected:'#e27827',line:'#447a96',shell:'#277cab'};
const inserts=[
  {kind:'lung',name:'合成含气肺',density:0.30,lo:-80,hi:-25},
  {kind:'tissue',name:'软组织',density:1.03,lo:-20,hi:20},
  {kind:'bone',name:'皮质骨',density:1.92,lo:25,hi:65}
];
const water={name:'水',kind:'water',density:1};
let state=null,draft=null,previousFree=null,custom=null,CT=null;
// Only a loaded, single-device GPU snapshot may pin a historic method.
// Old paired jobs can still be viewed and resumed by id, never newly submitted.
let savedFlight=null;
let active=null,notice=null,hiddenNotice=null,jobFingerprint='',listFingerprint='',liveRowFingerprint='',revealNext=false;
// Another window may start a run or finish importing while this one is
// editing. Publish its progress immediately, but leave the shared CT intact.
let deferredActive=null;
const protectedView=()=>['planDialog','optionsDialog','pointDialog','confirmDialog','evaluation'].some(id=>$(id).open)||
  window.HospitalReview.active();
let lock='',online=false,quitting=false,requested=false,toastTimer=0;
let editorIndex=0,selected=0,proximity=null;
let extraCheckpoints=false,photonTarget=0;
const importing=()=>state?.picker?.state==='open';
let lastStudy=null;
const taskActive=()=>Boolean(active||state?.experiment||state?.linac||state?.influence) || requested || importing();
const locked = ()=>!draft || taskActive() || Boolean(lock) || quitting;
const patient = ()=>draft?.phantom==='case';

// Geometry helpers. Patient cases use the CT's native grid when present and
// fall back to the historical fixed 300 mm / 1 mm cube for schema-1 entries.
function legacyGeometry(pitch) {
  const p=Number.isInteger(pitch)&&[1,3,6].includes(pitch)?pitch:1,n=300/p;
  return {kind:'legacy-cube-300',native:false,legacyPitch:p,shape:[300,300,300],
    spacing:[1,1,1],half:[150,150,150],V:1,extent:[300,300,300],
    material:{shape:[n,n,n],spacing:[p,p,p],repeat:[p,p,p],V:p*p*p}};
}
function normalizeGeometry(g) {
  if(!g||!Array.isArray(g.shape)||g.shape.length!==3)return null;
  const shape=g.shape.map(Number);
  if(shape.some(n=>!Number.isInteger(n)||n<1))return null;
  const spacing=(Array.isArray(g.spacing_mm)?g.spacing_mm:[1,1,1]).map(Number);
  if(spacing.some(v=>!(v>0)))return null;
  const half=(Array.isArray(g.half_mm)?g.half_mm:shape.map((n,i)=>n*spacing[i]/2)).map(Number);
  const V=Number.isFinite(g.voxel_volume_mm3)?g.voxel_volume_mm3:spacing[0]*spacing[1]*spacing[2];
  const m=g.material||{};
  const mshape=(Array.isArray(m.shape)?m.shape:shape).map(Number);
  const mspacing=(Array.isArray(m.spacing_mm)?m.spacing_mm:spacing).map(Number);
  const repeat=(Array.isArray(m.repeat)?m.repeat:shape.map((n,i)=>Math.max(1,Math.round(n/mshape[i])))).map(Number);
  const legacy=g.kind==='legacy-cube-300'||Number.isInteger(g.legacy_pitch_mm)||
    (g.kind===undefined&&shape[0]===300&&shape[1]===300&&shape[2]===300&&spacing.every(v=>v===1));
  return {kind:g.kind||(legacy?'legacy-cube-300':'ct-native'),native:!legacy,
    legacyPitch:Number.isInteger(g.legacy_pitch_mm)?g.legacy_pitch_mm:repeat[0],
    shape,spacing,half,V,extent:shape.map((n,i)=>n*spacing[i]),
    material:{shape:mshape,spacing:mspacing,repeat,V:mspacing[0]*mspacing[1]*mspacing[2]}};
}
function geometryOf(entry) {
  if(entry&&entry.geometry){const g=normalizeGeometry(entry.geometry);if(g)return g;}
  return legacyGeometry(entry&&Number.isInteger(entry.grid_mm)?entry.grid_mm:1);
}
const draftGeometry = ()=>patient()?geometryOf(CT):legacyGeometry(1);
const axes = ['X','Y','Z'];
let gridRevision=0, gridBusy=false, acknowledgedGrid='', gridAtOpen=null;
let coverageKey='',coverageRows=[];
const gridKey=(ct,spec)=>JSON.stringify([ct?.id,ct?.digest,spec]);
const selectedGrid=()=>draft?.scoring?.grid||draft?.dose_grid;
const studySelected=()=>draftGeometry().native&&$('doseMode').value==='study';
const defaultStudy=()=>({grid:{spacing_mm:'native'},storage:'standard',margin_mm:10});
const storageNames={compact:'精简',standard:'标准',full:'完整研究'};
const settingRows=[
  ['core','球心',5],['inner','内壳',5],['outer','外壳',5],['midpoint','近邻中点',5],
  ['group','靶区内并集',1.25],['gtv','默认 GTV',1.25]
];
function initStudy(){
  const opts=draft.scoring||defaultStudy(),limits=opts.limits||{};
  $('doseMode').value=draft.scoring?'study':'reference';
  $('doseMode').disabled=Boolean(draft.plan)||!draft.points.length;
  $('studyStorage').value=opts.storage||'standard';
  $('studyMargin').value=opts.margin_mm??10;
  $('studyBoxes').value=(opts.extra_boxes||[]).map(row=>row.flat().join(' ')).join('\n');
  $('studyPackets').value=opts.segment_packets||100;
  visible('studyPacketSettings',!totalMode(draft));
  $('studyOrgans').replaceChildren();
  $('studyLimits').replaceChildren();
  const limit=(key,title,value,scope=null,enabled=true)=>{
    const label=make('label'),input=make('input'),caption=make('span',title+' · %');
    input.type='number';input.step='any';input.min=0;input.value=Number(value.toPrecision(12));
    input.dataset.key=key;
    if(scope){
      const on=make('input');
      on.type='checkbox';on.checked=enabled;input.disabled=!enabled;
      on.onchange=()=>{input.disabled=!on.checked};
      caption.prepend(on,' ');input.dataset.scope=scope;
    }
    label.append(caption,input);
    $('studyLimits').append(label);
  };
  for(const [key,title,x] of settingRows)limit(key,title,(limits[key]??(x/100))*100);
  for(const item of CT?.structures||[]){
    const scope=item.role==='OAR'?'organs':'targets';
    const specific=Object.hasOwn(limits[scope]||{},item.name);
    const current=specific?limits[scope][item.name]*100:scope==='organs'?5:(limits.gtv??.0125)*100;
    limit(item.name,(scope==='organs'?'器官 ':'单独设定 ')+item.name,current,scope,specific);
    if(item.role!=='OAR')continue;
    const include=make('input'),label=make('label');
    include.type='checkbox';include.value=item.name;include.checked=(opts.organs||[]).includes(item.name);
    label.append(include,'额外保存器官 · '+item.name);
    $('studyOrgans').append(label);
  }
}
function readStudy(grid){
  if(!studySelected())return null;
  const storage=$('studyStorage').value;
  const count=$('studyPackets').valueAsNumber;
  if(!Number.isInteger(count)||count%100||count<100||count>8000)
    throw new LocalError('每段包数应在 100～8000 之间，且是 100 的倍数。');
  const opts={grid,storage,segment_packets:count,limits:{}};
  if(regionalMode(draft)){
    if(storage==='compact'||count!==100)
      throw new LocalError('峰谷检查需要标准或完整保存，并保持每段 100 包。更改前请先关闭峰谷检查。');
    opts.precision='regional-v1';
  }
  if(storage==='standard'){
    const margin=$('studyMargin').valueAsNumber;
    if(!Number.isFinite(margin)||margin<0)throw new LocalError('GTV 保存外扩应为非负数。');
    opts.margin_mm=margin;
    opts.organs=Array.from($('studyOrgans').querySelectorAll('input:checked'),item=>item.value);
    opts.extra_boxes=$('studyBoxes').value.trim().split(/\r?\n/).filter(x=>x.trim()).map(line=>{
      const v=line.trim().split(/[,\s，]+/).map(Number);
      if(v.length!==6||v.some(x=>!Number.isFinite(x)))throw new LocalError('额外保存范围每行需要六个数字。');
      const box=axes.map((_,i)=>v.slice(2*i,2*i+2));
      const h=draftGeometry().half;
      if(box.some(([lo,hi],i)=>lo>=hi||lo< -h[i]||hi>h[i]))
        throw new LocalError('额外保存范围须位于原始 CT 内，下界应小于上界。');
      return box;
    });
  }
  for(const input of $('studyLimits').querySelectorAll('input[type=number]')){
    if(input.disabled)continue;
    const value=input.valueAsNumber/100,{key,scope}=input.dataset;
    if(!Number.isFinite(value)||value<=0)throw new LocalError('相对标准误目标应大于零。');
    if(scope)(opts.limits[scope]??=Object.create(null))[key]=value;
    else opts.limits[key]=value;
  }
  return opts;
}
function estimateStudy(opts,cost,save,packets){
  const arms=draft.engine==='pair'?2:1,n=cost.count,ct=voxelCount(draftGeometry());
  const size=opts.segment_packets||100,total=packets||100;
  const rows=Math.min(total,size+(size<8000&&total%size===50?50:0),draft.adaptive?600:8000)/50;
  const staging=(n+1)*8*rows;
  const maps=n*(8+arms*(save?12:4));
  const blockBytes=opts.storage==='compact'?0:8*n*arms*total/50;
  return {host:Math.max(80*n+36*ct,72*ct+40*n),gpu:staging,maps,blockBytes,
          budget:maps+blockBytes,upper:!['compact','full'].includes(opts.storage)};
}
function estimateText(e){
  return '预计分析内存 '+gridSize(e.host)+(draft.engine==='cpu'?'':' · 计分显存 '+gridSize(e.gpu))+
    ' · 剂量、质量和逐批文件'+(e.upper?'上限 ':' ')+gridSize(e.budget);
}
async function studyBudget(){
  if(gridBusy||!studySelected()||locked())return;
  const revision=gridRevision;
  try{
    const spec=readGrid(),opts=readStudy(spec);
    if(!validPackets(draft.packets))throw new LocalError('请先设置有效的光子包数。');
    const config={...draft,scoring:opts,save_grid:$('saveGrid').checked};
    delete config.dose_grid;
    const {problem}=applyFlight(config);
    if(problem)throw new LocalError(problem);
    gridBusy=true;refreshButtons();text('studyBudget','正在核对网格与保存区域…');
    const result=await request('grid-preview',{case_id:draft.case_id,engine:draft.engine,dose_grid:spec,config});
    if(revision!==gridRevision||!$('optionsDialog').open)return;
    const e=result.scoring,r=result.regional;
    text('studyBudget','实际选中 '+fmt.format(e.stored_cells)+' 个逐批体素，按包数上限计 '+gridSize(e.block_bytes)+
         '。剂量与质量文件 '+gridSize(e.final_map_bytes)+'，含中间文件的磁盘预留约 '+gridSize(e.disk_bytes)+
         '。'+(result.unavailable?'有 '+result.unavailable+' 个参与精度判定的区域未完整覆盖或没有采样中心。':'')+
         (r?(r.reason||r.warning||('联合检查 '+r.lines+' 对邻球，另需约 '+gridSize(r.working_bytes)+' 内存。')):''));
  }catch(err){
    if(revision===gridRevision)text('studyBudget',err.message);
  }finally{
    if(revision===gridRevision){gridBusy=false;refreshButtons()}
  }
}
function coverageText(row){
  const label=(row.role==='OAR'?'器官 ':'靶区 ')+row.name;
  if(row.state==='unscored')return label+' 未计分';
  const percent=row.state==='full'?'100':num(100*row.fraction,4);
  return label+' '+percent+'%'+(row.state==='partial'?'（局部）':'');
}
function showStructures(){
  const items=CT?.structures||[];
  visible('structureInfo',!!items.length);
  text('coverageLabel','影像信息');
  $('caseDetails').classList.remove('incomplete');
  if(!items.length)return;
  const local=selectedGrid()?.bounds_rel_mm;
  const rows=local?(coverageKey===gridKey(CT,selectedGrid())?coverageRows:[]):items.map(r=>({
    ...r,fraction:r.ct_fraction,state:r.ct_fraction===1?'full':r.ct_fraction?'partial':'unscored'
  }));
  const note=items.some(r=>r.ct_fraction<1)?' 部分轮廓超出建模影像，扩大计分范围也只能恢复影像内的部分。':'';
  const edges={z_min:'首层',z_max:'末层',x_min:'右缘',x_max:'左缘',y_min:'前缘',y_max:'后缘'};
  const boundary=items.filter(r=>r.scan_edges?.length).map(r=>
    r.name+'（'+r.scan_edges.map(e=>edges[e]).join('、')+'）');
  const inner=items.filter(r=>r.inner_slices?.length).map(r=>
    r.name+' 第 '+r.inner_slices.join('、')+' 层');
  const notices=(boundary.length?'已保留接触 CT 边界的 ROI '+boundary.join('、')+'。':'')+
    (inner.length?inner.join('，')+'的反向内圈按孔洞统计，请在三视图核对。':'');
  const incomplete=!rows.length||rows.some(row=>row.state!=='full')||Boolean(note);
  $('caseDetails').classList.toggle('incomplete',incomplete);
  if(incomplete||notices)$('caseDetails').open=true;
  text('coverageLabel',incomplete?'请核对轮廓覆盖率':'影像信息 · 已覆盖 '+items.length+' 个勾画区域');
  text('structureInfo',notices+(rows.length?('勾画 ROI 计分覆盖率 · '+rows.map(coverageText).join('，')+'。'+note):
       '请在高级参数中核对所选局部范围的覆盖率。'));
}
const gridSpacing = (g,spec)=>Array.isArray(spec?.spacing_mm)?spec.spacing_mm:g.spacing;
function gridCost(g,spec) {
  const spacing=gridSpacing(g,spec);
  const bounds=spec.bounds_rel_mm || g.half.map(h=>[-h,h]);
  const shape=bounds.map(([lo,hi],i)=>{
    const q=(hi-lo)/spacing[i];
    return Math.max(1,Math.ceil(q-8*Number.EPSILON*q));
  });
  const count=shape.reduce((v,n)=>v*n,1);
  const disk=count*(8+(draft.long_run?28:12)*(draft.engine==='pair'?2:1)),gpu=8*(count+1);
  const host=32*Math.max(count,voxelCount(g))+24*count+
             32*shape.reduce((s,n,i)=>s+n+g.shape[i],0);
  return {shape,count,disk,gpu,host};
}
const gridSize=b=>b>=2**30?num(b/2**30,2)+' GiB':sizeText(b/1e6);
function readGrid() {
  const g=draftGeometry();
  if(!g.native)return null;
  const mode=$('dosePitch').value;
  const spacing=mode==='native'?g.spacing:mode==='custom'?
    axes.map(a=>$('dose'+a).valueAsNumber):Array(3).fill(Number(mode));
  if(spacing.some(v=>!Number.isFinite(v)||v<=0))
    throw new LocalError('请填写三个大于零的间距。');
  const spec={spacing_mm:mode==='native'?'native':spacing};
  if($('doseLocal').checked){
    const box=axes.map(a=>[$('min'+a).valueAsNumber,$('max'+a).valueAsNumber]);
    box.forEach(([lo,hi],i)=>{
      const h=g.half[i];
      if(!(lo>=-h && lo<hi && hi<=h))
        throw new LocalError(axes[i]+' 轴下界应小于上界，两者需在 ±'+mm(h)+' mm 内。');
    });
    if(box.some(([lo,hi],i)=>lo!==-g.half[i]||hi!==g.half[i]))spec.bounds_rel_mm=box;
  }
  if(!studySelected()&&!spec.bounds_rel_mm && spacing.every((v,i)=>v===g.spacing[i]))return null;
  const cost=gridCost(g,spec);
  if(cost.shape.some(n=>n>1e6)||cost.count>2e9)
    throw new LocalError('超过单轴 100 万或总计 20 亿体素。请缩小范围或调整间距。');
  return spec;
}
function refreshGridOptions() {
  ++gridRevision;gridBusy=false;acknowledgedGrid='';
  visible('doseWarning',false);text('applyOptions','应用参数');
  text('studyBudget','');
  visible('studySettings',studySelected());
  workspace.updateJumps();
  visible('selectionSettings',$('studyStorage').value==='standard');
  visible('doseSteps',$('dosePitch').value==='custom');
  visible('doseBounds',$('doseLocal').checked);
  const g=draftGeometry();
  message('doseIssue');message('optionError');
  if(!g.native)return;
  try {
    const spec=readGrid();
    const cost=spec?gridCost(g,spec):null;
    text('doseShape',(cost?cost.shape:g.shape).join(' × ')+' · '+
      fmt.format(cost?cost.count:voxelCount(g))+' 个剂量体素');
    const opts=readStudy(spec);
    if(opts){
      const estimate=estimateStudy(opts,cost,$('saveGrid').checked,draft.packets);
      text('doseCost',estimateText(estimate));
      text('doseNote','材料保留原始 CT。范围外不计分，计算时不会自动降低分辨率。估计未含输运引擎及中间文件。');
    }else{
    text('doseCost',cost?'预计额外占用内存 '+gridSize(cost.host)+
      (draft.engine==='cpu'?'':' · 显存 '+gridSize(cost.gpu))+' · 磁盘 '+gridSize(cost.disk):
      '逐体素匹配原始 CT 的方向、中心与边界。');
    text('doseNote',cost?'科研对照会同时保留原生全域计分。主报告显示原生结果，独立网格另存。':
         '材料网格保持原始分辨率，计算时不会自动降采样。');
    }
  } catch(err) {
    text('doseShape','');text('doseCost','');text('doseNote','');
    message('doseIssue',err.message);
  }
  refreshButtons();
}
function editGrid() {
  const g=draftGeometry(),spec=selectedGrid();
  visible('doseOptions',g.native);
  text('applyOptions','应用参数');
  gridBusy=false;acknowledgedGrid='';++gridRevision;
  if(!g.native)return;
  initStudy();
  $('dosePitch').options[0].textContent='与原始 CT 一致 · '+g.spacing.join(' × ');
  const d=gridSpacing(g,spec);
  const preset=d.every(v=>v===d[0])&&[.5,1,2].includes(d[0]);
  $('dosePitch').value=!spec||spec.spacing_mm==='native'?'native':preset?String(d[0]):'custom';
  $('doseLocal').checked=Boolean(spec?.bounds_rel_mm);
  axes.forEach((a,i)=>{
    $('dose'+a).value=d[i];
    const [lo,hi]=spec?.bounds_rel_mm?.[i]||[-g.half[i],g.half[i]];
    $('min'+a).value=lo;$('max'+a).value=hi;
  });
  refreshGridOptions();
}
const voxelCount = g=>g.shape[0]*g.shape[1]*g.shape[2];
function niceStep(span){
  if(!(span>0)||!Number.isFinite(span))return 1;
  const p=Math.pow(10,Math.floor(Math.log10(span))),f=span/p;
  return p*(f<=1?1:f<=2?2:f<=2.5?2.5:f<=5?5:10);
}

function toast(value) {
  clearTimeout(toastTimer);
  message('toast',value);
  toastTimer=setTimeout(()=>visible('toast',false),4300);
}

function safeLocal(path) {
  if (typeof path!=='string'||!path||/[\u0000-\u001f\\]/.test(path)) return '';
  try {
    const base=new URL('.',document.baseURI),url=new URL(path,base);
    if (url.origin!==base.origin || !/^https?:$/.test(url.protocol) || url.username || url.password ||
        !url.pathname.startsWith(base.pathname) || /%2e|%2f|%5c/i.test(url.pathname)) return '';
    return url.href;
  } catch { return ''; }
}

class LocalError extends Error {}
async function request(action, body, binary=false) {
  const url=safeLocal('api/'+action);
  if (!url) throw new LocalError('请从项目里的启动程序打开工作台。');
  const stop=new AbortController();
  const verifyStudy=action==='hospital'&&body?.action==='study';
  const timer=setTimeout(()=>stop.abort(),verifyStudy?180000:body===undefined&&!binary?9000:45000);
  try {
    const args={method:'GET',cache:'no-store',redirect:'error',credentials:'same-origin',
                signal:stop.signal,headers:{'X-Lattice':'1'}};
    if (body!==undefined) {
      args.method='POST';
      args.headers['Content-Type']='application/json';
      args.body=JSON.stringify(body);
    }
    const reply=await fetch(url,args);
    if(binary&&reply.ok&&reply.headers.get('Content-Type')==='application/octet-stream')
      return await reply.arrayBuffer();
    const result=await reply.json();
    if (!reply.ok || result?.error) {
      throw new LocalError(typeof result?.error==='string' ? result.error : '本机服务未能完成操作。');
    }
    if (!result || (body!==undefined && result.ok!==true)) throw new LocalError('本机服务返回了无法识别的结果。');
    return result;
  } catch(e) {
    if (e instanceof LocalError) throw e;
    throw new LocalError(e.name==='AbortError'?'本机服务响应超时，请先在运行记录中查看任务状态。':
      '暂时无法连接本机服务，请确认启动窗口仍在运行。');
  } finally {
    clearTimeout(timer);
  }
}

function sphereRadius(i,plan=draft?.plan){
  const b=plan?.spheres[i];
  return b?(b.diameter_mm??plan.targets[b.target].diameter_mm)/2:5;
}
function shellRadii(i){
  const r=sphereRadius(i),s=draft.plan?.sampling;
  if(s?.mode==='scaled')return [2*r,2.5*r];
  if(s?.mode==='custom')return [...new Set(s.ranges_mm.flat().filter(d=>d>0))].map(v=>r+v);
  return [r+5,r+7.5];
}
function validatePoints(points, geometry=null, owners=null, plan=null) {
  if (!Array.isArray(points) || points.length<(plan?1:2) || points.length>64)
    return {error:'需要 2～64 个球心。',bad:[]};
  const half=geometry&&Array.isArray(geometry.half)?geometry.half:null;
  const near=points.map(()=>Infinity);
  const same=points.map(()=>Infinity);
  if(owners&&(!Array.isArray(owners)||owners.length!==points.length||
              !owners.every(v=>Number.isInteger(v)&&v>=0)))
    return {error:'球心所属靶区无效。',bad:[]};
  const pairs=[];
  for (let i=0;i<points.length;i++) {
    const a=points[i];
    if (!Array.isArray(a) || a.length!==3 || !a.every(Number.isFinite))
      return {error:'请检查 '+pad(i)+' 号球心。三个坐标须为有限数字。',bad:[i]};
    if (half) {
      // CT points must leave the 12.5 mm sampling margin inside the native grid.
      const k=[0,1,2].find(k=>plan?(a[k]<-half[k]||a[k]>=half[k]):Math.abs(a[k])+12.5>half[k]+1e-9);
      if(k!==undefined&&plan)return {error:'请核对球心与 CT 边界。',bad:[i]};
      if (k!==undefined)
        return {error:pad(i)+' 号球心超出 CT 网格：'+ 'XYZ'[k] +' 坐标 '+mm(a[k])+
          ' 毫米，网格半宽 X '+num(half[0],2)+'、Y '+num(half[1],2)+'、Z '+num(half[2],2)+
          ' 毫米。球心须满足 |坐标| + 12.5 ≤ 半宽。',bad:[i]};
    } else if (a.some(x=>Math.abs(x)>130)) {
      return {error:'请检查 '+pad(i)+' 号球心。三个坐标须为 −130 到 130 之间的数字。',bad:[i]};
    }
    for (let j=0;j<i;j++) {
      const d=distance(a,points[j]);
      if(plan&&d+1e-9<sphereRadius(i,plan)+sphereRadius(j,plan))
        return {error:'晶格球发生重叠，请检查方案。',bad:[i,j]};
      if (!plan&&d<25.9-1e-12) {
        return {error:pad(j)+' 和 '+pad(i)+' 号球心只相距 '+mm(d)+' mm，需至少 25.9 mm。',bad:[i,j]};
      }
      near[i]=Math.min(near[i],d);
      near[j]=Math.min(near[j],d);
      if(owners&&owners[i]!==owners[j])continue;
      same[i]=Math.min(same[i],d);
      same[j]=Math.min(same[j],d);
      pairs.push([j,i,d]);
    }
  }
  const edges=pairs.filter(([a,b,d])=>d<=same[a]+1e-9 || d<=same[b]+1e-9);
  return {near,edges,bad:[],error:''};
}

function pointMaterial([x,y,z]) {
  if (draft.phantom!=='layers'||Math.abs(x)>110 || Math.abs(y)>110) return water;
  const item=inserts.find(s=>z>=s.lo && z<=s.hi);
  if (item && (Math.abs(x)===110 || Math.abs(y)===110 || z===item.lo || z===item.hi))
    return {...item,interface:true};
  return item || water;
}

const segmentLimit=8000,packetLimit=1100000;
const longConfig=cfg=>Boolean(cfg?.scoring || cfg?.long_run || cfg?.packets>segmentLimit);
const fixedStudy=cfg=>window.LatticeCompute.fixedStudy(state?.flight_capabilities,cfg);
const totalMode=cfg=>fixedStudy(cfg)&&cfg.flight!=='woodcock';
const totalInput=()=>totalMode(draft)&&draft.points.length>0;
const regionalMode=cfg=>cfg?.adaptive===true&&cfg.scoring?.precision==='regional-v1';
function packetRange() {
  return draft?.adaptive ? {min:regionalMode(draft)?4000:700,max:packetLimit,step:100} : {min:100,max:packetLimit,step:50};
}
function perPacket(cfg) {
  const count=cfg.points.length;
  return count?24*count*Math.ceil(400/count):0;
}
function toPackets(target) {
  const {step}=packetRange();
  return perPacket(draft)?Math.max(packetRange().min,Math.ceil(target/(perPacket(draft)*step))*step):(draft.packets||packetRange().min);
}
function photonText(n) {
  return n>=1e8?num(n/1e8,6)+' 亿光子':num(n/10000,2)+' 万光子';
}
function validPackets(n,range=packetRange()) {
  return Number.isInteger(n) && n>=range.min && n<=range.max && n%range.step===0;
}
function packetsChanged() {
  if (!draft) return;
  const input=$('packets').valueAsNumber,range=packetRange(),total=totalInput();
  const n=total?toPackets(input):input;
  const ok=validPackets(n,range)&&(!total||Number.isSafeInteger(input)&&input>0);
  draft.packets=ok?n:null;
  $('packets').setAttribute('aria-invalid',String(!ok));
  $('fewer').disabled=ok && n<=range.min;
  $('more').disabled=ok && n>=range.max;
  const photons=perPacket(draft)*n;
  const prefix=(draft.engine==='pair'?'每端':'')+(draft.adaptive?'最多':'');
  text('fluence',ok?prefix+photonText(photons):'—');
  if(!draft.points.length)text('fluence','待布球');
  text('runSummary',!draft.points.length?'请先布球':ok?
    total?'实际模拟 '+fmt.format(photons)+' 个光子':fmt.format(n)+' 包 · '+$('fluence').textContent:
    total?'请核对光子总数':'请核对光子包数');
  text('packetAction',total?'修改总数':'修改包数');
  $('packetShortcut').title=total?'跳至光子总数设置':'跳至光子包数设置';
  $('fluence').title=ok&&draft.points.length?prefix+fmt.format(photons)+' 个入射光子':'';
  const force=ok&&n>segmentLimit,sync=draft.adaptive&&draft.engine==='pair';
  if(force||sync||extraCheckpoints||draft.scoring)draft.long_run=true;
  else delete draft.long_run;
  $('longRun').checked=Boolean(draft.long_run);
  $('longRun').disabled=force||sync||!!draft.scoring;
  $('longRun').parentElement.hidden=totalMode(draft);
  for(const b of $('presets').querySelectorAll('button')){
    const target=Number(b.dataset.photons),count=toPackets(target);
    b.setAttribute('aria-pressed',String(target===photonTarget));
    b.title=(total?'实际模拟 ':fmt.format(count)+' 包 · ')+prefix+fmt.format(perPacket(draft)*count)+' 个入射光子';
  }
  message('packetError',ok?'':total?'请输入 1～'+fmt.format(range.max*perPacket(draft))+' 的整数。':
    '请输入 '+range.min+'～'+fmt.format(range.max)+' 的整数，按 '+range.step+' 包递增。');
  const continuous=totalMode(draft);
  message('longHint',continuous?'GPU 连续计算，自动保存已核验进度。':draft.scoring?'按所选网格计分，每段提交后可续算。':ok&&draft.long_run?
    (sync?'双端按误差停止，自动分段并同步检查。':force?'超过 8,000 包，自动分段。':'分段计算。')+(photonTarget?'按包向上取整，':'')+'每段保存后可续算。':'');
  text('packetHint',regionalMode(draft)?'同时检查各区域与近邻球峰谷。20 段起每 10 段复查，连续 3 次达标才提前结束。':
    total?(ok&&photons!==input?'为保留完整误差统计，向上取整至 '+fmt.format(photons)+' 个光子。':'输入目标总数，后台自动统计剂量和误差。'):
    draft.adaptive&&draft.scoring?'按各区误差目标同步判断，600 包起连续两次达标后停止。详见更多参数。':draft.adaptive?'提前停止要求分区相对标准误 ≤ 1.25%，各取样点 ≤ 5%。'+(draft.long_run?'分区包含中点汇总及可用的靶区。所有计算端连续两次达到目标后停止。':'按三个球形分区及各取样点判断。'):
       '固定包数。每包 '+fmt.format(perPacket(draft))+' 个入射光子。');
  const devices=draft.engine==='pair'?2:1,count=voxelCount(draftGeometry());
  const extra=draft.dose_grid?gridCost(draftGeometry(),draft.dose_grid).disk:0;
  const bytes=(devices*count*(draft.save_grid?12:4)+extra)/1e6;
  if(draft.scoring&&ok){
    const estimate=estimateStudy(draft.scoring,gridCost(draftGeometry(),selectedGrid()),draft.save_grid,draft.packets);
    text('costBrief',(estimate.upper?'文件上限 ':'文件约 ')+gridSize(estimate.budget));
    text('cost',storageNames[draft.scoring.storage||'standard']+'模式 · '+estimateText(estimate)+' · 未含临时文件及引擎');
  }else{
    const nativePeak=Math.max(devices*(36*count+64000000)+500000000,
      count>=300**3?devices*1200000000+500000000:0);
    const required=(Math.ceil((nativePeak+extra)/1e8)/10).toFixed(1)+' GB';
    text('costBrief',!ok?'':draft.long_run?'至少预留 '+required:'网格约 '+sizeText(bytes));
    text('cost',draft.long_run?'请预留至少 '+required+' · 含续算临时文件':
         '网格约 '+sizeText(bytes)+' · 报告另存本机');
  }
  $('packets').title=$('packetHint').textContent;
  $('longRun').title=$('longHint').textContent;
  $('costBrief').title=$('cost').textContent;
  refreshButtons();
}
function setCount(n) {
  const range=packetRange(),total=totalInput(),unit=perPacket(draft);
  Object.assign($('packets'),total?{min:1,max:range.max*unit,step:1}:range);
  $('packets').classList.toggle('total-count',total);
  $('packets').value=Number.isFinite(n)?String(total?(photonTarget||unit*n):n):'';
  $('adaptive').checked=draft.adaptive;
  const showPrecision=!!draft.scoring&&draft.adaptive&&!CT?.read_only;
  const incompatible=draft.scoring?.storage==='compact'||(draft.scoring?.segment_packets??100)!==100;
  visible('regionalOptions',showPrecision);
  $('regionalPrecision').checked=regionalMode(draft);
  $('regionalPrecision').disabled=!showPrecision||incompatible;
  text('regionalNote',incompatible?'需标准或完整保存，每段 100 包':
    regionalMode(draft)?'至少 4,000 包':'勾选后至少 4,000 包');
  text('packetLabel',total?'目标光子总数':draft.adaptive?'光子包数上限':'光子包数');
  $('fewer').setAttribute('aria-label',total?'减少光子总数':'减少光子包数');
  $('more').setAttribute('aria-label',total?'增加光子总数':'增加光子包数');
  packetsChanged();
}
function stepCount(dir) {
  if(locked())return;
  photonTarget=0;
  const {min,max,step}=packetRange();
  const old=totalInput()?draft.packets:$('packets').valueAsNumber;
  const n=Number.isFinite(old)?(dir>0?Math.floor(old/step)+1:Math.ceil(old/step)-1)*step:min;
  setCount(clamp(n,min,max));
}

function applyFlight(cfg) {
  if(cfg.engine==='pair')return {problem:'新建计算请选择 GPU 或 CPU。'};
  const mode=CT?.read_only?'standard':window.LatticeCompute.resolve(state?.flight_capabilities,cfg,savedFlight);
  if(mode==='standard')delete cfg.flight;
  else cfg.flight=mode;
  return {problem:''};
}
function renderExecution() {
  pressed('engine','value',draft.engine);
  applyFlight(draft);
  text('engineHint',{
    gpu:'显卡负责粒子输运与剂量计分。',
    cpu:'用多线程 Geant4 计算参考剂量。',
    pair:'使用同一组输入，依次运行 GPU 和 Geant4。'
  }[draft.engine]);
  $('engine').title=$('engineHint').textContent;
  text('advancedLabel',(draft.engine==='gpu'?'':draft.threads+' 线程 · ')+
       (draft.save_grid?'保留原始网格':'种子 '+draft.seed));
  text('outputPath',state.output || '请在运行记录中查看结果目录');
  setCount(draft.packets);
}
const workspace=window.mountWorkspace({
  $, text, click, bind, visible, make, openDialog, getCases:()=>state?.cases||[]
});
const tps=window.mountTPS({$,text,visible,make,openPlanEditor,longConfig,geometryOf});
const flow=window.mountWorkflow({$,text,visible,make,resumeJob,safeLocal,geometryOf,spectra,locked,perPacket,
  onSelectResult(job){
    // Browsing a result must not load its parameters into the current plan.
    if(!active&&location.hash.startsWith('#view=')&&window.LatticeSession.sameRequest(job.config,draft))
      replaceEntry('#view='+job.id);
    if(!active&&notice&&notice.id!==job.id){
      notice=null;jobFingerprint='';visible('job',false);
    }
  }
});
window.WaterLab.bind(request);
window.addEventListener('hospital-view',()=>{if(draft)refreshButtons();});
function refreshButtons() {
  const hold=locked();
  message('engineNotice',draft?.engine==='pair'&&!active?'已载入历史对照。新建计算请选择 GPU 或 CPU。':'');
  const ready=online&&state?.environment?.state==='ready';
  $('fields').disabled=hold;
  $('reset').disabled=hold;
  $('run').disabled=window.HospitalReview.active()||hold||!ready||draft?.engine==='pair'||!draft?.points.length||!validPackets(draft?.packets);
  $('openPlan').disabled=hold||!online||!CT||CT.read_only===true||!geometryOf(CT).native;
  $('flowPlans').disabled=$('openPlan').disabled;
  $('advanced').disabled=Boolean(CT?.read_only);
  $('import').disabled=hold||Boolean(CT);
  $('ctReadState').textContent=!CT?'':CT.read_only?'仅 CT · 只读':!geometryOf(CT).native?'旧版网格 · 只读':hold?'只读浏览':'';
  $('spectrum').disabled=Boolean(draft?.plan);
  $('studyEstimate').disabled=!draft?.points.length||gridBusy;
  $('edit').disabled=hold||Boolean(CT);
  $('applyPoints').disabled=hold || Boolean($('pointDialog').open && !$('pointError').hidden);
  $('applyOptions').disabled=hold||gridBusy;
  $('doctor').disabled=!online||hold||state?.environment?.state==='checking';
  $('addCase').disabled=$('doctor').disabled;
  $('cancel').disabled=Boolean(lock)||!online||Number(active?.progress)>76;
  $('pause').disabled=$('cancel').disabled||Boolean(active?.live?.pausing);
  $('resume').disabled=hold||!ready;
  $('quit').disabled=Boolean(lock)||!online||taskActive();
  $('openDir').disabled=!online||Boolean(lock);
  $('records').querySelectorAll('button').forEach(b=>{
    b.disabled=Boolean(lock)||!online||(b.dataset.act==='load'&&hold)||(b.dataset.act==='resume'&&(hold||!ready));
  });
  ['previous','next','point','minus','plus','home','fit','lines','shells','numbers'].forEach(id=>$(id).disabled=!draft);
  if(!draft?.points.length)for(const id of ['point','previous','next'])$(id).disabled=true;
  if(state?.influence)lastStudy=state.influence;
  $('influenceRunning').hidden=!lastStudy;
  $('influenceRunning').disabled=!online||Boolean(lock);
  if(lastStudy)text('influenceRunning',state?.influence?'查看筛选 · '+lastStudy.progress+'%':'查看上次筛选');
  const run=state?.influence?'晶格优化中':state?.linac?'水箱模拟中':lock==='run'?'正在提交':(importing()?'等待导入窗口':taskActive()?'任务运行中':!online?'连接本机服务':
            !ready?(state?.environment?.state==='error'?'请先检查环境':'正在检查环境'):
            {gpu:'开始 GPU 模拟',cpu:'开始 CPU 模拟',pair:'请选择 GPU 或 CPU'}[draft?.engine] || '准备模拟');
  text('runLabel',CT?.read_only?'仅浏览 CT':draft&&!draft.points.length?'请先布球':run);
  workspace.update({ct:CT,isNative:Boolean(CT&&geometryOf(CT).native),draft,
    historyCount:state?.history?.length||0,busy:Boolean(active)});
  const screen={ct:CT,draft,state,active,online,pendingId:watch?.id};
  if(!active&&notice){
    const latest=state.history.find(j=>j.id===notice.id);
    // Never retain actions for a deleted record or cover another plan with it.
    if(!latest||!window.LatticeSession.sameRequest(latest.config,draft)){
      notice=null;jobFingerprint='';visible('job',false);
    }else notice=latest;
  }
  const saved=flow.update(deferredActive?{...screen,active:null}:screen);
  tps.update({...screen,saved});
  if(draft)showJob(saved);
}
function makeLegend() {
  const holder=$('legend');
  holder.replaceChildren();
  const add=(label,color,kind='',tip='')=>{
    const item=make('span'),swatch=make('i',undefined,kind);
    swatch.style.setProperty('--swatch',color);
    item.append(swatch,document.createTextNode(label));
    if (tip) item.title=tip;
    holder.appendChild(item);
  };
  add('核心球',colors.core,'sphere',draft.plan?'逐球按方案直径显示':'球半径 5 mm');
  add('当前球',colors.selected,'sphere');
  if ($('shells').checked) add('球壳',colors.shell,'ring',draft.plan?'按方案球壳显示':'半径 10 和 12.5 mm');
  if (!patient()) add('水',colors.water,'','水，1.00 g/cm³');
  if (draft.phantom==='layers') inserts.forEach(s=>add(s.name,colors[s.kind],'',s.name+'，'+s.density.toFixed(2)+' g/cm³'));
  text('metric',draft.points.length+' 个球心'+($('lines').checked?' · '+proximity.edges.length+' 条近邻线':''));
}

function selectPoint(i) {
  if (!draft) return;
  const n=draft.points.length;
  if(!n){
    selected=0;
    for(const a of 'XYZ')text('coord'+a,'—');
    text('pickMaterial','已导入影像及轮廓');
    text('nearest','请先选择或创建布球方案');
    requestDraw();return;
  }
  selected=(i+n)%n;
  $('point').selectedIndex=selected;
  const p=draft.points[selected];
  p.forEach((x,j)=>{
    const key='coord'+'XYZ'[j];
    text(key,mm(x)); $(key).title=String(x)+' mm';
  });
  let label='',color=colors.selected;
  if (patient()) {
    label='X 患者左 · Y 患者后 · Z 头侧';
  } else {
    const m=pointMaterial(p);
    label=m.interface?'球心位于'+m.name+'与水的交界处':'球心处为'+m.name+' · '+m.density.toFixed(2)+' g/cm³';
    color=colors[m.kind];
  }
  text('pickMaterial',label);
  $('pickMaterial').style.setProperty('--swatch',color);
  text('nearest',n>1?'最近球心相距 '+num(proximity.near[selected],2)+' mm':'单球 · 无近邻中点');
  requestDraw();
}
function updatePoints() {
  $('point').replaceChildren(...draft.points.map((p,i)=>new Option('球心 '+pad(i),String(i))));
  pressed('layout','value',draft.layout);
  const n=draft.points.length;
  $('layout').querySelector('[data-value="custom"]').textContent=draft.layout==='custom'&& !patient()?n+' 点自定义':'自定义';
  $('layout').querySelector('[data-value="custom"]').title=custom?'打开上次自定义布点':'编辑当前坐标';
  let i=0;
  if (n && CT && Number.isFinite(CT.z_mm)) {
    const center=[0,1,2].map(a=>draft.points.reduce((sum,p)=>sum+p[a],0)/draft.points.length);
    const score=p=>Math.abs(p[2]-CT.z_mm)+distance(p,center)*1e-10;
    draft.points.forEach((p,j)=>{ if (score(p)<score(draft.points[i])) i=j; });
  }
  selected=i;
  resetView();
  syncPatient();
  selectPoint(i);
}
function updateGridText() {
  const g=draftGeometry(),count=voxelCount(g);
  let protocol='剂量网格边长 1 mm';
  if(draft?.phantom==='case'){
    protocol=g.native?('原生 CT 网格 '+g.shape.join(' × ')+' · 体素 '+g.spacing.join(' × ')+' mm'):
      ('旧版 300 mm 立方 · 1 mm 剂量网格'+(g.legacyPitch>1?' · 材料 '+g.legacyPitch+' mm':' · 材料 1 mm'));
  }
  if(draft?.dose_grid)protocol+=' · '+(draft.dose_grid.bounds_rel_mm?'局部':'全域')+
    '计分对照 '+gridSpacing(g,draft.dose_grid).join(' × ')+' mm';
  if(draft?.scoring)protocol+=' · '+(selectedGrid().bounds_rel_mm?'局部':'全域')+
    '计分 '+gridSpacing(g,selectedGrid()).join(' × ')+' mm · '+storageNames[draft.scoring.storage||'standard']+'保存';
  const beam=draft?.plan?.beam;
  let source='XZ 平面 24 向 · 圆束直径 10 mm';
  if(beam){
    const count=beam.mode==='preset'?24:(beam.mode==='arc'?beam.count:beam.directions.length);
    const diam=draft.plan.spheres.map((b,i)=>b.beam_mm??(beam.linked?2*sphereRadius(i):beam.diameter_mm));
    const range=new Set(diam).size===1?mm(diam[0]):mm(Math.min(...diam))+'～'+mm(Math.max(...diam));
    const direction=beam.mode==='sweep'?beam.arcs.length+(beam.tilts?.some(t=>t[0])?' 条弧含斜面':' 条连续弧')+
      ' · '+[...new Set(beam.arcs.map(a=>a[0]))].join('/')+(beam.angular_weights?' · 分段强度':'') :
      beam.mode==='vectors'?count+' 个自定义方向':'XZ 平面 '+count+' 向';
    source=direction+' · 束径 '+range+' mm';
  }else if(!draft?.points.length)source='待布球';
  text('protocol',source+' · '+protocol);
  const spec=selectedGrid();
  text('gridBrief',(spec?.bounds_rel_mm?'局部 · ':'')+
    (spec?.spacing_mm==='native'||!spec?'原生 ':'')+gridSpacing(g,spec).join(' × ')+' mm');
  if($('energyNote')){
    const mb=(draft?.scoring?gridCost(g,selectedGrid()).count:count)*8/1e6;
    text('energyNote','默认保存剂量与报告。勾选后每端另存约 '+sizeText(mb)+' 的双精度原始网格。');
  }
  $('fit').title=draft?.phantom==='case'?'切换完整 CT 网格与晶格视图':'切换完整水箱与晶格视图';
}
function configure(config,keepTarget=false,resetCompute=false) {
  const next=copy(config);
  const ct=next.phantom==='case'?(state.cases||[]).find(c=>c.id===next.case_id):null;
  if (next.phantom==='case' && !ct) throw new LocalError('本机未找到对应的 CT 项目。');
  const fresh=ct&&!ct.read_only&&geometryOf(ct).native&&
    (resetCompute||config===state.defaults||(keepTarget&&ct.id!==draft?.case_id));
  if(!ct||ct.read_only||!geometryOf(ct).native){
    delete next.scoring;delete next.dose_grid;
  }else if(fresh){
    delete next.dose_grid;
    next.scoring=defaultStudy();
  }
  if(next.plan&&(!ct||ct.id!==next.plan.case_id||ct.digest!==next.plan.case_sha256)){
    delete next.plan;delete next.plan_sha256;
    if(next.spectrum==='custom')next.spectrum='6mv';
  }
  if(next.plan){
    if(!next.scoring||!next.plan_sha256||JSON.stringify(next.points)!==JSON.stringify(next.plan.spheres.map(b=>b.center_mm)))
      throw new LocalError('方案与计分或坐标不一致，请重新载入方案。');
    next.point_targets=next.plan.spheres.map(b=>b.target);
  }else if(ct?.point_targets)next.point_targets=copy(ct.point_targets);
  else delete next.point_targets;
  const pending=ct&&geometryOf(ct).native&&!next.plan&&!ct.points.length&&!next.points.length;
  const issues=pending?{near:[],edges:[],bad:[],error:''}:validatePoints(next.points,ct?geometryOf(ct):null,next.point_targets,next.plan);
  if (issues.error) throw new LocalError(issues.error);
  if (!Object.hasOwn(modes,next.engine) || !Object.hasOwn(media,next.phantom) ||
      !Object.hasOwn(spectra,next.spectrum) || !['seven','cube','custom'].includes(next.layout))
    throw new LocalError('这份参数与当前版本的工作台不匹配。');
  if (ct && !next.plan && JSON.stringify(ct.points)!==JSON.stringify(next.points))
    throw new LocalError('该项目的球心已变更，请从本机数据中重新选择。');
  if (ct && draft && !patient()) previousFree=copy(draft);
  if(!keepTarget){
    extraCheckpoints=Boolean(!next.scoring&&next.long_run&&next.packets<=segmentLimit);
    photonTarget=0;
  }
  // Preserve older no-field = standard semantics only for a loaded GPU run.
  // Never carry that pin to a different case, an ordinary template or a new plan.
  if(!keepTarget){
    savedFlight=ct&&!ct.read_only&&next.engine==='gpu'&&!resetCompute&&config!==state.defaults
      ? next.flight??'standard' : null;
  }else if(!ct||ct.read_only||ct.id!==draft?.case_id||ct.digest!==CT?.digest||
           next.plan_sha256!==draft?.plan_sha256){
    savedFlight=null;
  }
  draft=next;
  CT=ct;
  proximity=issues;
  showStructures();
  updateGridText();
  if (!ct && next.layout==='custom') custom=copy(next.points);
  $('phantom').value=next.phantom;
  visible('planTools',Boolean(ct&&!ct.read_only&&geometryOf(ct).native));
  text('planLabel',ct?.read_only?'未找到 RTSTRUCT，当前仅可浏览 CT':next.plan?next.plan.name+' · v'+next.plan.revision+' · '+next.points.length+' 球':
       pending?'已核对轮廓，等待布球':next.points.length+' 个球心 · '+proximity.edges.length+' 条近邻线');
  text('openPlan',next.points.length?'编辑布球':'开始布球');
  visible('customSpectrum',next.spectrum==='custom');
  $('spectrum').value=next.spectrum;
  visible('layoutGroup',!patient());
  visible('casePanel',patient());
  visible('edit',!patient());
  updatePoints();
  if(photonTarget)draft.packets=toPackets(photonTarget);
  renderExecution();
  message('configError');
}
function useLayout(name,points) {
  if (locked()||patient()) return;
  configure({...draft,layout:name,points},true);
}
function useCase(entry) {
  if (locked()||!entry) return;
  if(draft.case_id===entry.id)return;
  const next={...draft,phantom:'case',case_id:entry.id,layout:'custom',points:entry.points};
  if(draft.case_id!==entry.id)delete next.dose_grid;
  configure(next,true);
  replaceEntry(modelEntry());
}
function chooseModel() {
  if (locked()) return;
  const model=$('phantom').value;
  if (model==='case') {
    try {
      useCase(state.cases.find(x=>x.id===$('caseSelect').value)||state.cases[0]);
    } catch(e) {
      $('phantom').value=draft?.phantom||'water';
      message('configError',e instanceof LocalError?e.message:'该 CT 项目无法载入。');
    }
  } else {
    const next={...draft,phantom:model};
    delete next.case_id;
    delete next.dose_grid;
    if (patient()) {
      next.layout=previousFree?.layout||'seven';
      next.points=previousFree?.points||state.presets.seven;
    }
    configure(next,true);
    replaceEntry(modelEntry());
  }
}
let catalogKey='';
function refreshCases() {
  const cases=state.cases||[];
  const key=JSON.stringify(cases);
  if (key===catalogKey) return;
  if (draft && (locked() || protectedView())) return;
  const lastId=$('caseSelect').value;
  const oldOption=[...$('phantom').children].find(o=>o.value==='case');
  if (cases.length && !oldOption) $('phantom').prepend(new Option('人体 CT','case'));
  if (!cases.length && oldOption) oldOption.remove();
  $('caseSelect').replaceChildren(...cases.map(c=>new Option(c.title,c.id)));
  $('caseSelect').value=cases.some(c=>c.id===lastId)?lastId:cases[0]?.id||'';
  visible('caseHelp',cases.length>0);
  if (patient()) {
    const fresh=cases.find(c=>c.id===draft.case_id);
    if (!fresh || JSON.stringify(fresh)!==JSON.stringify(CT)) {
      if (fresh?.digest && fresh.digest===CT.digest) {
        // Importing a second copy can rename this catalog entry. Its input
        // is unchanged, including a saved plan that overrides imported points.
        CT=fresh;
        syncPatient();
      } else if (fresh) {
        const next={...draft,points:fresh.points,scoring:defaultStudy()};
        delete next.dose_grid;
        configure(next,true);
        replaceEntry(modelEntry());
        toast('当前 CT 项目已更新，请确认球心和材料后再运行。');
      } else {
        const next={...draft,phantom:'water',layout:'seven',points:state.presets.seven};
        delete next.case_id;
        delete next.dose_grid;
        configure(next,true);
        replaceEntry(modelEntry());
        message('configError','之前选中的 CT 项目已不可用，已切换到七点水箱。请核对当前设置。');
      }
    }
  } else if (draft) {
    $('phantom').value=draft.phantom;
    if (cases.length) toast('本机 CT 列表已更新。可在“模拟对象”中选择项目。');
  }
  catalogKey=key;
}

function syncPatient() {
  visible('loadingPlot',false);
  if (CT) {
    $('caseSelect').value=CT.id;
    const g=geometryOf(CT),info=[];
    if (Number.isFinite(CT.gtv_ml)) info.push('靶区体积 '+num(CT.gtv_ml,2)+' mL');
    info.push(draft.points.length+' 个球心');
    if (Array.isArray(CT.ct) && CT.ct.length===3 && CT.ct.every(Number.isInteger)) info.push('原始 CT '+CT.ct.join(' × '));
    if (g.native) info.push('原生网格 '+g.shape.join(' × ')+'（体素 '+g.spacing.join(' × ')+' mm，范围 '+g.extent.map(mm).join(' × ')+' mm）');
    else info.push('旧版 300 mm 立方 · 1 mm 计分 · 材料 '+g.legacyPitch+' mm');
    if (CT.note) info.push(String(CT.note));
    text('caseInfo',info.join(' · '));
  }
  visible('model',!CT);
  visible('ctBoard',Boolean(CT));
  $('workspace').classList.toggle('ct-only',Boolean(CT?.read_only));
  window.mountLatticeCT({ct:CT,request,current:draft});
}
const font='"Microsoft YaHei UI","Microsoft YaHei",sans-serif';
const radians=Math.PI/180;
const startAngle={yaw:34,pitch:16};
let view={...startAngle,kind:'3d',zoom:1,dx:0,dy:0,full:false};
let paintQueued=false,drag=null,hot=-1,lastProjection=null;
const canvas=$('plot');
const ctx=canvas.getContext('2d');
function setupSurface(c) {
  const w=c.clientWidth,h=c.clientHeight;
  if (!(w>0 && h>0)) return null;
  const ratio=clamp(window.devicePixelRatio||1,1,3);
  const px=Math.round(w*ratio),py=Math.round(h*ratio);
  if (c.width!==px || c.height!==py) {c.width=px;c.height=py;}
  const pen=c.getContext('2d');
  pen.setTransform(px/w,0,0,py/h,0,0);
  pen.clearRect(0,0,w,h);
  pen.lineJoin='round';
  pen.lineCap='round';
  return {w,h,pen};
}
function circle(g,x,y,r,fill,line,width=1) {
  if (r<=0) return;
  g.beginPath(); g.arc(x,y,r,0,Math.PI*2);
  if (fill) {g.fillStyle=fill;g.fill();}
  if (line) {g.lineWidth=width;g.strokeStyle=line;g.stroke();}
}
function stroke(g,a,b,color,size=1) {
  g.beginPath();g.moveTo(a[0],a[1]);g.lineTo(b[0],b[1]);
  g.strokeStyle=color;g.lineWidth=size;g.stroke();
}
function label(g,title,x,y,color,size=12,align='center',weight=500) {
  g.font=weight+' '+size+'px '+font;g.textAlign=align;g.textBaseline='middle';
  g.fillStyle=color;g.fillText(title,x,y);
}
function ruler(g,k,h,onCT=false) {
  const amount=[500,200,100,50,25,20,10,5,2,1].find(v=>v*k<=84)||1;
  const x=onCT?15:22,width=amount*k,y=h-20;
  const color=onCT?'#f2fafc':'#c4d9e7';
  if (onCT) {
    g.fillStyle='#0a121bbb';g.fillRect(x-9,y-32,Math.max(width,49)+18,46);
  }
  stroke(g,[x,y],[x+width,y],color,1.5);
  for (const x0 of [x,x+width]) stroke(g,[x0,y-6],[x0,y+1],color,1.5);
  label(g,amount+' mm',x+Math.max(width,49)/2,y-17,color,12);
}
function requestDraw() {
  if (!draft || paintQueued) return;
  paintQueued=true;
  requestAnimationFrame(()=>{
    paintQueued=false;
    if (!draft) return;
    if (!CT) drawModel();
  });
}
function viewAngles() {
  const a=radians*view.yaw,b=radians*view.pitch;
  const ca=Math.cos(a),sa=Math.sin(a),cb=Math.cos(b),sb=Math.sin(b);
  // u and v are orthogonal unit vectors in the image plane.
  return {u:[ca,sa,0],v:[-sa*sb,ca*sb,cb],eye:[sa*cb,-ca*cb,sb]};
}
function bounds(a,z0,z1) {
  return Array.from({length:8},(_,m)=>[(m&1)?a:-a,(m&2)?a:-a,(m&4)?z1:z0]);
}
const fullHalf=()=>patient()?geometryOf(CT).half:[150,150,150];
const boxVertices=half=>Array.from({length:8},(_,m)=>[(m&1)?half[0]:-half[0],(m&2)?half[1]:-half[1],(m&4)?half[2]:-half[2]]);
function projection(w,h) {
  const {u,v,eye}=viewAngles();
  const narrow=w<460;
  const points=view.full||!draft.points.length?boxVertices(fullHalf()):draft.points;
  const xs=points.map(p=>dot(p,u)),ys=points.map(p=>dot(p,v));
  const left=Math.min(...xs),right=Math.max(...xs),low=Math.min(...ys),high=Math.max(...ys);
  const pad=view.full?6:Math.max(17,...draft.points.map((_,i)=>Math.max(...shellRadii(i))+4));
  const bw=Math.max(55,right-left+2*pad),bh=Math.max(55,high-low+2*pad);
  const base=Math.max(.12,Math.min((w-(narrow?34:76))/bw,(h-(narrow?103:123))/bh));
  const k=base*view.zoom;
  const ox=w/2+view.dx-(left+right)*.5*k,oy=h/2+view.dy+(low+high)*.5*k;
  const project=p=>[ox+k*dot(p,u),oy-k*dot(p,v),dot(p,eye)];
  return {project,k,eye,w,h,base,u,v};
}
function polygon(points,fill) {
  ctx.beginPath();
  points.forEach(([x,y],i)=>{if (i===0) ctx.moveTo(x,y); else ctx.lineTo(x,y);});
  ctx.closePath();
  ctx.fillStyle=fill;ctx.fill();
}
const faces=[[0,1,3,2],[4,5,7,6],[0,4,6,2],[1,5,7,3],[0,1,5,4],[2,3,7,6]];
const outlines=[[0,1],[2,3],[4,5],[6,7],[0,2],[1,3],[4,6],[5,7],[0,4],[1,5],[2,6],[3,7]];
function drawBox(m,vertices,fill,edge,lineWidth) {
  const projected=vertices.map(m.project);
  // Only the three faces toward the viewer are tinted, including at grazing incidence.
  const visibleFaces=[m.eye[2]>0?1:0,m.eye[0]>0?3:2,m.eye[1]>0?5:4];
  for (const f of visibleFaces) polygon(faces[f].map(i=>projected[i]),fill);
  for (const [a,b] of outlines) stroke(ctx,projected[a],projected[b],edge,lineWidth);
}
function drawReference(m) {
  const {project:f}=m;
  const half=fullHalf();
  drawBox(m,boxVertices(half),'#81cceb09','#81b7ca80',1.2);
  if (draft.phantom==='layers') {
    const sorted=[...inserts].sort((p,q)=>m.eye[2]*(p.lo-q.lo));
    for (const s of sorted) drawBox(m,bounds(110,s.lo,s.hi),colors[s.kind]+'55',colors[s.kind]+'d9',1.04);
  }
  const span=Math.max(half[0],half[1],half[2]);
  const step=niceStep(span/(m.k>1.05?15:6));
  const major=niceStep(span/3);
  const grid=view.kind==='xz'?([a,b])=>[a,0,b]:view.kind==='yz'?([a,b])=>[0,a,b]:([a,b])=>[a,b,0];
  const line=(p,q,c,w)=>stroke(ctx,f(grid(p)),f(grid(q)),c,w);
  const plane=view.kind==='xz'?[0,2]:view.kind==='yz'?[1,2]:[0,1];
  const ha=half[plane[0]],hb=half[plane[1]];
  const strongAt=v=>Math.abs(v)<1e-9||Math.abs(v-major*Math.round(v/major))<1e-6*Math.max(1,major);
  const countA=Math.floor(ha/step+1e-9),countB=Math.floor(hb/step+1e-9);
  for (let i=-countA;i<=countA;i++) {
    const x=i*step,strong=strongAt(x);
    const shade=x===0?'#6395aa9c':strong?'#6095ae66':'#6499ad42';
    const width=x===0?1.2:(strong ? .89 : .62);
    line([x,-hb],[x,hb],shade,width);
  }
  for (let j=-countB;j<=countB;j++) {
    const y=j*step,strong=strongAt(y);
    const shade=y===0?'#6395aa9c':strong?'#6095ae66':'#6499ad42';
    const width=y===0?1.2:(strong ? .89 : .62);
    line([-ha,y],[ha,y],shade,width);
  }
}
function drawAxes({w,h,u,v,eye}) {
  const n=w<480?25:31;
  const bx=n+21,top=n+(w<480?67:76),bottom=h-n-72;
  const free=y=>Math.min(...lastProjection.centers.map(p=>Math.hypot(p.x-bx,p.y-y)));
  const by=free(top)<n+20 && free(bottom)>free(top)?bottom:top;
  const items=['X','Y','Z'].map((t,i)=>({t,i,depth:eye[i],dx:u[i],dy:-v[i],color:['#ff937d','#60dbb9','#73b7ff'][i]}));
  for (const a of items.sort((p,q)=>p.depth-q.depth)) {
    const l=Math.hypot(a.dx,a.dy);
    if (l<.12) continue;
    const px=bx+a.dx*n,py=by+a.dy*n;
    const tx=px+11*a.dx/l,ty=py+11*a.dy/l;
    stroke(ctx,[bx,by],[px,py],a.color,1.9);
    circle(ctx,px,py,2.4,a.color);
    label(ctx,a.t,tx,ty,a.color,12,'center',700);
  }
  circle(ctx,bx,by,3.45,'#416173','#fff',1.3);
}
function drawCore({x,y,id},m) {
  const r=sphereRadius(id)*m.k,chosen=id===selected;
  if (x<-3*r-24 ||x>m.w+3*r+24|| y<-3*r-24|| y>m.h+3*r+24) return;
  const edge=chosen?'#a8430b':'#066c74';
  if ($('shells').checked) {
    for(const edge of shellRadii(id).reverse())
      circle(ctx,x,y,edge*m.k,chosen?'#ed9b3119':'#21839c0e',chosen?'#c76a1f8c':'#3a94ac74',.9);
  }
  const g=ctx.createRadialGradient(x-r*.33,y-r*.4,r*.045,x,y,r);
  const stops=chosen?['#ffefd0','#fcb452','#f28b36','#c05616','#aa4613']:
                      ['#edfff9','#75efdc','#29c1b1','#0c898d','#19606f'];
  [0,.22,.52,.9,1].forEach((t,i)=>g.addColorStop(t,stops[i]));
  ctx.save();
  ctx.shadowColor=chosen?'#87381233':'#123a4d35';ctx.shadowBlur=4;ctx.shadowOffsetY=2;
  circle(ctx,x,y,r,g,edge,Math.min(.78,r*.15));
  ctx.restore();
  if (chosen || id===hot) {
    const rr=Math.max(8,r+3.7);
    circle(ctx,x,y,rr,null,'#ffffffce',3.2);
    circle(ctx,x,y,rr,null,chosen?'#d07123':'#067a77',1.25);
  }
}
function drawIndex({x,y,id},m) {
  const chosen=id===selected,r=m.k*sphereRadius(id);
  if (!chosen && id!==hot && !$('numbers').checked) return;
  if (x<0||y<0||x>m.w||y>m.h) return;
  if (r>=12 && $('numbers').checked) {
    ctx.save();
    ctx.shadowColor='#0c2539';ctx.shadowBlur=4;
    label(ctx,pad(id),x,y,'#fff',12,'center',600);
    ctx.restore();
    return;
  }
  const tx=clamp(x+(x>m.w*.78?-1:1)*(r+15),16,m.w-16);
  const ty=clamp(y+(y<m.h*.26?1:-1)*(r+8),16,m.h-16);
  circle(ctx,tx,ty,10.8,chosen?'#984819':'#355c6d','#fff',1.2);
  label(ctx,pad(id),tx,ty,'#fff',11.5);
}
function drawModel() {
  const surf=setupSurface(canvas);
  if (!surf) return;
  const {w,h}=surf,m=projection(w,h);
  const centers=draft.points.map((p,id)=>{
    const [x,y,depth]=m.project(p);
    return {id,x,y,depth};
  });
  lastProjection={centers,...m};
  drawReference(m);
  if ($('lines').checked) {
    ctx.setLineDash([5,4]);
    for (const [a,b] of proximity.edges) {
      const A=centers[a],B=centers[b];
      const current=a===selected||b===selected;
      stroke(ctx,[A.x,A.y],[B.x,B.y],current?'#88e1decc':'#82b2c3ba',current?1.7:1.25);
    }
    ctx.setLineDash([]);
  }
  const ordered=centers.slice().sort((a,b)=>a.depth-b.depth);
  for (const center of ordered) if (center.id!==selected) drawCore(center,m);
  // The selected core is highlighted even if another core projects over it.
  if(centers.length)drawCore(centers[selected],m);
  for (const center of ordered) if (center.id!==selected) drawIndex(center,m);
  if(centers.length)drawIndex(centers[selected],m);
  drawAxes(m);
  ruler(ctx,m.k,h);
}

function setOrientation(id) {
  const presets={'3d':startAngle,xz:{yaw:0,pitch:0},yz:{yaw:90,pitch:0},xy:{yaw:0,pitch:90}};
  Object.assign(view,presets[id],{kind:id,zoom:1,dx:0,dy:0});
  pressed('angles','view',id);
  hot=-1;
  requestDraw();
}
function resetView() {
  view.full=false;text('fitLabel',fitText(false));
  setOrientation('3d');
}
const fitText=full=>full?'聚焦晶格':(patient()?(geometryOf(CT).native?'CT 网格全景':'300 mm 全景'):'完整水箱');
function rotate(yaw,pitch) {
  view.kind='3d';
  pressed('angles','view','3d');
  view.yaw=(yaw+3600)%360;
  view.pitch=clamp(pitch,-89.8,89.8);
  requestDraw();
}
function zoom(factor,point) {
  if (!draft) return;
  const before=view.zoom;
  view.zoom=clamp(before*factor,.42,8);
  const scale=view.zoom/before;
  const px=point?point.x-canvas.clientWidth/2:0,py=point?point.y-canvas.clientHeight/2:0;
  view.dx=px+(view.dx-px)*scale;
  view.dy=py+(view.dy-py)*scale;
  requestDraw();
}
function pointerPos(e) {
  const rect=canvas.getBoundingClientRect();
  return {x:e.clientX-rect.left,y:e.clientY-rect.top};
}
function hitsAt(x,y) {
  if (!lastProjection) return [];
  return lastProjection.centers
    .map(c=>({...c,d:Math.hypot(x-c.x,y-c.y)}))
    .filter(c=>c.d<=Math.max(10,lastProjection.k*sphereRadius(c.id)+4))
    .sort((a,b)=>Math.abs(a.d-b.d)<.1?b.depth-a.depth:a.d-b.d);
}
function pick(x,y) {
  const hits=hitsAt(x,y);
  if (!hits.length) return;
  const cur=hits.findIndex(v=>v.id===selected);
  const same=cur>=0&&hits[cur].d-hits[0].d<3;
  selectPoint(hits[same?(cur+1)%hits.length:0].id);
}
bind('plot','pointerdown',e=>{
  if (!draft || drag || !e.isPrimary || e.button!==0) return;
  const p=pointerPos(e);
  drag={...p,id:e.pointerId,yaw:view.yaw,pitch:view.pitch,dx:view.dx,dy:view.dy,pan:e.shiftKey,moved:false};
  hot=-1;
  canvas.classList.remove('picking');
  canvas.setPointerCapture(e.pointerId);
});
bind('plot','pointermove',e=>{
  if (!draft) return;
  const p=pointerPos(e);
  if (!drag) {
    const id=hitsAt(p.x,p.y)[0]?.id??-1;
    if (id!==hot) {
      hot=id;
      canvas.classList.toggle('picking',id>=0);
      requestDraw();
    }
    return;
  }
  if (e.pointerId!==drag.id) return;
  const dx=p.x-drag.x,dy=p.y-drag.y;
  if (!drag.moved && Math.hypot(dx,dy)<4) return;
  drag.moved=true;
  canvas.classList.add('dragging');
  if (drag.pan) {
    view.dx=drag.dx+dx;view.dy=drag.dy+dy;
    requestDraw();
  } else {
    rotate(drag.yaw-dx*.46,drag.pitch+dy*.42);
  }
});
function stopDrag(e) {
  if (!drag || e.pointerId!==drag.id) return;
  const ended=drag;
  drag=null;
  canvas.classList.remove('dragging');
  if (canvas.hasPointerCapture(e.pointerId)) canvas.releasePointerCapture(e.pointerId);
  if (!ended.moved && e.type==='pointerup') pick(ended.x,ended.y);
}
['pointerup','pointercancel','lostpointercapture'].forEach(evt=>bind('plot',evt,stopDrag));
bind('plot','pointerleave',()=>{
  hot=-1;
  canvas.classList.remove('picking');
  requestDraw();
});
canvas.addEventListener('wheel',e=>{
  if (document.activeElement!==canvas || e.ctrlKey || !draft) return;
  e.preventDefault();
  zoom(e.deltaY<0?1.125:1/1.125,pointerPos(e));
},{passive:false});
bind('plot','keydown',e=>{
  if (!draft || e.ctrlKey || e.altKey || e.metaKey) return;
  const j=e.shiftKey?15:5;
  switch(e.key) {
    case 'ArrowLeft': rotate(view.yaw-j,view.pitch);break;
    case 'ArrowRight':rotate(view.yaw+j,view.pitch);break;
    case 'ArrowUp':rotate(view.yaw,view.pitch+j);break;
    case 'ArrowDown':rotate(view.yaw,view.pitch-j);break;
    case '[':selectPoint(selected-1);break;
    case ']':selectPoint(selected+1);break;
    case '+': case '=':zoom(1.22);break;
    case '-':zoom(1/1.22);break;
    case 'Home':resetView();break;
    default:return;
  }
  e.preventDefault();
});
buttons('angles','view',setOrientation);
click('home',resetView);
click('minus',()=>zoom(1/1.24));
click('plus',()=>zoom(1.24));
click('fit',()=>{
  view.full=!view.full;
  view.dx=view.dy=0;
  view.zoom=1;
  text('fitLabel',fitText(view.full));
  requestDraw();
});
click('previous',()=>selectPoint(selected-1));
click('next',()=>selectPoint(selected+1));
bind('point','change',()=>selectPoint($('point').selectedIndex));
['lines','shells','numbers'].forEach(id=>bind(id,'change',()=>{if (draft) {makeLegend();requestDraw();}}));
window.addEventListener('resize',requestDraw);
if ('ResizeObserver' in window) new ResizeObserver(requestDraw).observe($('scene'));

// The coordinate editor is private to a dialog. A row is never sent to the
// server until all rows validate, Apply is pressed, and a run is requested.
function readRows() {
  return [...$('rows').rows].map(tr=>[...tr.querySelectorAll('input')].map(v=>v.valueAsNumber));
}
function checkEditor() {
  const points=readRows();
  const q=validatePoints(points);
  const valid=!q.error;
  for (const [i,row] of [...$('rows').rows].entries()) {
    row.classList.toggle('problem',q.bad.includes(i));
    row.querySelector('button').disabled=points.length<=2;
    for (const v of row.querySelectorAll('input')) {
      const bad=!Number.isFinite(v.valueAsNumber)||Math.abs(v.valueAsNumber)>130;
      v.setAttribute('aria-invalid',String(bad));
    }
  }
  message('pointError',q.error);
  text('pointStatus',points.length+' 个球心'+(valid?' · 最近间距 '+num(Math.min(...q.near),3)+' mm · '+q.edges.length+' 个近邻中点':''));
  $('applyPoints').disabled=locked()||!valid;
  $('saveCsv').disabled=!valid;
  $('addPoint').disabled=points.length>=64;
  return valid;
}
function editorRows(points,focusIndex) {
  editorIndex=clamp(focusIndex,0,points.length-1);
  const rows=$('rows');
  rows.replaceChildren();
  for (const [i,p] of points.entries()) {
    const tr=make('tr');
    const label=make('th',pad(i));label.scope='row';tr.appendChild(label);
    if (i===editorIndex) tr.classList.add('highlight');
    for (const [j,key] of [...'XYZ'].entries()) {
      const cell=make('td');
      const input=make('input');
      Object.assign(input,{type:'number',min:-130,max:130,step:'any',spellcheck:false});
      if (Number.isFinite(p[j])) input.value=String(p[j]);
      input.setAttribute('aria-label',pad(i)+' 号球心的 '+key+' 坐标');
      cell.appendChild(input);tr.appendChild(cell);
    }
    const rem=make('button',undefined,'icon');
    rem.appendChild($('clearJob').firstElementChild.cloneNode(true));
    rem.title='删除 '+pad(i)+' 号球心';rem.setAttribute('aria-label',rem.title);
    rem.addEventListener('click',()=>{
      const current=readRows();
      if (current.length<=2) return;
      current.splice(i,1);editorRows(current,i);
    });
    const cell=make('td');cell.appendChild(rem);tr.appendChild(cell);
    rows.appendChild(tr);
  }
  checkEditor();
  const pick=rows.rows[editorIndex]?.querySelector('input');
  if (pick) {
    pick.focus({preventScroll:true});
    pick.scrollIntoView({block:'center'});
  }
}
function openEditor(points,i) {
  if (locked()||patient()) return;
  openDialog('pointDialog');
  editorRows(points,i);
}
function parseCsv(body) {
  const lines=body.replace(/^\uFEFF/,'').trim().split(/\r\n|\r|\n/);
  const cells=r=>r.split(',').map(q=>q.trim().replace(/^"([^"]*)"$/,'$1').trim());
  if (cells(lines[0]).join(',')!=='x_mm,y_mm,z_mm')
    throw new LocalError('首行应为 x_mm,y_mm,z_mm。可以先导出当前坐标表作模板。');
  if (lines.length<3 || lines.length>65) throw new LocalError('表头下应有 2～64 个球心。');
  const token=/^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i;
  const points=lines.slice(1).map((line,i)=>{
    const fields=cells(line);
    if (fields.length!==3 || !fields.every(s=>token.test(s) && Number.isFinite(Number(s))))
      throw new LocalError('第 '+(i+2)+' 行需要三个由英文逗号分开的数字。');
    return fields.map(Number);
  });
  return points;
}
click('edit',()=>openEditor(draft.points,selected));
function openPlanEditor(initialTab='pattern',opener=$('openPlan')){
  if(locked()||!CT||CT.read_only||!geometryOf(CT).native)return;
  if($('workspace').classList.contains('expanded'))$('navHome').click();
  const original=CT;
  const beforeApply=()=>{
    if(locked())throw new LocalError('工作台忙碌，请等当前任务结束后再应用方案。');
    const latest=state.cases.find(c=>c.id===original.id);
    if(CT!==original||!latest||latest.read_only||latest.digest!==original.digest)
      throw new LocalError('病例已更新，请重新打开病例后核对方案。');
  };
  window.openLatticePlan({ct:original,request,initialTab,opener,beforeApply,current:copy(draft),apply:(plan,sha)=>{
    beforeApply();
    const next={...draft,layout:'custom',plan,plan_sha256:sha,points:plan.spheres.map(b=>b.center_mm),
      scoring:draft.scoring||{...defaultStudy(),grid:draft.dose_grid||{spacing_mm:'native'}},
      spectrum:plan.beam.spectrum.length?'custom':plan.beam.preset};
    delete next.dose_grid;
    configure(next,true);
    if(location.hash.startsWith('#view=')){
      const previous=window.LatticeSession.initial(state,location.hash).job;
      if(!window.LatticeSession.sameRequest(previous?.config,draft)){
        const matching=flow.summary().paused;
        replaceEntry(matching?'#view='+matching.id:modelEntry());
      }
    }
    toast('已载入 '+plan.name+' · v'+plan.revision+'，请核对计分设置后运行。');
  }});
}
click('openPlan',()=>openPlanEditor());
click('flowPlans',()=>openPlanEditor('versions',$('flowPlans')));
click('addPoint',()=>{
  const points=readRows();
  if (points.length>=64) return;
  points.push([null,null,null]);
  editorRows(points,points.length-1);
});
bind('rows','input',checkEditor);
bind('rows','focusin',event=>{
  const row=event.target.closest('tr');
  if (!row) return;
  editorIndex=row.sectionRowIndex;
  for (const item of $('rows').rows) item.classList.toggle('highlight',item===row);
});
click('applyPoints',()=>{
  if (locked()||patient()||!checkEditor()) return;
  const points=readRows();
  $('pointDialog').close();
  useLayout('custom',points);
  selectPoint(editorIndex);
});
for (const id of ['import','readCsv']) click(id,()=>{
  if (locked()||patient()) return;
  $('csvFile').value='';
  $('csvFile').click();
});
bind('csvFile','change',async()=>{
  const file=$('csvFile').files[0];
  if (!file || locked() || patient()) return;
  try {
    if (file.size>65536 || !file.name.toLowerCase().endsWith('.csv'))
      throw new LocalError('请选不超过 64 KB 的三列 CSV 坐标表。');
    const body=new TextDecoder('utf-8',{fatal:true}).decode(await file.arrayBuffer());
    const points=parseCsv(body);
    if (locked()||patient()) return;
    openEditor(points,0);
  } catch(e) {
    const target=$('pointDialog').open?'pointError':'configError';
    const msg=e instanceof LocalError?e.message:'无法读取坐标表，请检查文件是否为 UTF-8 编码。';
    message(target,msg);
  } finally {
    $('csvFile').value='';
  }
});
click('saveCsv',()=>{
  if (patient()||!checkEditor()) return;
  const points=readRows();
  const csv='\uFEFFx_mm,y_mm,z_mm\r\n'+points.map(q=>q.join(',')).join('\r\n')+'\r\n';
  const url=URL.createObjectURL(new Blob([csv],{type:'text/csv;charset=utf-8'}));
  const a=make('a');
  a.href=url;a.download='晶格球心-'+points.length+'点.csv';
  document.body.appendChild(a);a.click();a.remove();
  setTimeout(()=>URL.revokeObjectURL(url),3500);
});
click('advanced',()=>{
  if (locked()||CT?.read_only) return;
  $('seed').value=draft.seed;
  $('threads').value=draft.threads;
  $('saveGrid').checked=draft.save_grid;
  message('optionError');
  editGrid();
  // Compare form values, not the stored representation: the UI displays
  // implicit defaults that must stay implicit for an existing checkpoint.
  gridAtOpen=null;
  try{
    const spec=readGrid();
    gridAtOpen={spec,study:readStudy(spec)};
  }catch{ /* Keep validation visible and let the user repair invalid values. */ }
  workspace.updateJumps();
  openDialog('optionsDialog');
  $('optionsDialog').querySelector('.dialog-body').scrollTop=0;
});
click('random',()=>{
  const n=new Uint32Array(1);
  let seed;
  do {
    crypto.getRandomValues(n);
    seed=n[0]%1000000000+1;
  } while (n[0]>=4000000000 || seed===$('seed').valueAsNumber);
  $('seed').value=String(seed);
  message('optionError');
});
bind('doseOptions','input',refreshGridOptions);
bind('saveGrid','input',refreshGridOptions);
click('studyEstimate',studyBudget);
bind('optionsDialog','close',()=>{
  if(!$('optionsDialog').open){++gridRevision;gridBusy=false;refreshButtons()}
});
click('doseExpand',()=>{
  $('doseLocal').checked=false;
  refreshGridOptions();
  $('dosePitch').focus();
});
click('applyOptions',async()=>{
  if (locked()) return;
  const seed=$('seed').valueAsNumber,threads=$('threads').valueAsNumber;
  if (!Number.isInteger(seed)||seed<1||seed>1000000000) {
    message('optionError','种子须为 1～1,000,000,000 的整数。');
    $('seed').focus();return;
  }
  if (!Number.isInteger(threads)||threads<1||threads>16) {
    message('optionError','CPU 线程数须为 1～16 的整数。');
    $('threads').focus();return;
  }
  let spec,study;
  try {
    spec=readGrid();study=readStudy(spec);
    if(!study&&regionalMode(draft))throw new LocalError('切换计分方式前请先关闭峰谷检查。');
  }
  catch(err) {
    message('doseIssue',err.message);$('doseIssue').scrollIntoView({block:'nearest'});return;
  }
  if(spec?.bounds_rel_mm && JSON.stringify(spec)!==acknowledgedGrid){
    const revision=gridRevision;
    gridBusy=true;refreshButtons();message('optionError');text('applyOptions','核对覆盖率…');
    try{
      const preview=await request('grid-preview',{case_id:draft.case_id,engine:draft.engine,dose_grid:spec});
      if(revision!==gridRevision||locked()||!$('optionsDialog').open)return;
      const c=preview.coverage;
      coverageKey=gridKey(CT,spec);coverageRows=preview.structures||[];
      if(c.state!=='full'||coverageRows.some(r=>r.state!=='full')){
        const label=c.state==='partial'?'GTV 覆盖 '+num(c.fraction*100,3)+'%，仅统计覆盖部分。':
                    c.state==='empty'?'GTV 轮廓为空。':'GTV 未计分。';
        const details=coverageRows.length?coverageRows.map(coverageText).join('，')+'。':label;
        const note=coverageRows.some(r=>r.ct_fraction<1)?' 部分轮廓超出建模影像，扩大到完整 CT 也无法恢复影像外的部分。':'';
        text('doseCoverage',details+' 仅统计覆盖的部分，范围外的剂量不会按零处理。'+note);
        visible('doseWarning',true);
        acknowledgedGrid=JSON.stringify(spec);
        $('doseWarning').scrollIntoView({block:'nearest'});
        return;
      }
    }catch(err){
      message('optionError',err.message);$('optionError').scrollIntoView({block:'nearest'});return;
    }finally{
      if(revision===gridRevision){
        gridBusy=false;refreshButtons();text('applyOptions',acknowledgedGrid?'保留局部范围':'应用参数');
      }
    }
  }
  Object.assign(draft,{seed,threads,save_grid:$('saveGrid').checked});
  if(!window.LatticeSession.sameRequest(gridAtOpen,{spec,study})){
    if(study&&gridAtOpen?.study&&draft.scoring){
      // A change to the grid must not round a stored precision threshold or
      // expand unrelated implicit defaults in the submitted request.
      for(const key of Object.keys(study)){
        if(!window.LatticeSession.sameRequest({v:study[key]},{v:gridAtOpen.study[key]}))continue;
        if(Object.hasOwn(draft.scoring,key))study[key]=draft.scoring[key];
        else delete study[key];
      }
    }
    delete draft.dose_grid;
    delete draft.scoring;
    if(study){draft.scoring=study;extraCheckpoints=false;}
    else if(spec)draft.dose_grid=spec;
  }
  $('optionsDialog').close();showStructures();updateGridText();renderExecution();
});
buttons('layout','value',name=>{
  if (locked()||patient()) return;
  if (name==='custom') {
    const points=custom||draft.points;
    openEditor(points,draft.layout==='custom'?selected:0);
  } else useLayout(name,state.presets[name]);
});
buttons('engine','value',mode=>{
  if (locked()) return;
  draft.engine=mode;
  renderExecution();
});
bind('phantom','change',chooseModel);
bind('caseSelect','change',()=>{
  const selection=(state.cases||[]).find(c=>c.id===$('caseSelect').value);
  try { useCase(selection); }
  catch(e) { message('configError',e instanceof LocalError?e.message:'该 CT 项目无法载入。'); }
});
bind('spectrum','change',()=>{if (!locked()){draft.spectrum=$('spectrum').value;refreshButtons();}});
bind('packets','input',()=>{
  photonTarget=totalInput()&&$('packets').validity.valid?$('packets').valueAsNumber||0:0;
  packetsChanged();
});
buttons('presets','photons',value=>{
  if(locked())return;
  photonTarget=Number(value);
  setCount(toPackets(photonTarget));
});
bind('longRun','change',()=>{
  if(locked())return;
  extraCheckpoints=$('longRun').checked;
  packetsChanged();
});
click('fewer',()=>stepCount(-1));
click('more',()=>stepCount(1));
bind('adaptive','change',()=>{
  if (locked()) return;
  // A default total has no explicit override. Remember it before rounding up
  // to the adaptive minimum so a round trip restores the fixed photon count.
  if($('adaptive').checked&&totalInput()&&!photonTarget&&validPackets(draft.packets))
    photonTarget=draft.packets*perPacket(draft);
  draft.adaptive=$('adaptive').checked;
  if(!draft.adaptive&&draft.scoring)delete draft.scoring.precision;
  const {min,max,step}=packetRange();
  draft.packets=photonTarget?toPackets(photonTarget):clamp(Math.ceil((draft.packets||min)/step)*step,min,max);
  renderExecution();
});
bind('regionalPrecision','change',()=>{
  if(locked()||!draft.adaptive||!draft.scoring||$('regionalPrecision').disabled)return;
  // Changing the rule must never increase an existing photon budget silently.
  const current=$('packets').valueAsNumber;
  if($('regionalPrecision').checked)draft.scoring.precision='regional-v1';
  else delete draft.scoring.precision;
  if(Number.isFinite(current))draft.packets=current;
  renderExecution();
});
click('reset',()=>{
  if (!state||locked()) return;
  try {
    // state.defaults may point at a completely different patient's CT.
    const next={...state.defaults};
    for(const key of ['phantom','case_id','layout','points','point_targets','spectrum','plan','plan_sha256']){
      if(Object.hasOwn(draft,key))next[key]=draft[key];else delete next[key];
    }
    configure(next,false,true);
    toast('已重置计算设置，保留当前模型、布球和射束。');
  } catch(e) {
    message('configError',e instanceof LocalError?e.message:'默认配置暂不可用，请选择其他项目。');
  }
});

// Task and environment state are owned by the local service. Never fabricate
// progress, generate a case from an old job, or automatically repeat a POST.
let watch=null,pollTimer=0,polling=false,again=false,revision=0;
function cfgLabel(config) {
  if (!config) return '';
  const count=config.points?.length||0;
  // The import caption describes the original structure set, not the job's saved plan.
  const isCase=config.phantom==='case';
  const title=isCase?(state.cases||[]).find(c=>c.id===config.case_id)?.title:'';
  const label=title?.replace(/ · (?:待布球|\d+ 球|CT 只读)$/,'')||media[config.phantom];
  const layout=isCase?(Array.isArray(config.points)?count+' 球':''):count+' 点';
  const plan=config.plan?config.plan.name+' · v'+config.plan.revision:'';
  return [label,plan,layout,spectra[config.spectrum],modes[config.engine],
          config.scoring?storageNames[config.scoring.storage||'standard']+'保存 · '+(config.scoring.grid.bounds_rel_mm?'局部计分':'全域计分'):'',
          totalMode(config)?fmt.format(config.packets*perPacket(config))+' 个光子':
          (longConfig(config)?'分段':'')+(config.adaptive?'上限 ':'')+fmt.format(config.packets)+' 包'].filter(Boolean).join(' · ');
}
function rowButton(parent,name,action,job) {
  const b=make('button',name,action==='resume'?'primary':'outline');
  b.type='button';b.dataset.act=action;
  b.addEventListener('click',()=>{
    if(action==='resume') resumeJob(job,true);
    else if (action==='load') loadJob(job); else openFolder(job,true);
  });
  parent.appendChild(b);
}
const compared=new Set();
const {canReadDose, rawOpen} = window.mountRawDose({$, bind, click, clamp, text, num, fmt, openDialog, safeLocal,
  perPacket, photonText, geometryOf, gridCost, gridSpacing, getState: () => state});
click('rawOpen',()=>rawOpen(notice));
function eligibleJob(j) {
return j?.state==='complete' && [state.version,'0.14.0-woodcock','0.12.0-ct'].includes(j.version) && j.config?.phantom==='case' &&
    !longConfig(j.config) && !j.config.adaptive && j.config.engine==='pair' && /^[0-9]{8}-[0-9]{6}-[0-9a-f]{8}$/.test(j.id);
}
function refreshCompared() {
  const eligible=state.history.filter(eligibleJob);
  const byId=new Map(eligible.map(job=>[job.id,job]));
  for(const id of compared) if(!byId.has(id)) compared.delete(id);
  const selected=eligible.filter(j=>compared.has(j.id));
  const anchor=selected[0]?.config;
  const matches=j=>!anchor || (j.version===selected[0].version&&['case_id','spectrum','threads','flight'].every(k=>j.config[k]===anchor[k]));
  const seeds=new Set(selected.map(j=>j.config.seed));
  for(const box of $('records').querySelectorAll('[data-comparison]')){
    const entry=byId.get(box.dataset.comparison);
    box.checked=!!entry&&compared.has(entry.id);
    box.disabled=!entry||(!box.checked&&(!matches(entry)||selected.length>=6||seeds.has(entry.config.seed)));
    box.closest('label').classList.toggle('muted',box.disabled);
  }
  visible('compareBar',eligible.length>0);
  $('clearCompared').disabled=selected.length===0;
  const link=$('compareLink');
  const permit=selected.length>=2&&selected.length<=6&&selected.every(matches)&&seeds.size===selected.length;
  if(permit)link.href='compare/'+selected.map(j=>j.id).sort().join(',')+'.html';
  else link.removeAttribute('href');
  visible('compareLink',permit);
  const peers=eligible.filter(j=>!compared.has(j.id)&&matches(j)&&!seeds.has(j.config.seed));
  text('compareNote',permit?'已选 '+selected.length+' 次。按时间排序，单独显示首轮和后续复查。打开时会重新核对剂量网格。':
    selected.length&&!peers.length?'没有另一份匹配记录。可载入这次的参数，换一个随机种子再计算。':
    '请勾选 2 至 6 份相同版本、病例、能谱和线程数的固定包数对照。随机种子须不同。');
}
function renderHistory(force=false) {
  if (!$('historyDialog').open || !state) return;
  const past=state.history||[];
  const saved=active?past.filter(j=>j.id!==active.id):past;
  // Progress changes must not recreate historical controls or discard their focus.
  const key=JSON.stringify([state.version,state.report_view,active?.id,saved]);
  const liveKey=active?JSON.stringify([active.id,active.started,active.phase,active.config,active.experiment,
    active.live&&[active.live.packets,active.live.photons]]):'';
  const unchanged=!force&&key===listFingerprint;
  if(unchanged&&liveKey===liveRowFingerprint)return;
  const records=$('records'),liveOnly=unchanged&&active&&records.firstElementChild;
  const data=liveOnly?[active]:active?[active,...saved]:saved;
  listFingerprint=key;liveRowFingerprint=liveKey;
  if(!liveOnly)records.replaceChildren();
  if (!data.length) records.appendChild(make('p','还没有运行记录。完成一次模拟后，可以在这里重新打开结果。','empty'));
  for (const job of data) {
    const row=make('article');
    row.dataset.state=job.state;
    row.dataset.key=[job.id,job.config?.case_id,job.config?.plan?.name,job.config?.engine].join(' ');
    const head=make('div',undefined,'record-head row');
    const stateLabel=make('b',jobStates[job.state] || job.phase || '任务记录','record-state');
    stateLabel.dataset.state=job.state;
    head.append(stateLabel,make('span',job.started||''),make('small',job.id,'sub'));
    row.append(head,make('p',cfgLabel(job.config)));
    if (job.config?.seed!==undefined) {
      const p=make('p','种子 '+job.config.seed+' · '+(job.config.save_grid?'额外保留原始网格':'常规保存'),'sub');
      row.appendChild(p);
    }
    const context=job.state==='running'?job.phase:job.detail;
    if (context) row.appendChild(make('p',context,'sub'));
    if(job.live && longConfig(job.config))row.appendChild(make('p',savedLabel(job),'sub'));
    const actions=make('div',undefined,'row actions');
    const url=safeLocal(job.report);
    if (job.state==='complete' && url) {
      const link=make('a','查看剂量报告','btn primary');
      link.href=url;link.target='_blank';link.rel='noopener noreferrer';
      actions.appendChild(link);
      if(job.config?.scoring){
        if(job.config.phantom==='case'){
          const evaluate=make('button','剂量评价','btn outline');
          evaluate.type='button';
          evaluate.onclick=()=>{ $('historyDialog').close(); window.LmcEvaluation.open({id:job.id}); };
          actions.appendChild(evaluate);
        }
        if(job.config.points?.length){
          const lattice=make('a','晶格峰谷','btn outline');
          lattice.href=safeLocal('results/'+job.id+'/lattice.html');
          lattice.target='_blank';lattice.rel='noopener noreferrer';
          lattice.title='读取本次剂量与统计记录，对照球间剖面和方向差异';
          actions.appendChild(lattice);
        }
        if(state.report_view){
          for(const [title,hash] of [['同层剂量对照',''],['几何覆盖','#beams']]){
            const comparison=make('a',title,'btn outline');
            comparison.href=safeLocal('results/'+job.id+'/comparison.html'+hash);
            comparison.target='_blank';comparison.rel='noopener noreferrer';actions.appendChild(comparison);
          }
        }
        const analysis=make('a','区域重算与对比','btn outline');
        analysis.href=safeLocal('review.html#'+job.id);
        analysis.target='_blank';analysis.rel='noopener noreferrer';actions.appendChild(analysis);
        const volume=make('a','三维剂量 NPZ','btn outline');
        volume.href=safeLocal('results/'+job.id+'/dose.npz');
        volume.download='dose-'+job.id+'.npz';
        actions.appendChild(volume);
      }
      if(canReadDose(job)){
        const inspect=make('button','原始剂量图','outline');
        inspect.type='button';inspect.dataset.dose=job.id;
        inspect.addEventListener('click',()=>rawOpen(job));
        actions.appendChild(inspect);
      }
      if(eligibleJob(job)){
        const pick=make('label',undefined,'comparePick');
        const box=document.createElement('input');
        box.type='checkbox';box.dataset.comparison=job.id;
        box.addEventListener('change',()=>{
          if(box.checked)compared.add(job.id);else compared.delete(job.id);
          refreshCompared();
        });
        pick.append(box,document.createTextNode('加入对照'));
        actions.appendChild(pick);
      }
    }
    if(job.experiment){
      const link=make('a','所属实验','btn outline');
      link.href='experiments.html#'+encodeURIComponent(job.experiment);
      link.target='_blank';link.rel='noopener';
      actions.appendChild(link);
    }else if (job.resumable && job.state!=='running') rowButton(actions,'继续计算','resume',job);
    if (job.config && job.state!=='running') rowButton(actions,'载入参数','load',job);
    if (job.state!=='running') rowButton(actions,'打开目录','folder',job);
    row.appendChild(actions);
    if(liveOnly)liveOnly.replaceWith(row);else records.appendChild(row);
  }
  workspace.filterHistory();
  if(liveOnly)return;
  refreshCompared();
  refreshButtons();
}
const {showLive, savedLabel} = window.mountLiveTrend({$, bind, visible, text, fmt, longConfig, totalMode, perPacket});
function showJob(saved=flow.summary()) {
  // Use one checkpoint for progress, details and the single resume button.
  const checkpoint=!active&&saved.paused;
  if(checkpoint?.live&&$('workspace').dataset.stage==='compute'&&!notice)notice=checkpoint;
  const job=active||notice;
  const show=Boolean(job&&(active||hiddenNotice!==job.id));
  visible('job',show);
  if(!show){visible('resume',false);return;}
  if (revealNext) {
    revealNext=false;
    requestAnimationFrame(()=>{
      if ($('job').getBoundingClientRect().top<0) $('job').scrollIntoView({block:'start'});
    });
  }
  const fingerprint=JSON.stringify(job);
  if (fingerprint===jobFingerprint) return;
  jobFingerprint=fingerprint;
  const running=job.state==='running';
  $('job').dataset.state=job.state;
  text('phase',job.phase||jobStates[job.state]||'任务状态');
  text('detail',job.detail||'');
  text('taskName',cfgLabel(job.config)+' · '+job.id.slice(-8));
  $('job').dataset.task=job.id;
  const cumulative=longConfig(job.config);
  $('pause').title=totalMode(job.config)?'保存下一次核验通过的进度后暂停':'算完当前段并保存后暂停';
  visible('jobProgress',running&&(!cumulative||job.progress<=76));
  if (running) {
    const n=cumulative?100*(job.live?.packets||0)/job.config.packets:Number(job.progress);
    const label=totalMode(job.config)?'已核验光子数占实际总数的比例':cumulative?(job.config.adaptive?'已保存的包数占上限的比例':'已保存的包数占总数的比例'):'任务进度';
    $('progress').title=label;$('progress').setAttribute('aria-label',label);
    if (Number.isFinite(n)) {
      const percent=clamp(n,0,100);
      $('progress').value=percent;
      text('percent',window.LatticeSession.progressText(percent));
    } else {
      $('progress').removeAttribute('value');text('percent','');
    }
  }
  const url=job.state==='complete'?safeLocal(job.report):'';
  if (url) $('report').href=url;else $('report').removeAttribute('href');
  visible('report',Boolean(url));
  visible('rawOpen',canReadDose(job));
  const canReview=Boolean(url&&job.config?.scoring);
  visible('reviewResult',canReview);
  visible('evaluateResult',canReview&&job.config.phantom==='case');
  if(canReview)$('reviewResult').href=safeLocal('review.html#'+job.id);
  else $('reviewResult').removeAttribute('href');
  visible('cancel',running);
  visible('pause',running&&cumulative);
  text('pause',job.live?.pausing?'等待本段结束':totalMode(job.config)?'保存后暂停':'本段后暂停');
  text('cancelLabel',running&&cumulative?'立即取消':'取消任务');
  visible('resume',!running&&job.resumable&&!!job.experiment);
  text('resume',job.experiment?'打开批量实验':'继续计算');
  visible('openDir',!running);
  visible('clearJob',!running);
  text('dirLabel',job.state==='complete'?'结果目录':'任务目录');
  showLive(job,running);
  tps.livePanel(job);
}
function presentJob(job,announce=false){
  flow.go(job.state==='complete'?'evaluate':'compute',{job});
  if(announce){
    hiddenNotice=null;notice=job;revealNext=true;
  }
  refreshButtons();
}
function loadJob(job) {
  if (locked()||!job.config) return;
  try {
    configure(job.config);
    $('historyDialog').close();
    presentJob(job,true);
    replaceEntry('#view='+job.id);
    toast(job.config.engine==='pair'?'已载入原参数和种子，请选 GPU 或 CPU。':'已载入原参数和种子。');
  } catch(e) {
    message('historyError',e instanceof LocalError ? e.message : '这份记录的参数不完整。');
  }
}
function updateConnection(connected,problem='') {
  online=connected;
  const env=state?.environment;
  const connection=online ? env?.state||'checking' : 'error';
  const label=online ? labels[connection]||'检查环境中' : '连接中断';
  $('env').dataset.state=connection;
  text('envLabel',label);
  text('envState',label);
  text('envInfo',online ? env?.message || '' : problem);
  const warn=!online||connection==='error';
  visible('warning',warn);
  if (warn) {
    text('warningText',online?(env?.message||'本机环境检查未通过。'):problem);
    text('retry',online?'查看环境':'重新连接');
  }
  refreshButtons();
}
// Fragments are selection hints only. Use the current document URL (not
// <base>), keep the local session path, and never trigger another hashchange.
function replaceEntry(hash){
  if(location.hash===hash)return;
  const url=new URL(location.href);
  url.hash=hash;
  window.history.replaceState(window.history.state,'',url.href);
}
const modelEntry=()=>CT?'#case='+encodeURIComponent(CT.id):'#model='+draft.phantom;
const taskEntry=hash=>/^#(?:view=|evaluate\/)/.test(hash);
const isModelEntry=hash=>/^#(?:case|model)=/.test(hash);
function restoreModel(hash){
  if(hash.startsWith('#case=')){
    const entry=state.cases.find(c=>'#case='+encodeURIComponent(c.id)===hash);
    if(entry)useCase(entry);
    else{replaceEntry(modelEntry());toast('此病例已不可用，请重新选择。');}
  }else if(hash==='#model=water'||hash==='#model=layers'){
    $('phantom').value=hash.slice(7);
    chooseModel();
  }
}
function openEntry(first=false){
  const hash=location.hash;
  const linked=taskEntry(hash);
  const model=isModelEntry(hash);
  if((linked||model)&&!first){
    // History navigation may dismiss a list, never an editor or confirmation.
    const dialogs=[...document.querySelectorAll('dialog[open]')];
    if(dialogs.some(d=>!['caseDialog','historyDialog','evaluation'].includes(d.id))||
       window.HospitalReview.active()){
      const kept=flow.summary().paused||flow.selectedResult();
      replaceEntry(kept&&window.LatticeSession.sameRequest(kept.config,draft)?'#view='+kept.id:modelEntry());return;
    }
    for(const dialog of dialogs)dialog.close();
    if(!locked()&&linked){
      const target=window.LatticeSession.initial(state,hash);
      if(target.kind==='view'){
        try{
          configure(target.config);
          presentJob(target.job,true);
        }catch{
          replaceEntry(modelEntry());
          toast('记录与当前病例不匹配，请从运行记录重新选择。');
        }
      }else if(hash.startsWith('#view=')){
        replaceEntry(modelEntry());toast('找不到该任务，请核对运行记录。');
      }
    }
  }
  if(model&&!locked())restoreModel(hash);
  if((model||hash.startsWith('#view='))&&locked()&&hash!=='#view='+active?.id){
    replaceEntry(active?'#view='+active.id:modelEntry());
    toast('工作台忙碌，已保留当前计算。');
  }
  workspace.openEntry();
  window.LmcEvaluation.openEntry();
  if(hash==='#hospital'&&!active&&CT?.hospital&&!$('rtOpen').hidden)$('rtOpen').click();
}
bind('evaluation','close',()=>{
  if(!draft||!location.hash.startsWith('#evaluate/')||$('evaluation').open)return;
  const source=window.LatticeSession.initial(state,location.hash);
  replaceEntry(source.kind==='view'&&window.LatticeSession.sameRequest(source.config,draft)?
    '#view='+source.job.id:active?'#view='+active.id:modelEntry());
});
function acceptState(current) {
  if (!current || !current.presets || !current.defaults || !Array.isArray(current.history) || !current.environment)
    throw new LocalError('本机状态数据不完整。请从项目入口重新启动。');
  const first=!draft;
  const was=active;
  let arrival=null;
  // A short import can finish between two polls. Its serial still identifies the result.
  const changedPicker=!first&&current.picker&&current.picker.state!=='open'&&
    (state?.picker?.state==='open'||current.picker.serial>state?.picker?.serial);
  state=current;
  text("experimentsLabel",current.experiment?"实验 "+current.experiment.done+"/"+current.experiment.total:"批量实验");
  active=current.running?.state==='running'?current.running:null;
  if (first) {
    refreshCases();
    // The first poll can also be a direct link to a particular result.
    const start=window.LatticeSession.initial(current,location.hash);
    try{
      configure(start.config);
      if(start.job)arrival=start.job;
      else if(location.hash.startsWith('#view=')&&!locked()){
        replaceEntry(modelEntry());toast('找不到该任务，请核对运行记录。');
      }
    }catch(e){
      if(start.kind==='default'||active)throw e;
      configure(current.defaults);
      toast('上次方案与本机病例不匹配，已返回默认视图。');
    }
  }
  if (active) {
    if(active.id!==was?.id)deferredActive=!first&&protectedView()?active.id:null;
    if(!first&&active.config&&(active.id!==was?.id||active.id===deferredActive)&&!protectedView()){
      // A reply may refer to an already reused report while another window
      // has started a different job. The live job owns all controls.
      deferredActive=null;
      if(!window.LatticeSession.sameRequest(draft,active.config))configure(active.config);
      if(watch?.id&&watch.id!==active.id)toast('另一个任务正在运行，上次提交的结果请从运行记录查看。');
      if(location.hash.startsWith('#view=')||isModelEntry(location.hash))replaceEntry('#view='+active.id);
    }
    notice=null;
    hiddenNotice=null;
    requested=false;watch=null;
  } else if(deferredActive){
    deferredActive=null;
    toast('其他窗口的任务已结束，可从运行记录查看。');
  } else {
    const last=was?.id || watch?.id;
    const finished=last&&current.history.find(x=>x.id===last&&x.state!=='running');
    if (finished) {
      notice=finished;
      hiddenNotice=null;
      requested=false;watch=null;
      if(window.LatticeSession.sameRequest(finished.config,draft)&&!protectedView()){
        arrival=finished;
        if((taskEntry(location.hash)||isModelEntry(location.hash))&&!$('evaluation').open)
          replaceEntry('#view='+finished.id);
      }
    } else if (was) {
      watch={id:was.id,turns:0};
      requested=true;
    } else if (watch && ++watch.turns>=8) {
      requested=false;watch=null;
      message('configError','暂未读到最新任务。请先查看运行记录再决定是否重试。');
    }
  }
  refreshCases();
  if (changedPicker) {
    const entry=state.cases.find(x=>x.id===current.picker.id);
    if (entry && !active && !requested && !protectedView()) {
      useCase(entry);
      $('parameterScroll').scrollTop=0;
      $('ctBoard').scrollIntoView({block:'nearest'});
    }
    if (current.picker.state==='error') message('configError',current.picker.message);
    else toast(entry&&protectedView()?'新病例已导入，当前编辑内容已保留。':current.picker.message);
  }
  // Publish current.history before choosing an id. Never render the previous
  // poll's identical result as a substitute for the just-finished job.
  updateConnection(true);
  if(arrival&&window.LatticeSession.sameRequest(arrival.config,draft))presentJob(arrival);
  renderHistory();
  if(first)openEntry(true);
}
$('influenceRunning').addEventListener('click',async()=>{
  if(!lastStudy)return;
  const task=lastStudy;
  await window.LatticeInfluence.open({request,ref:task.ref,task});
  if(lastStudy?.id===task.id&&!state?.influence)lastStudy=null;
  poll();
});
async function poll() {
  if (quitting) return;
  clearTimeout(pollTimer);
  if (polling) {again=true;return;}
  const id=revision;
  polling=true;
  try {
    const update=await request('state');
    if (id===revision && !quitting) acceptState(update);
  } catch(e) {
    if (id===revision && !quitting)
      updateConnection(false,e instanceof LocalError?e.message:'读取工作台设置失败，请关闭页面并重新启动。');
  } finally {
    polling=false;
    if (!quitting) pollTimer=setTimeout(poll,again?20:1500);
    again=false;
  }
}
async function command(action,payload,onOk,errorTarget) {
  if (lock || quitting || !online) return;
  lock=action;
  revision++;
  clearTimeout(pollTimer);
  message(errorTarget);
  refreshButtons();
  $('confirmAction').disabled=true;
  try {
    const reply=await request(action,payload);
    onOk(reply);
  } catch(e) {
    const msg=e instanceof LocalError?e.message:'这项操作未能完成，请查看本机环境。';
    message(errorTarget,msg);
  } finally {
    lock='';
    revision++;
    $('confirmAction').disabled=false;
    refreshButtons();
    if (!quitting) poll();
  }
}
function submit(event) {
  event.preventDefault();
  if(event.submitter!==$('run')||!flow.canSubmit())return;
  if (locked()||!online||state.environment.state!=='ready') return;
  if(!['gpu','cpu'].includes(draft.engine)){$('engine').querySelector('button').focus();return;}
  packetsChanged();
  if (!validPackets(draft.packets)) {$('packets').focus();return;}
  if(CT?.structures?.length && selectedGrid()?.bounds_rel_mm &&
     (coverageKey!==gridKey(CT,selectedGrid())||!coverageRows.length)){
    message('configError','请先在高级参数中核对各靶区与器官的计分覆盖率。');
    $('advanced').focus();return;
  }
  if(!draft.points.length){message('configError','请先打开布球与射束并保存方案。');return;}
  const check=validatePoints(draft.points, patient()?geometryOf(CT):null,draft.point_targets,draft.plan);
  if (check.error) {message('configError',check.error);return;}
  const known=new Set(state.history.map(job=>job.id));
  message('taskError');
  command('run',copy(draft),reply=>{
    requested=true;
    revealNext=true;
    visible('toast',false);
    watch={id:reply?.id,turns:0};
    if(known.has(reply?.id))toast('相同任务已复核，已复用原报告。');
    notice=null;hiddenNotice=null;showJob();
  },'configError');
}
function resumeJob(job,inHistory=false,isSelected=()=>true){
  if(job?.experiment){
    window.open('experiments.html#'+encodeURIComponent(job.experiment),'_blank','noopener');
    return;
  }
  if(!job?.resumable||locked()||!online)return;
  const target=inHistory?'historyError':'configError';
  const candidate=()=>!locked()&&online&&isSelected()&&window.LatticeSession.resumeCandidate(state,job);
  const changed=()=>message(target,'任务状态或参数已有变化，请重新核对运行记录。');
  if(!candidate()){changed();return;}
  const progress=window.LatticeSession.summary(state,job.config,job.id).progress;
  const details=[cfgLabel(job.config),'任务 '+job.id,job.started,
    progress?.detail||'已保存的光子数暂不可用','将沿用这条记录的参数与进度。'].filter(Boolean).join(' · ');
  ask('继续上次计算？',details,'继续计算',()=>{
    $('confirmDialog').close();
    const latest=candidate();
    if(!latest||window.LatticeSession.summary(state,latest.config,latest.id).progress?.photons!==progress?.photons){
      changed();return;
    }
    command('resume',{id:latest.id},()=>{
      if(inHistory)$('historyDialog').close();
      requested=true;revealNext=true;watch={id:latest.id,turns:0};
      notice=null;hiddenNotice=null;showJob();
      try{configure(latest.config)}catch{toast('已提交续算。预览信息将在重新连接后刷新。')}
    },target);
  });
}
function openFolder(job,inHistory=false) {
  if (!job) return;
  command('open',{id:job.id},()=>{},inHistory?'historyError':'configError');
}
function ask(title,details,action,confirm) {
  text('confirmTitle',title);
  text('confirmText',details);
  text('confirmAction',action);
  message('confirmError');
  $('confirmAction').onclick=confirm;
  openDialog('confirmDialog');
}
click('evaluate',()=>{
  const job=flow.selectedResult();
  window.LmcEvaluation.open(job?.config.scoring&&job.config.phantom==='case'?
    {id:job.id,caseId:job.config.case_id}:{catalogOnly:true,caseId:CT?.id});
});
click('evaluateResult',()=>{if(notice)window.LmcEvaluation.open({id:notice.id});});
click('resume',()=>resumeJob(notice));
click('pause',()=>{
  if(!active||lock||active.live?.pausing||!longConfig(active.config))return;
  command('pause',{id:active.id},()=>{
    toast('已请求暂停。请等到进度保存并显示已暂停后再退出。');
  },'taskError');
});
click('cancel',()=>{
  if (!active||lock) return;
  const id=active.id;
  const long=longConfig(active.config);
  ask('取消这次模拟？',long?
    '未保存的部分需要重算。以后可从运行记录继续计算。要先保存进度，请返回并选择“'+$('pause').textContent+'”。':
    '取消后，这次尚未完成的计算将不会生成完整报告。',long?'立即取消':'取消任务',()=>{
    if (!active || active.id!==id) {
      $('confirmDialog').close();toast('该任务已经结束。');return;
    }
    command('cancel',{id},()=>{
      $('confirmDialog').close();toast('已发出取消请求，请等待本机确认。');
    },'confirmError');
  });
});
click('quit',()=>{
  if (taskActive()||lock) return;
  ask('退出工作台？','退出会关闭本机服务。已保存的结果和运行记录都会保留。','退出服务',()=>{
    if (taskActive()) {
      message('confirmError','当前有任务在运行，请等待完成或先取消任务。');return;
    }
    command('quit',{},()=>{
      quitting=true;
      clearTimeout(pollTimer);
      $('confirmDialog').close();
      visible('workspace',false);visible('appHeader',false);visible('toast',false);
      visible('exitPage',true);
      window.mountLatticeCT({ct:null});
    },'confirmError');
  });
});
click('clearCompared',()=>{compared.clear();refreshCompared()});
click('history',()=>{
  if (!state) {poll();return;}
  message('historyError');
  $('jobFilter').value='';
  $('jobState').value='';
  openDialog('historyDialog');
  renderHistory(true);
});
click('addCase',()=>{
  if (locked()||!online) return;
  command('import',{},()=>{},'configError');
});
click('help',()=>openDialog('helpDialog'));
click('env',()=>{message('envError');openDialog('envDialog');});
click('doctor',()=>{
  if (locked()||!online) return;
  command('doctor',{},()=>{
    text('envState','正在重新检查');
    text('envInfo','请等待检查结果。');
  },'envError');
});
click('retry',()=>{if (online) $('env').click();else poll();});
click('clearJob',()=>{if (notice) hiddenNotice=notice.id;showJob();});
click('openDir',()=>openFolder(notice));
// Enter can otherwise trigger an implicit, potentially hours-long run
// while a user is still typing a photon count.
bind('config','keydown',e=>{
  if(e.key==='Enter'&&!e.isComposing&&e.target.matches('input:not([type=button])'))e.preventDefault();
});
bind('config','submit',submit);
document.querySelectorAll('[data-close]').forEach(btn=>{
  btn.addEventListener('click',()=>btn.closest('dialog').close());
});
document.addEventListener('visibilitychange',()=>{if (!document.hidden&&!lock) poll();});
window.addEventListener('pageshow',e=>{if (e.persisted) poll();});
window.addEventListener('hashchange',()=>{if(state)openEntry();});
refreshButtons();
poll();
})();
