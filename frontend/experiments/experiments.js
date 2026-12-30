'use strict';
const $=id=>document.getElementById(id);
const choose=new Map();
let listing=null, selected=location.hash.slice(1), preview=null, editing=false, inFlight=false;
let detailVersion='', listVersion='', pollVersion=0, caseVersion=0;
const number=n=>Number(n).toLocaleString('zh-CN');
const bytes=n=>{
  if(!Number.isFinite(n))return '—';
  const i=Math.min(4,Math.floor(Math.log(Math.max(1,n))/Math.log(1024)));
  return (n/1024**i).toFixed(i?2:0)+' '+['B','KiB','MiB','GiB','TiB'][i];
};
function make(tag,value,css){
  const e=document.createElement(tag);
  if(value!=null)e.textContent=value;
  if(css)e.className=css;
  return e;
}
function link(text,url,download,cls){
  const a=make('a',text,cls);a.href=url;
  if(download)a.download=download;
  else {a.target='_blank';a.rel='noopener'}
  return a;
}
function button(text,handler,css){
  const e=make('button',text,css);
  e.addEventListener('click',handler);return e;
}
function error(text=''){
  $('error').hidden=!text;
  $('error').textContent=text;
}
function meter(n,total){
  const e=make('progress');e.max=total||1;e.value=n;e.setAttribute('aria-label','已完成 '+n+' / '+total);
  return e;
}
const labels={ready:'已登记',running:'运行中',paused:'已暂停',complete:'已完成',error:'失败',invalid:'记录异常',
  pending:'等待',cancelled:'已停止',interrupted:'中断',review:'复核中'};
const badge=state=>make('span',labels[state]||state,'badge '+({complete:'ok',running:'busy',error:'err',invalid:'err'}[state]||''));
async function api(action,data={}){
  const response=await fetch('api/experiments',{method:'POST',cache:'no-store',headers:{'Content-Type':'application/json','X-Lattice':'1'},body:JSON.stringify({action,...data})});
  const value=await response.json();
  if(!response.ok||value.error)throw new Error(value.error||'请求失败，请检查本机服务。');
  return value;
}
const key=p=>[p.case_id,p.id,p.revision].join('/');
const engineNames={gpu:'GPU 加速',cpu:'CPU（Geant4）',pair:'双端对照'};
// The auto policy applies to new designs only. Historical rows retain the
// exact recorded methods, including paired and multi-method comparisons.
const recordedLabel=(mode='standard')=>listing?.flight_capabilities?.labels?.[mode]||mode;
function invalidate(){
  preview=null;$('previewCard').hidden=true;
  $('planCount').textContent='已选 '+choose.size;
  $('preview').disabled=editing||!choose.size;
  $('register').disabled=true;
  $('threadBox').hidden=$('threads').disabled=$('engine').value!=='cpu';
  $('advancedTitle').textContent=$('threadBox').hidden?'计分范围与保存':'计分范围、保存与线程';
  $('margin').disabled=$('storage').value!=='standard';
  $('regionalOption').hidden=!$('adaptive').checked;
  if(!$('adaptive').checked)$('regionalPrecision').checked=false;
  for(const field of $('specific').querySelectorAll('input[type=checkbox],textarea'))field.disabled=$('margin').disabled;
  const basis=$('basis').value;
  $('packetBox').hidden=basis!=='packets';
  $('photonBox').hidden=basis==='packets';
  $('budgetNote').textContent=basis==='packets'?'不同包数、种子用逗号分开，逐项组合运行。':
    (basis==='all_seeds'?'每组总量平均分到各个种子。':'每个种子单独达到目标。')+
    '按每套方案向上取整到可用包数。多组目标用逗号分开。'+
    ($('adaptive').checked?'自适应模式下目标作为上限，实际光子数可能更少。':'');
  $('boundsLabel').hidden=$('extent').value==='full';
  $('storageInfo').textContent={standard:'保存所有 GTV、外扩和晶格统计区域的逐批体素。',compact:'仅留最终三维剂量及预设统计结果。',full:'保留整个计分范围的逐批体素，磁盘占用较大。'}[$('storage').value];
  try{
    const q=build(),sizes=q.budget?.photons||q.packets;
    const n=['plans','grids','seeds'].reduce((v,k)=>v*q[k].length,sizes.length);
    $('count').textContent=n?number(n)+' 项任务':'先选择方案';
  }catch{$('count').textContent='待核对参数'}
}
function caseFields(){
  const root=$('specific'),ids=new Set(Array.from(choose.values(),p=>p.case_id));
  for(const node of root.children)if(!ids.has(node.dataset.caseId))node.hidden=true;
  for(const id of ids){
    const existing=Array.from(root.children).find(x=>x.dataset.caseId===id);
    if(existing){existing.hidden=false;continue}
    const panel=make('article'),options=make('div',null,'cols');
    panel.dataset.caseId=id;
    panel.append(make('strong',id+' · 误差目标 %'),options);
    function amount(key,label,scope='',placeholder='默认'){
      const input=make('input');
      input.type='number';input.min=0;input.step='any';input.placeholder=placeholder;
      input.dataset.key=key;input.dataset.scope=scope;
      input.setAttribute('aria-label',label+' 相对标准误 %');return input;
    }
    for(const [key,label,v] of [['core','球心',5],['inner','内壳',5],['outer','外壳',5],['midpoint','近邻中点',5],['group','靶区内并集',1.25],['gtv','默认 GTV',1.25]]){
      const l=make('label',label);
      l.append(amount(key,label,'',v));options.append(l);
    }
    panel.append(make('p','勾选器官以额外保存逐批体素。右侧可单设误差目标。','note label'));
    const items=listing.cases.find(c=>c.id===id)?.structures||[];
    for(const item of items){
      const row=make('div',null,'doseRow'),organ=item.role==='OAR';
      const label=make(organ?'label':'span',null,organ?'check':'');
      if(organ){
        const box=make('input');box.type='checkbox';box.value=item.name;label.append(box);
      }
      label.append(document.createTextNode(item.name));
      row.append(label,amount(item.name,item.name,organ?'organs':'targets',organ?'不参与':'默认'));
      panel.append(row);
    }
    const boxes=make('label','额外保存范围 · XYZ（相对 CT 中心，mm）');
    const field=make('textarea');field.rows=2;field.placeholder='每行 6 个数，如 -10 10 -10 10 -5 5';
    boxes.append(field);panel.append(boxes);root.append(panel);
  }
}
function caseOptions(){
  const result=Object.create(null);
  for(const p of $('specific').children){
    if(p.hidden)continue;
    const item={},limits=Object.create(null);
    if($('storage').value==='standard'){
      const areas=Array.from(p.querySelectorAll('input[type=checkbox]:checked'),x=>x.value);
      if(areas.length)item.organs=areas;
      const text=p.querySelector('textarea').value.trim();
      if(text)item.extra_boxes=text.split(/\r?\n/).filter(x=>x.trim()).map(x=>{
        const a=x.trim().split(/[\s,，]+/).map(numeric);
        if(a.length!==6)throw new Error('每行自定义保存范围需要六个数。');
        return [a.slice(0,2),a.slice(2,4),a.slice(4)];
      });
    }
    for(const entry of p.querySelectorAll('input[type=number]')){
      if(entry.validity.badInput)throw new Error('请检查相对标准误目标。');
      if(!entry.value)continue;
      const {key,scope}=entry.dataset;
      const target=scope?(limits[scope]??=Object.create(null)):limits;
      target[key]=numeric(entry.value)/100;
    }
    if(Object.keys(limits).length)item.limits=limits;
    if(Object.keys(item).length)result[p.dataset.caseId]=item;
  }
  return result;
}
function selections(){
  caseFields();
  $('chosen').replaceChildren();
  for(const [k,p] of choose){
    const title=p.case_id+' · '+p.name+' v'+p.revision;
    const chip=button(title+'  ×',()=>{
      choose.delete(k);
      for(const el of $('plans').querySelectorAll('input'))if(el.value===k)el.checked=false;
      selections();
    },'chip');
    chip.title='移除 '+title;$('chosen').append(chip);
  }
  invalidate();
}
async function plans(){
  const id=$('case').value,turn=++caseVersion;
  $('plans').textContent=id?'正在读取方案…':'先在工作台导入原生 CT 并保存布球方案。';
  if(!id)return;
  try{
    const data=await api('plans',{case_id:id});
    if(turn!==caseVersion)return;
    $('plans').replaceChildren();
    if(!data.plans.length)$('plans').textContent='尚未保存方案，请先在工作台布球。';
    for(const row of data.plans){
      const p={...row,case_id:id},k=key(p),label=make('label',null,'check'),input=make('input');
      input.type='checkbox';input.value=k;input.checked=choose.has(k);
      input.addEventListener('change',()=>{
        if(input.checked)choose.set(k,p);else choose.delete(k);
        selections();
      });
      label.append(input,make('span',p.name+' · v'+p.revision),make('small',p.count+' 球'+(p.latest?' · 最新':'')));
      label.title=p.sha256;$('plans').append(label);
    }
  }catch(e){if(turn===caseVersion){$('plans').textContent='读取失败';error(e.message)}}
}
function numeric(s){
  if(!s.trim()||!Number.isFinite(Number(s)))throw new Error('请输入有效数字。');
  return Number(s);
}
function build(){
  const get=k=>$(k).value.trim(),list=k=>get(k).split(/[,，;；\n]/).map(x=>x.trim());
  const nums=k=>get(k).split(/[\s,，;；]+/).map(numeric);
  const bounds=get('extent')==='local'?list('bounds').map(v=>v.split(/\s+/).map(numeric)):null;
  const grids=list('grids').map(v=>{
    let spacing_mm='native';
    if(!/^(原生|native|ct)$/i.test(v)){
      const steps=v.split(/\s*[xX×*]\s*|\s+/).map(numeric);
      spacing_mm=steps.length===1?Array(3).fill(steps[0]):steps;
    }
    return bounds?{spacing_mm,bounds_rel_mm:bounds}:{spacing_mm};
  });
  const engine=get('engine'),basis=get('basis');
  if(!['gpu','cpu'].includes(engine))throw new Error('请选择 GPU 或 CPU。');
  const adaptive=$('adaptive').checked,segment_packets=numeric(get('segment'));
  const checkPeaks=adaptive&&$('regionalPrecision').checked;
  if(checkPeaks&&(get('storage')==='compact'||segment_packets!==100))
    throw new Error('峰谷检查需要标准或完整保存，每段 100 包。');
  const rule=checkPeaks?{precision:'regional-v1'}:{};
  const flight=window.LatticeCompute.autoFlight(listing?.flight_capabilities,
    {phantom:'case',engine,adaptive,scoring:{segment_packets,...rule,storage:get('storage')}});
  const sizes=basis==='packets'?{packets:nums('packets')}:{budget:{basis,photons:nums('photons')}};
  return {name:get('name'),case_options:caseOptions(),plans:Array.from(choose.values(),({case_id,id,revision,sha256})=>({case_id,id,revision,sha256})),
    grids,...sizes,...rule,seeds:nums('seeds'),engine,flights:[flight],
    segment_packets,adaptive,save_grid:$('energy').checked,threads:engine==='gpu'?16:numeric(get('threads')),
    storage:get('storage'),margin_mm:get('storage')==='standard'?numeric(get('margin')):10};
}
function kpis(items){
  const root=make('div',null,'kpis');
  for(const [label,value] of items){
    const entry=make('div');entry.append(make('small',label),make('b',value));root.append(entry);
  }
  return root;
}
async function design(register){
  if(editing||!choose.size||(register&&!preview))return;
  editing=true;error();
  const target=register?$('register'):$('preview'),title=target.textContent;
  target.textContent=register?'登记中…':'核对中…';
  $('settings').disabled=$('reload').disabled=$('register').disabled=$('preview').disabled=$('discard').disabled=true;
  try{
    const spec=build();
    if(register){
      if(JSON.stringify(spec)!==JSON.stringify(preview.spec))throw new Error('参数已改变，请重新预览。');
      const {id}=await api('register',{spec:preview.spec,digest:preview.digest});
      invalidate();select(id);return;
    }
    const result=await api('preview',{spec});
    if(JSON.stringify(spec)!==JSON.stringify(build()))throw new Error('参数已改变，请重新预览。');
    preview={...result,spec};
    const c=preview.cost,space=c.disk_bytes>preview.free_bytes;
    $('projection').replaceChildren(kpis([['任务总数',number(c.jobs)],['预计归档',bytes(c.archive_bytes)],
       ['预计磁盘峰值',bytes(c.disk_bytes)],['当前可用',bytes(preview.free_bytes)]]),
       make('p',engineNames[spec.engine]),
       make('p',(spec.adaptive?'光子数上限 ':'光子数 ')+number(c.photons)+'（合计） · 分析内存约 '+bytes(c.analysis_bytes)+
         (spec.engine==='gpu'?' · GPU 计分缓冲约 '+bytes(c.gpu_tally_bytes):''),'note'),
       make('p','其中网格与逐批数据 '+bytes(c.output_bytes)+'。报告和日志按预留量估算。'+
         (spec.engine==='gpu'?'GPU 计分缓冲只占用部分显存。':''),'note'));
    if(c.referenced)$('projection').append(make('p','复用 '+c.referenced+' 项，其中等待原任务 '+c.waiting+' 项。仅估算新增计算。','note'));
    const cover=$('coverage');cover.replaceChildren();
    let partial=false;
    for(const t of preview.templates){
      const box=make('article'),areas=t.coverage.filter(v=>v.role!=='target_union');
      const pct=v=>v.state==='unscored'?'未计分':v.state==='full'?'100%':(v.coverage*100).toFixed(2)+'% 局部';
      partial ||= areas.some(v=>v.state!=='full');
      box.append(make('strong',t.case_id+' · '+t.name+' v'+t.revision+' · '+t.balls+' 球'),
        make('p',t.spacing_mm.join(' × ')+' mm　'+t.shape.join(' × ')+'　逐批保存 '+number(t.stored_cells)+' 体素','note'),
        make('p',areas.map(v=>v.label+' '+pct(v)).join('　'),'note'));
      const samples=t.samples||spec.packets.map(p=>({packets:p,per_seed:p*t.nominal,all_seeds:p*t.nominal*spec.seeds.length}));
      for(const sample of samples){
        const target=sample.requested_photons!=null?'目标 '+number(sample.requested_photons)+
          (spec.budget.basis==='all_seeds'?'（合计）':'（每次）')+' → ':'';
        box.append(make('p',target+number(sample.packets)+' 包 / 次 · 每次 '+number(sample.per_seed)+' 光子 · '+
          spec.seeds.length+' 个种子合计 '+number(sample.all_seeds)+(spec.adaptive?' 光子上限':' 光子'),'note'));
      }
      if(t.unavailable&&spec.adaptive)box.append(make("p",t.unavailable+" 个精度项取样或覆盖不足，可能运行到包数上限。","partial"));
      if(t.regional){
        const r=t.regional,issue=r.reason||r.warning;
        box.append(make('p',issue||('联合检查 '+r.lines+' 对邻球，连续 3 次达标后停止。'),issue?'partial':'note'));
      }
      cover.append(box);
    }
    if(partial){
      const box=make('div','部分结构未完整计分。保留原范围只统计已覆盖部分。 ','warning');
      box.append(button('扩大到完整 CT',()=>{$('extent').value='full';invalidate();design(false)},'link'));
      cover.append(box);
    }
    if(space)cover.append(make('div','可用磁盘空间不足，请修改参数后再预览。','warning'));
    $('previewCard').hidden=false;
    $('previewCard').scrollIntoView({block:'nearest'});
  }catch(e){error(e.message);invalidate()}
  finally{
    editing=false;
    $('settings').disabled=$('reload').disabled=$('discard').disabled=false;
    $('preview').disabled=!choose.size;
    $('register').disabled=!preview||preview.cost.disk_bytes>preview.free_bytes;
    target.textContent=title;
  }
}

function clearDetail(){
  detailVersion='';
  $('detailCard').hidden=true;
  $('controls').replaceChildren();
  $('batchTitle').textContent='';
}
function select(id){
  history.replaceState(null,'','#'+id);
  return followLink();
}
function followLink(){
  selected=location.hash.slice(1);
  clearDetail();
  error();
  return refresh();
}
window.addEventListener('hashchange',followLink);
function queueView(data){
  const stamp=JSON.stringify([data.queue,selected]);
  if(stamp===listVersion)return;
  listVersion=stamp;
  const box=$('queue');box.replaceChildren();
  $('batchCount').textContent=data.queue.length+' 组';
  if(selected&&!data.queue.some(b=>b.id===selected&&b.state!=='invalid')){
    box.append(make('p','指定实验 '+selected.slice(0,64)+' 不存在或记录异常，请核对编号或选择其他实验。','warning'));
  }
  if(!data.queue.length){
    const empty=make('div',null,'empty');
    empty.append(make('strong','还没有登记实验'),make('p','选好方案后，预览任务清单，核对计分范围和存储估算。'),
      make('p','同一次实验可以比较不同病例、方案版本、网格和样本量。'));
    empty.append(link('查看病例与导入','./#cases',false,'assist'));
    box.append(empty);
  }
  for(const b of data.queue){
    const el=button(null,()=>select(b.id),'batch'+(selected===b.id?' active':''));
    el.disabled=b.state==='invalid';
    el.title=b.detail;
    const text=make('div');text.append(make('strong',b.name),make('small',b.id));
    el.append(text,badge(b.state),meter(b.done,b.total),make('span',b.done+' / '+b.total));
    box.append(el);
  }
}
async function operate(action,id){
  if(inFlight||id!==selected||$('detailCard').hidden)return;
  inFlight=true;error();
  for(const b of $('controls').children)b.disabled=true;
  try{await api(action,{id})}catch(e){error(e.message)}
  finally{inFlight=false;detailVersion='';await refresh()}
}
function drawLive(status,b){
  const active=status.active?.id===b.id;
  if(!active)return;
  const line=$('batchLive');
  if(!line)return;
  const live=status.live;
  line.textContent=status.pausing?'本段保存或复核完成后暂停。':
    b.active&&status.phase?status.phase+' · 本任务 '+status.progress+'%'+(live?' · 已存 '+live.segments+' / '+live.total_segments+' 段，'+number(live.packets)+' 包':''):b.detail;
}
function details(b,status){
  $('detailCard').hidden=false;
  $('batchTitle').textContent=b.name;
  const controls=$('controls'),spec=b.spec;
  controls.replaceChildren();
  if(b.state==='running'){
    const pause=button(status.pausing?'等待暂停':'暂停实验',()=>operate('pause',b.id));
    pause.disabled=status.pausing||inFlight;controls.append(pause);
  }else if(b.state!=='complete'){
    const go=button(b.state==='ready'?'启动实验':'继续实验',()=>operate('start',b.id),'primary');
    go.disabled=!status.ready||status.busy||inFlight;controls.append(go);
  }
  const desc=make('div',null,'row');
  desc.append(badge(b.state),make('strong',b.done+' / '+b.total+' 项'),make('span',b.id,'note'));
  const info=$('detail'),storage={compact:'精简',standard:'标准',full:'完整研究'};
  info.replaceChildren(desc,meter(b.done,b.total),
    make('p',b.detail,b.state==='error'?'warning':''),
    make('p',[engineNames[spec.engine],spec.precision==='regional-v1'?'晶格峰谷与区域联合停止':spec.adaptive?'自适应停止':'固定包数',
      storage[spec.storage]+'保存',spec.seeds.length+' 组种子','估计磁盘峰值 '+bytes(b.cost.disk_bytes)].join(' · '),'note'));
  const compare=spec.flights?.length>1;
  if(spec.engine!=='cpu'&&!compare){
    const saved=make('details',null,'note');
    saved.append(make('summary','原登记参数'),make('p',recordedLabel(b.tasks[0]?.flight??spec.flights?.[0])+
      ' · 每段 '+number(spec.segment_packets)+' 包'));
    info.append(saved);
  }
  if(b.state==='running'){const live=make('p');live.id='batchLive';info.append(live);drawLive(status,b)}
  if(b.state!=='complete'&&b.state!=='running'&&(!status.ready||status.busy)){
    info.append(make('p',!status.ready?status.message:'等待本机当前任务完成。','note'));
  }
  const downloads=$('downloads');downloads.replaceChildren();
  if(b.state==='complete'){
    const prefix='experiments/'+b.id+'/summary.';
    downloads.append(link('打开对照报告 ↗',prefix+'html',null,'btn primary'));
    for(const ext of ['csv','json','html'])downloads.append(link('导出 '+ext.toUpperCase(),prefix+ext,b.id+'-summary.'+ext,'btn'));
  }
  const table=make('table'),head=table.createTHead().insertRow();
  const method=(compare?'登记方式':'计算模式')+(spec.engine==='pair'?' / 每端样本':' / 每次样本');
  for(const h of ['病例与版本','网格 · mm',method,'种子','进度','结果'])head.append(make('th',h));
  const body=table.createTBody();
  for(const r of b.tasks){
    const t=b.templates[r.template],last=r.attempts.at(-1),row=body.insertRow();
    const plan=row.insertCell();
    plan.append(make('strong',t.name+' v'+t.revision),make('small',t.case_id+' · '+t.balls+' 球'));
    plan.title=t.sha256;
    row.insertCell().textContent=t.spacing_mm.join('×');
    const mode=compare?recordedLabel(r.flight):engineNames[spec.engine];
    row.insertCell().append(make('span',mode+' · '+number(r.packets)+' 包'),
      make('small',(spec.adaptive?'上限 ':'')+number(t.nominal*r.packets)+' 光子'));
    row.insertCell().textContent=r.seed;
    const state=r.complete?'complete':b.active===r.job?'running':last?.state==='running'?'interrupted':last?.state==='complete'?'review':last?.state||'pending';
    const phase=row.insertCell();phase.append(badge(state));
    if(r.reuse)phase.append(make('small',r.complete?'已复用':r.reuse.receipt?'待复核':'等待原任务'));
    if(last)phase.title=last.detail||'等待复核';
    if(r.attempts.length>1)phase.append(make('small',r.attempts.length+' 次启动'));
    const actions=row.insertCell();
    if(r.complete){
      const path='results/'+r.job+'/';
      actions.append(link('报告 ↗',path+'report.html'),link('对比 ↗','review.html#'+r.job),link('NPZ',path+'dose.npz','dose-'+r.job+'.npz'));
    }else actions.textContent='—';
  }
  const list=$('tasks'),top=list.scrollTop,left=list.scrollLeft;
  list.replaceChildren(table);list.scrollTop=top;list.scrollLeft=left;
}
async function refresh(reload=false){
  const version=++pollVersion;
  try{
    const data=await api('list');
    if(version!==pollVersion)return;
    const load=!listing||reload||JSON.stringify(data.cases)!==JSON.stringify(listing.cases);
    const changed=JSON.stringify(data.flight_capabilities)!==JSON.stringify(listing?.flight_capabilities);
    listing=data;
    if(changed){invalidate();detailVersion='';}
    const status=data.status;
    $('connection').textContent=status.ready?(status.busy?'正在计算':'环境就绪'):'环境未就绪';
    $('connection').title=status.message;
    $('connection').className=status.ready?'ok':'';
    if(load){
      const current=$('case').value;
      $('case').replaceChildren(...data.cases.map(t=>new Option(t.title,t.id)));
      if(data.cases.some(c=>c.id===current))$('case').value=current;
      await plans();
      if(version!==pollVersion)return;
    }
    const valid=b=>b.state!=='invalid';
    // A bookmarked or explicitly selected batch must never resolve to another job.
    const target=location.hash.slice(1);
    let item=data.queue.find(b=>b.id===(target||selected)&&valid(b));
    if(target&&!item){
      selected=target;clearDetail();queueView(data);return;
    }
    if(!item)item=data.queue.find(b=>b.state==='running')||data.queue.find(valid);
    if(selected!==item?.id)clearDetail();
    selected=item?.id||'';
    queueView(data);
    if(!item){$('detailCard').hidden=true;return}
    const mark=JSON.stringify([item,status.ready,status.busy,status.pausing]);
    if(mark===detailVersion){drawLive(status,item);return}
    const detail=await api('detail',{id:item.id});
    if(version!==pollVersion)return;
    if(detail.id!==item.id||detail.state==='invalid')throw Error('实验详情与所选记录不一致，请刷新。');
    details(detail,status);detailVersion=mark;
  }catch(e){
    if(version!==pollVersion)return;
    clearDetail();
    $('connection').textContent='未连接';$('connection').className='';error(e.message);
  }
}
$('case').addEventListener('change',plans);
$('reload').addEventListener('click',()=>{error();refresh(true)});
$('preview').addEventListener('click',()=>design(false));
$('discard').addEventListener('click',invalidate);
$('register').addEventListener('click',()=>design(true));
$('settings').addEventListener('input',invalidate);
async function monitor(){
  await refresh();
  setTimeout(monitor,listing?.status?.busy?1400:4100);
}
invalidate();monitor();
