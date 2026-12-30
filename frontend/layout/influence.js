(() => {
'use strict';
const dialog=document.getElementById('influenceDialog');
const $=id=>document.getElementById('if'+id);
const msg=(text='',bad=false)=>{
  $('Message').textContent=text;
  $('Message').dataset.error=String(bad);
};
const put=(id,v)=>{$(id).textContent=v;};
const el=(tag,text,kind)=>{
  const node=document.createElement(tag);
  if(text!=null)node.textContent=text;
  if(kind)node.className=kind;
  return node;
};
const dim=text=>el('p',text,'if-dim');
const num=x=>Number.isFinite(x)?Number(x.toPrecision(5)).toString():'—';
const pct=x=>Number.isFinite(x)?(100*x).toFixed(2)+'%':'—';
const count=x=>new Intl.NumberFormat('zh-CN').format(x);
const bytes=x=>x>=2**30?(x/2**30).toFixed(2)+' GiB':(x/2**20).toFixed(1)+' MiB';
const label=kind=>kind==='uniformity'?'核心均匀':kind==='direction'?'方向均衡':'原方案';
const value=id=>$(id).valueAsNumber;
const same=(a,b)=>Boolean(a&&b&&a.case_id===b.case_id&&a.id===b.id&&a.revision===b.revision&&a.sha256===b.sha256);
const stats=(...rows)=>{
  const box=el('div',null,'if-values');
  for(const [title,v] of rows){
    const cell=el('div');
    cell.append(dim(title),el('b',v));
    box.append(cell);
  }
  return box;
};
function table(headers,rows,highlight=-1){
  const box=el('div',null,'if-scroll'),t=el('table');
  const h=t.createTHead().insertRow();
  for(const name of headers)h.append(el('th',name));
  const b=t.createTBody();
  rows.forEach((cells,i)=>{
    const tr=b.insertRow();
    if(i===highlight)tr.dataset.current='true';
    for(const v of cells)tr.insertCell().append(v instanceof Node?v:String(v));
  });
  box.append(t);
  return box;
}
function details(title,...children){
  const d=el('details');
  d.append(el('summary',title),...children);
  return d;
}
function exportJSON(data){
  const link=el('a');
  const url=URL.createObjectURL(new Blob([JSON.stringify(data,null,2)],{type:'application/json'}));
  link.href=url;link.download='ideal-beam-'+data.id+'.json';link.click();
  setTimeout(()=>URL.revokeObjectURL(url),2000);
}
window.LatticeInfluence={open:async({request,ref,plan=null,index=-1,save=null,task=null})=>{
  if(dialog.open)return;
  const controller=new AbortController(),signal=controller.signal;
  const listen=(node,kind,fn)=>node.addEventListener(kind,fn,{signal});
  const query=(action,data={})=>request('influence',{action,...data});
  const body=$('Content'),controls=$('Actions');
  let result,settings,mode='weight',working=false,running=false,valid=false,timer;
  let stateID='',previous=null;
  const editor=Boolean(plan);
  const live=()=>dialog.open&&!signal.aborted;
  const buttons=()=>{
    const busy=working||running;
    $('Weight').disabled=busy||!valid;
    $('Move').disabled=busy||!valid||!editor;
    $('Parameters').disabled=busy||!valid;
    $('Inspect').disabled=busy||!valid||!editor||(mode==='move'&&!$('Sphere').options.length);
    $('Previous').disabled=busy;
    $('Stop').disabled=!running||working;
    $('Close').disabled=working&&!running;
    body.inert=controls.inert=working;
  };
  async function guard(fn){
    if(working||!live())return;
    working=true;buttons();msg();
    try{await fn();}
    catch(e){if(live())msg(e.message,true);}
    finally{working=false;if(live())buttons();}
  }
  function button(text,fn,primary=false){
    const b=el('button',text,primary?'if-primary':'');
    b.type='button';
    listen(b,'click',()=>guard(fn));
    return b;
  }
  function finish(data){
    result=data;
    dialog.close();
  }
  function page(title,info=''){
    put('Section',title);put('Meta',info);msg();
    body.replaceChildren();controls.replaceChildren();
    $('Progress').hidden=!running;
    $('Content').parentElement.scrollTop=0;
  }
  function pick(kind){
    mode=kind;
    const move=mode==='move';
    $('Weight').setAttribute('aria-pressed',String(!move));
    $('Move').setAttribute('aria-pressed',String(move));
    $('Fit').hidden=move;$('Adjust').hidden=!move;
    put('Inspect',move?'检查几何候选':'检查范围与用量');
    buttons();
  }
  function startPage(){
    if(!settings||!valid||running)return;
    const move=mode==='move';
    const n=value('Segments'),total=n*settings.photons;
    const ok=Number.isInteger(n)&&n>=4&&n<=100&&n%4===0;
    put('Photons',ok?count(total)+' 入射光子':'段数应为 4 的倍数，范围 4 至 100');
    $('Margin').disabled=!$('Organs').querySelector('[data-avoid]:checked');
    page(move?'单球几何检查':'筛选基线','原生 CT 全域网格');
    if(!editor){body.append(dim('在布球窗口打开原方案，可继续筛选。'));return;}
    body.append(stats(['晶格球',plan.spheres.length],['已锁定',settings.locked],
                      move?['可调整',plan.spheres.length-settings.locked]:['照射方向',plan.beam.mode==='preset'?'24 · XZ':'自定义']));
    if(move){
      body.append(dim($('Sphere').options.length?'逐项检查靶区边界、全局球间距与器官表面间距。只修改所选球的草稿。':'当前没有可调整的球。'));
      return;
    }
    if(plan.beam.mode!=='preset'||plan.spheres.some(b=>b.weight!==1)||plan.spheres.length<2)
      body.append(el('p','优化基线需至少 2 个等通量球、球权重 1 和 24 向 XZ 预设。','if-warn'));
    if(ok)body.append(table(['样本用途','独立段','光子数'],[
      ['拟合权重',n*3/4,count(total*3/4)],['留出筛选',n/4,count(total/4)]
    ]));
    body.append(dim('固定球位与束径，保留锁定球的相对通量。入围方案需另行完整复算。'));
    protection();
    if(previous&&!previous.complete)msg('已恢复上次参数。继续时将核对并复用已完成的分量。');
  }
  function protection(){
    body.append(details('查看逐靶区与器官约束',table(['指标','相对原方案'],[
      ['靶区平均剂量','≥ 98%'],['D95、球核均值、峰值 P10、PVDR','≥ 95%'],
      ['峰值变异系数、谷值 P90','≤ 105%'],['器官 D2、均值','≤ 105%']
    ])));
  }
  function populate(s,params){
    settings=s;previous=s.previous;valid=true;$('Parameters').hidden=!editor;
    $('Segments').value=params?.segments??12;
    $('Seed').value=params?.seed??s.seed;
    $('Shift').value=1;$('Diameter').value=1;
    $('Margin').value=params?.margin_mm??0;
    $('Previous').hidden=!previous?.complete||!editor;
    $('OrganPanel').hidden=!s.organs.length;
    $('Organs').replaceChildren();
    for(const item of s.organs){
      const row=el('div',null,'if-organ'),include=el('input'),avoid=el('input');
      include.type=avoid.type='checkbox';
      include.dataset.include=avoid.dataset.avoid=String(item.index);
      include.setAttribute('aria-label','统计 '+item.name);
      avoid.setAttribute('aria-label','避让 '+item.name);
      include.checked=params?params.selected.includes(item.index):true;
      avoid.checked=Boolean(params?.avoid.includes(item.index));
      listen(avoid,'change',()=>{if(avoid.checked)include.checked=true;});
      listen(include,'change',()=>{if(!include.checked)avoid.checked=false;});
      row.append(el('span',item.name),include,avoid);
      $('Organs').append(row);
    }
    $('Sphere').replaceChildren();
    if(editor)plan.spheres.forEach((b,i)=>{
      if(!b.locked)$('Sphere').append(new Option('球 '+(i+1)+'   ·   Ø '+num(b.diameter_mm??plan.targets[b.target].diameter_mm)+' mm',String(i),false,i===index));
    });
    pick('weight');startPage();
  }
  function readParams(){
    if(!$('Margin').disabled&&!$('Margin').reportValidity())throw new Error('请核对器官间距。');
    const list=k=>Array.from($('Organs').querySelectorAll('[data-'+k+']:checked'),e=>Number(e.dataset[k]));
    const common={avoid:list('avoid'),margin_mm:$('Margin').disabled?0:value('Margin')};
    if(mode==='move')return {...common,index:Number($('Sphere').value),shift_mm:value('Shift'),diameter_step_mm:value('Diameter')};
    return {...common,segments:value('Segments'),seed:value('Seed'),selected:list('include')};
  }
  function geometry(screen){
    if(!editor||screen.plan!==ref.sha256||screen.kind!=='geometry_only')throw new Error('几何基线已改变。');
    page('球 '+(screen.index+1)+' · 可行调整',screen.accepted.length+' 项可行 · '+screen.rejected.length+' 项排除');
    const move=r=>r.axis==null?'原位':'XYZ'[r.axis]+(r.offset_mm>0?'+':'')+num(r.offset_mm);
    const rows=screen.accepted.map(r=>[move(r),num(r.diameter_mm),num(r.beam_mm),num(r.boundary_mm),
      num(r.organ_gap_mm),button('写入草稿',()=>finish({sphere:r.ball,index:screen.index}))]);
    if(rows.length)body.append(table(['位移','球径','束径','靶界余量','最小器官间距',''],rows));
    if(screen.rejected.length)body.append(details('排除原因',table(['位移','球径变化','原因'],screen.rejected.map(r=>[move(r),num(r.change_mm),r.reason]))));
    msg('单位 mm · 几何改变后需重新计算剂量。');
  }
  function costPage(data,params){
    const c=data.cost;
    page('用量预估',c.components+' 个分量 · '+count(c.columns)+' 个研究体素');
    body.append(stats(['总光子数',count(c.photons)],['待采集段数',c.new_segments],['待复核缓存',c.possible_hits]));
    body.append(table(['资源','预估上限'],[
      ['分量额外显存',bytes(c.new_segments?c.gpu_extra:0)],['新增缓存',bytes(c.storage_max)],
      ['临时磁盘',bytes(c.scratch_max)],['当前可用磁盘',bytes(c.free_bytes)]
    ]));
    const gaps=data.geometry.clearances;
    if(gaps.length)body.append(table(['避让器官','最近球','表面间距'],gaps.map(x=>[x.label,x.sphere,num(x.gap_mm)+' mm'])));
    if(c.free_bytes<c.scratch_max+c.storage_max)body.append(el('p','磁盘可能不足。空间不足时保留已核验段。','if-warn'));
    controls.append(button(c.new_segments?'开始 GPU 筛选':'复用缓存并筛选',async()=>{
      const status=await query('start',{ref,params});
      if(live())monitor(status);
    },true));
    msg('仅本机保存 · 缓存按实际非零分量占用空间。');
  }
  const fieldNames={mean:'均值',d95:'D95',d2:'D2',core_mean:'球核均值',peak_p10:'峰值 P10',peak_cv:'峰值 CV',pvdr:'PVDR',valley_p90:'谷值 P90'};
  function reviewPage(review){
    if(!same(review.ref,ref))throw new Error('筛选结果与所选方案版本不一致。');
    const h=review.holdout;
    page('留出样本结果','拟合 '+review.training.segments+' 段 · 留出 '+h.segments+' 段');
    const variants=[{kind:'base',metrics:h.baseline},...h.reviewed];
    const rated=h.reviewed.filter(r=>r.accepted);
    body.append(stats(['训练候选',review.training.distinct],['留出复核',h.reviewed.length],['入围待复算',rated.length]));
    body.append(dim(review.unit+' · 基于 '+count(h.segments*review.photons_per_segment)+' 个留出光子'));
    for(let i=0;i<h.baseline.targets.length;i++){
      const target=h.baseline.targets[i];
      body.append(el('h4',target.label+(target.balls?' · '+target.balls+' 球':'')));
      const rows=variants.map(v=>{
        const t=v.metrics.targets[i];
        return [label(v.kind),num(t.d95),num(t.mean),num(t.core_mean),pct(t.core_cv),pct(t.peak_cv),num(t.pvdr)];
      });
      body.append(table(['方案','D95','均值','球核均值','球核 CV','峰值 CV','PVDR'],rows));
      if(target.balls)body.append(details('方向差、峰谷及剖面',table(['方案','方向差','峰值 P10','谷值 P90','剖面数'],variants.map(v=>{
        const t=v.metrics.targets[i];return [label(v.kind),pct(t.direction_gap),num(t.peak_p10),num(t.valley_p90),t.lines];
      }))));
    }
    if(h.baseline.organs.length)body.append(details('器官剂量 · '+h.baseline.organs.length+' 项',
      table(['器官','方案','均值','D2'],h.baseline.organs.flatMap((x,i)=>variants.map(v=>{
        const o=v.metrics.organs[i];return [x.label,label(v.kind),num(o.mean),num(o.d2)];
      })))));
    for(const r of h.reviewed){
      const reason=r.accepted?'通过留出筛选':r.violations.length?'未通过约束':'目标未改善';
      const name=label(r.kind);
      body.append(el('h4',name+' · '+reason+(r.conserve_by_target?' · 各靶区总通量不变':''),r.accepted?'if-pass':'if-warn'));
      if(r.violations.length)body.append(table(['结构','指标','原方案','候选'],r.violations.map(v=>[v.label,fieldNames[v.field]||v.field,num(v.reference),num(v.value)])));
      body.append(details('查看相对权重',dim('各球'),el('p',r.spots.map(x=>x/1000).join('   ·   ')),dim('24 个方向'),el('p',r.directions.map(x=>x/1000).join('   ·   '))));
    }
    protection();
    if(rated.length&&editor){
      const menu=el('select');menu.setAttribute('aria-label','选择入围方案');
      rated.forEach(r=>menu.append(new Option(label(r.kind),r.kind)));
      body.append(menu);
      controls.append(button('另存并载入副本',async()=>{
        const copy=await query('copy',{id:review.id,kind:menu.value});
        if(live())finish({copy});
      }));
      controls.append(button('准备独立复算',()=>verification(review,menu.value),true));
      msg('入围结果仍需独立复算，原方案保留。');
    }else if(!rated.length)msg('没有通过留出筛选的候选，保留原方案。');
    else msg('在布球窗口打开原方案，可另存候选或登记复算。');
    controls.append(button('导出 JSON',()=>exportJSON(review)));
  }
  function verification(review,kind){
    page('独立完整复算',label(kind)+' · 对照原方案');
    const amount=el('input');
    amount.id='ifRepeat';amount.type='number';amount.value=100;amount.min=1;amount.max=1000;amount.step=1;
    const desc=el('label','每个方案的独立段数');desc.append(amount);
    const note=dim(''),preview=el('div');
    body.append(desc,note,dim('预览时另存候选副本。两组采用相同的新种子、相同光子数和原生 CT 全域计分。'),preview);
    const back=button('返回结果',()=>reviewPage(review));
    const prepare=button('另存并预览',async()=>{
      const n=amount.valueAsNumber;
      if(!Number.isInteger(n)||n<1||n>1000)throw new Error('请填写 1 至 1000 个独立段。');
      const ready=await query('verification',{id:review.id,kind,segments:n});
      result={refresh:true};
      if(!live())return;
      const p=ready.preview;
      if(!live())return;
      if(!p.cost||!p.digest||p.cost.jobs!==2||p.templates?.length!==2||
         !p.templates.every(x=>x.nominal*100===review.photons_per_segment)||
         p.cost.photons!==(2-(p.cost.referenced||0))*n*review.photons_per_segment)throw new Error('队列中两种方案的光子预算不匹配。');
      preview.replaceChildren(table(['复算条件','核对值'],[
        ['起始种子',ready.spec.seeds[0]],['每组实际光子数',count(n*review.photons_per_segment)],
        ['还需新算的光子数',count(p.cost.photons)],['可复用或等待的记录',p.cost.referenced||0],['预计峰值磁盘',bytes(p.cost.disk_bytes)],['可用磁盘',bytes(p.free_bytes)]
      ]));
      controls.replaceChildren(back,button('登记到批量实验',async()=>{
        const created=await query('register',{id:review.id,kind,segments:n,digest:p.digest});
        if(!live())return;
        if(!/^[A-Za-z0-9-]+$/.test(created.id))throw new Error('未能确认实验编号。');
        amount.disabled=true;
        const link=el('a','打开批量实验','if-link if-primary');
        link.href='experiments.html#'+created.id;link.target='_blank';link.rel='noopener';
        controls.replaceChildren(back,link);
        msg('已登记。请在批量实验中启动，不会自动占用显卡。');
      },true));
      msg('候选已另存。确认用量后登记实验。');
    },true);
    const refresh=()=>{
      preview.replaceChildren();msg();
      note.textContent=amount.validity.valid&&amount.value?'每组 '+count(amount.valueAsNumber*review.photons_per_segment)+' 入射光子':'';
      controls.replaceChildren(back,prepare);
    };
    listen(amount,'input',refresh);refresh();
  }
  async function read(id){
    const data=await query('review',{id});
    if(live())reviewPage(data.review);
  }
  function waitForStatus(){
    clearTimeout(timer);
    timer=setTimeout(async()=>{
      if(!live()||!running)return;
      try{
        const s=await query('status');
        if(!live())return;
        if(s.task?.id!==stateID){
          running=false;buttons();$('Progress').hidden=true;
          await read(stateID);return;
        }
        monitor(s);
      }catch(e){
        if(!live())return;
        msg(e.message,true);
        if(running)waitForStatus();
      }
    },1100);
  }
  function monitor(s){
    const t=s.task;
    if(!same(t?.ref,ref))throw new Error('任务与当前基线不匹配。');
    running=s.busy;
    if(stateID!==t.id){
      stateID=t.id;
      page('权重筛选','原生 CT · '+count(t.total*settings.photons)+' 光子');
      body.append(dim('关闭窗口后任务可继续。请在工作台下方查看进度。'));
    }
    $('Progress').hidden=!s.busy;
    put('Count','已核验 '+t.completed+' / '+t.total+' 段');put('Percent',t.progress+'%');
    $('Bar').value=t.progress;
    msg(t.detail,t.state==='error');
    buttons();
    if(s.busy){
      $('Stop').disabled=t.state!=='running';
      waitForStatus();return;
    }
    previous={id:t.id,complete:t.state==='complete',params:t.params};
    $('Previous').hidden=!previous.complete||!editor;
    if(previous.complete)read(t.id).catch(e=>{if(live())msg(e.message,true);});
    else{
      page(t.state==='cancelled'?'已停止':'未完成');
      body.append(dim('保留同一组参数，继续时将复用已核验的分量。'));
      msg(t.detail,t.state!=='cancelled');
    }
  }
  async function initialize(){
    put('Name',plan?plan.name+' · '+(plan.revision?'v'+plan.revision:'未保存'):'已保存方案');
    if(!ref){
      page('保存筛选基线');
      body.append(dim('当前有未保存的编辑。保存版本后可随时对照原始权重。'));
      controls.append(button('保存为基线',async()=>{
        const saved=await save();
        if(!live())return;
        plan=saved.plan;
        ref={id:plan.id,case_id:plan.case_id,revision:plan.revision,sha256:saved.sha256};
        await initialize();
      },true));
      return;
    }
    msg('正在检查已保存方案…');
    const s=await query('options',{ref});
    if(!live())return;
    const linked=s.task&&same(ref,s.task.ref)&&(!task||s.task.id===task.id);
    populate(s,linked&&s.busy?s.task.params:task?.params??s.previous?.params);
    if(linked&&(s.busy||task))monitor(s);
    else if(task)await read(task.id);
    else if(s.busy)msg('其他方案正在筛选，请等待或从工作台查看任务。');
  }
  const done=new Promise(resolve=>{
    listen(dialog,'close',()=>{
      clearTimeout(timer);controller.abort();
      body.replaceChildren();controls.replaceChildren();$('Organs').replaceChildren();
      resolve(result);
    });
  });
  listen(dialog,'cancel',e=>{if(working&&!running)e.preventDefault();});
  listen($('Close'),'click',()=>dialog.close());
  listen($('Weight'),'click',()=>{pick('weight');startPage();});
  listen($('Move'),'click',()=>{pick('move');startPage();});
  listen($('Parameters'),'input',startPage);
  listen($('Parameters'),'change',startPage);
  listen($('Previous'),'click',()=>guard(()=>read(previous.id)));
  listen($('Inspect'),'click',()=>guard(async()=>{
    const params=readParams();
    msg('正在核对几何与范围…');
    if(mode==='weight'){
      const d=await query('estimate',{ref,params});
      if(live())costPage(d,params);
    }else{
      const d=await query('geometry',{ref,params});
      if(live())geometry(d.screen);
    }
  }));
  listen($('Stop'),'click',()=>guard(async()=>{
    const s=await query('cancel',{id:stateID});
    if(live())monitor(s);
  }));
  dialog.showModal();
  $('OrganPanel').hidden=true;$('Previous').hidden=true;$('Progress').hidden=true;
  $('Parameters').hidden=!editor||!ref;$('SideActions').hidden=!editor;
  put('Photons','');$('Sphere').replaceChildren();
  page('核对基线');
  await guard(initialize);
  return done;
}};
})();
