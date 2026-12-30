'use strict';

(()=>{
const $=id=>document.getElementById('lp'+id);
const clone=obj=>JSON.parse(JSON.stringify(obj));
const set=(id,value)=>{$(id).value=value??'';};
const val=id=>$(id).value.trim();
const show=(id,flag)=>{$(id).hidden=!flag;};
const say=(id,text)=>{$(id).textContent=text;};
// Object key order can change when the beam editor rebuilds arc fields.
// Array order (spheres, arcs, weights and samples) remains significant.
function equal(a,b){
  if(a===b)return true;
  if(!a||!b||typeof a!=='object'||typeof b!=='object'||Array.isArray(a)!==Array.isArray(b))return false;
  const keys=Object.keys(a);
  return keys.length===Object.keys(b).length&&keys.every(k=>Object.hasOwn(b,k)&&equal(a[k],b[k]));
}
const mm=x=>x==null?'—':String(Number(x.toFixed(4)));
const numbers=(s,n,title)=>{
  const fields=s.trim().split(/[\s,，]+/);
  if(fields.length!==n||fields.some(x=>!x||!Number.isFinite(Number(x))))
    throw new Error('请填写'+title+'的 '+n+' 个数值。');
  return fields.map(Number);
};
function field(id,title,optional=false){
  const node=$(id);
  if(node.validity.badInput)throw new Error('请检查'+title+'。');
  if(optional&&!val(id))return null;
  if(!Number.isFinite(node.valueAsNumber))throw new Error('请填写'+title+'。');
  return node.valueAsNumber;
}
const rows=(id,n,title)=>val(id).split(/\r?\n/).filter(s=>s.trim()).map(s=>numbers(s,n,title));
const lines=items=>items.map(r=>r.join(', ')).join('\n');
const uid=()=>'s'+[...crypto.getRandomValues(new Uint8Array(8))].map(x=>x.toString(16).padStart(2,'0')).join('');
const hints={
  pick:'切片点击定位，滚轮逐层浏览。三维拖动旋转，滚轮缩放。点击球可选中。',
  add:'点击切片添加球。点击三维图时，深度取当前十字线所在的观察平面。新球默认锁定。',
  move:'拖动球，或选中后点击目标位置。保留该球的垂直深度，移动后自动锁定。',
  remove:'点击要删除的球。误删可撤销。'
};
function visibility(){
  const kind=val('Kind'),advanced=val('SpacingMode')==='advanced',regular=!['custom','random'].includes(kind);
  show('Auto',kind!=='custom');
  show('SpacingRow',kind!=='custom');
  show('InsetBox',val('Boundary')==='inset');
  show('Advanced',advanced&&regular);
  show('GapBox',advanced||kind==='custom');
  show('SpacingBox',!advanced&&kind!=='custom');
  show('AnchorBox',regular);
  show('SeedBox',kind==='random');
  show('BeamBox',!$('Linked').checked);
  show('ArcBox',val('Mode')==='arc');
  show('SweepBox',val('Mode')==='sweep');
  if(val('Mode')==='sweep')BeamEditor.summary();
  show('VectorsBox',val('Mode')==='vectors');
  show('SpectrumBox',val('Spectrum')==='custom');
  show('RangeBox',val('Sampling')==='custom');
  traceController?.sync();
}
function loadPattern(t){
  set('Kind',t.kind);set('Diameter',t.diameter_mm);set('SpacingMode',t.spacing_mode);
  set('Spacing',t.spacing_mm);set('Pitch',t.pitch_mm.join(' '));
  set('Shift',t.layer_offset_mm.join(' '));set('Gap',t.gap_mm);
  set('Boundary',t.boundary);set('Inset',t.inset_mm);
  set('Anchor',t.anchor_mm?.join(' '));set('Count',t.count);set('Seed',t.seed);
}
function pattern(t){
  const kind=val('Kind'),advanced=val('SpacingMode')==='advanced',regular=!['custom','random'].includes(kind);
  t.kind=kind;t.diameter_mm=field('Diameter','默认球径');t.spacing_mode=val('SpacingMode');
  if(kind!=='custom'&&!advanced)t.spacing_mm=field('Spacing','球心距');
  if(regular&&advanced){
    t.pitch_mm=numbers(val('Pitch'),3,'三轴间距');
    t.layer_offset_mm=numbers(val('Shift'),2,'层间偏移');
  }
  t.gap_mm=advanced||kind==='custom'?field('Gap','最小球面间距'):0;
  t.boundary=val('Boundary');
  t.inset_mm=t.boundary==='inset'?field('Inset','额外内缩'):0;
  if(kind!=='custom')t.count=field('Count','靶区球数上限');
  if(kind==='random')t.seed=field('Seed','随机种子');
  if(regular)t.anchor_mm=val('Anchor')?numbers(val('Anchor'),3,'晶格原点'):null;
}
let traceController=null;
function loadSource(plan){
  const b=plan.beam,s=plan.sampling;
  $('Linked').checked=b.linked;
  set('Beam',b.diameter_mm);set('Fluence',b.fluence);set('Mode',b.mode);
  set('Angles',b.count);set('Offset',b.offset_deg);set('Vectors',lines(b.directions));
  BeamEditor.load(b.arcs??[BeamEditor.band(60)],b.angular_weights,b.tilts);
  set('Spectrum',b.spectrum.length?'custom':b.preset);set('Energy',lines(b.spectrum));
  set('Sampling',s.mode);set('Middle',s.midpoint_mm);set('Ranges',lines(s.ranges_mm));
}
function source(p){
  const b=p.beam,s=p.sampling;
  b.linked=$('Linked').checked;
  if(!b.linked)b.diameter_mm=field('Beam','统一束径');
  b.mode=val('Mode');b.fluence=val('Fluence');
  if(b.mode==='arc'){
    b.count=field('Angles','方向数量');b.offset_deg=field('Offset','起始角');
    if(!Number.isInteger(b.count)||b.count<1||b.count>720||Math.abs(b.offset_deg)>360)
      throw Error('请设置 1 至 720 个方向，起始角范围为 ±360°。');
  }
  b.directions=b.mode==='vectors'?rows('Vectors',4,'方向与权重'):[];
  if(b.mode==='vectors'&&!b.directions.length)throw new Error('请填写至少一条三维方向及权重。');
  delete b.arcs;delete b.angular_weights;delete b.tilts;
  if(b.mode==='sweep')Object.assign(b,BeamEditor.read());
  if(val('Spectrum')==='custom'){
    b.spectrum=rows('Energy',2,'光子能谱');
    if(b.spectrum.length<2)throw new Error('请填写至少两行能量和权重。');
  }else{b.spectrum=[];b.preset=val('Spectrum');}
  s.mode=val('Sampling');s.midpoint_mm=field('Middle','中点半径');
  if(s.mode==='custom')s.ranges_mm=rows('Ranges',2,'球壳区间');
}
function status(message,error=false){
  say('Status',message);$('Status').dataset.error=String(error);
}
function tool(key,view){
  view.tool=key;
  for(const b of $('Tools').querySelectorAll('button')){
    b.setAttribute('aria-pressed',String(b.dataset.tool===key));
    b.title=hints[b.dataset.tool];
  }
}
function tab(key){
  for(const b of $('Tabs').querySelectorAll('button'))b.setAttribute('aria-pressed',String(b.dataset.tab===key));
  for(const s of $('Work').querySelectorAll('[data-lp]'))s.hidden=s.dataset.lp!==key;
  $('Review').parentElement.scrollTop=0;
  traceController?.sync();
}
function detail(row,b,plan){
  if(!b)return '当前靶区还没有球，可按坐标添加。';
  const d=b.diameter_mm??plan.targets[b.target].diameter_mm;
  const beam=b.beam_mm??(plan.beam.linked?d:plan.beam.diameter_mm);
  const message='球径 '+mm(d)+' mm · 束径 '+mm(beam)+' mm';
  if(!row)return message;
  return message+' · 光子占比 '+mm(100*row.fluence)+'% · 距边界 '+mm(row.clearance_mm)+
    ' mm · 最近球心距 '+mm(row.nearest_mm)+' mm';
}
function setBall(state,view){
  const {plan,selected,review}=state,b=plan.spheres[selected];
  const items=plan.spheres.map((ball,j)=>new Option((j+1)+' · '+view.scene.targets[ball.target].name+
     ' · '+(ball.locked?'锁定':'可重排'),String(j)));
  $('Ball').replaceChildren(...items);
  $('Ball').selectedIndex=selected;
  set('XYZ',(b?.center_mm||view.cross).join(' '));
  set('OneD',b?.diameter_mm);set('OneB',b?.beam_mm);set('Weight',b?.weight??1);
  $('Locked').checked=b?.locked??true;
  for(const k of ['Update','Remove','Locked'])$(k).disabled=!b;
  say('Detail',detail(review?.balls[selected],b,plan));
  state.ballDirty=false;
  state.coordsPending=false;
  show('DiscardBall',false);
}
function writeBall(b){
  const p=numbers(val('XYZ'),3,'球心坐标'),d=field('OneD','单球直径',true);
  const beam=field('OneB','单球束径',true);
  if(!equal(p,b.center_mm)||d!==b.diameter_mm||beam!==b.beam_mm)b.source='manual';
  b.center_mm=p;b.diameter_mm=d;b.beam_mm=beam;b.weight=field('Weight','单球光子权重');
  b.locked=$('Locked').checked;
}
function review(info,choose){
  const root=$('Review');root.replaceChildren();
  if(!info)return;
  const add=s=>{const line=document.createElement('div');line.textContent=s;root.append(line);};
  if(info.min_center_mm!=null)
    add('全局最近球心距 '+mm(info.min_center_mm)+' mm · 最小球面间距 '+mm(info.min_gap_mm)+' mm');
  for(const row of info.targets){
    if(!info.balls.length||info.targets.length===1&&!row.deformed)continue;
    const nearest=row.nearest_mm==null?'':' · 最近 '+mm(row.nearest_mm)+' mm';
    add(row.name+' · '+row.count+' 球'+nearest+(row.deformed?' · 自定义变形晶格':''));
  }
  for(const issue of info.issues.slice(0,10)){
    const b=document.createElement('button');b.type='button';b.textContent=issue.text;
    b.onclick=()=>choose(issue.balls.at(-1));root.append(b);
  }
  if(info.issues.length>10)add('另有 '+(info.issues.length-10)+' 项，请修正后再次检查。');
}
function summary(info){
  const g=info.generation;
  const prefix=g?'保留 '+g.locked+' 个锁定球，新增 '+g.added+' 个。':'';
  if(info.issues.length)return prefix+info.issues[0].text+' 共 '+info.issues.length+' 处待检查。';
  if(!info.valid)return prefix+'先选择排列方式，再点「自动布球」，或用「加球」手动放置。';
  return prefix+info.balls.length+' 球通过边界与间距检查。'+
         (g&&g.locked+g.added<g.requested?'受边界、间距或容量限制，未排到所设上限。':'');
}

// Browsing and editing own separate data. They share the actual canvases,
// camera and verified image buffers for exactly one imported CT at a time.
const board=document.getElementById('ctBoard'),dialog=document.getElementById('planDialog');
const views=$('Grid').closest('.lp-views');
board.before(dialog);
let active=null;
window.mountLatticeCT=({ct,request,current})=>{
  window.HospitalReview.bind(ct,request,()=>active?.ready);
  if(active&&(!ct||active.id!==ct.id||active.digest!==ct.digest)){
    active.view?.close();
    active=null;
    for(const canvas of views.querySelectorAll('canvas'))canvas.width=canvas.width;
    for(let i=0;i<4;i++)say('Caption'+i,'');
    delete $('Grid').dataset.source;
    $('Grid').classList.remove('single');
    $('RoiList').replaceChildren();
    $('Regions').hidden=true;
    say('Position','');
  }
  if(!ct)return;
  const plan=current.plan||{spheres:current.points.map((p,i)=>({
    center_mm:p,diameter_mm:10,target:current.point_targets?.[i]??0})),sampling:{mode:'fixed'}};
  const state={plan,owner:ct.read_only?-1:0,selected:-1};
  if(active){
    active.state=state;
    active.view?.redraw();
    return;
  }
  board.append(views);
  const session=active={id:ct.id,digest:ct.digest,state};
  const error=message=>{
    if(active!==session)return;
    if(session.editor)status(message,true);
    else say('Position',message);
  };
  const api=(action,data={})=>request('layout',{case_id:ct.id,action,...data});
  say('Position','正在读取本机 CT…');
  session.ready=(async()=>{
    const scene=await api('preview');
    if(session!==active)return;
    const view=session.view=new window.LatticePlanViews(scene,{
      state:()=>session.editor?.state||session.view?.hospital?.state||session.state,
      edit:(kind,index,p)=>{
        if(session.editor){
          if(document.getElementById('openPlan').disabled)return;
          return session.editor.edit(kind,index,p);
        }
        const ball=session.state.plan.spheres[index];
        if(kind==='pick'&&ball){
          session.state.selected=index;session.state.owner=ball.target;
          view.seek(ball.center_mm);
        }
      },
      planes:index=>api('slices',{index}),scene:()=>api('scene'),
      volume:part=>request('layout-volume/'+encodeURIComponent(ct.id)+'/'+part,undefined,true),error
    });
    view.init(plan.spheres[0]?.center_mm||scene.targets[0]?.center||[0,0,0]);
    return view;
  })().catch(e=>{session.failure=e;error(e.message);});
};

window.openLatticePlan=async({ct,request,current,apply,beforeApply,initialTab='pattern',opener=document.activeElement})=>{
  window.HospitalReview.close();
  const session=active;
  if(dialog.open||ct.read_only||!session||session.id!==ct.id||session.digest!==ct.digest)return;
  const startScroll={left:window.scrollX,top:window.scrollY,behavior:'instant'};
  const cancel=new AbortController();
  const shellLocks=['rail','appHeader','treeCases','flowImport'].map(id=>document.getElementById(id));
  // A task in another window can disable the launcher mid-edit. Leave the
  // viewer and Close usable, and keep the local busy lock on Work independent.
  const launcher=document.getElementById('openPlan');
  const editControls=[dialog.querySelector('.lp-side'),$('Undo'),$('Tools'),$('Save'),$('Check')];
  function syncEditLock(){
    const locked=launcher.matches(':disabled');
    if(locked&&editControls.some(el=>el.contains(document.activeElement)))
      $('Close').focus({preventScroll:true});
    for(const el of editControls)if(el.inert!==locked)el.inert=locked;
  }
  const editLock=new MutationObserver(syncEditLock);
  const on=(element,kind,fn)=>element.addEventListener(kind,fn,{signal:cancel.signal});
  const click=(id,fn)=>on($(id),'click',()=>run(fn));
  const state={plan:null,owner:0,selected:-1,review:null,ballDirty:false};
  let view=null,original=null,history=[],undo=[],busy=false,dirty=false,closed=false;
  let checkTimer,revision=0,confirmClose=0;
  const api=(action,data={})=>request('layout',{case_id:ct.id,action,...data});
  const error=text=>status(text,true);
  function historyTitle(){
    $('History').title=$('History').selectedOptions[0]?.textContent||'';
  }
  function stamp(){
    const p=state.plan;
    const label=p?(val('Name')||'未命名'):'';
    say('ActiveName',label);
    $('ActiveName').title=label;
    const project=ct.title.replace(/ · (?:待布球|\d+ 球)$/,'');
    say('Stamp',p?project+' · '+(p.revision?'v'+p.revision:'未保存')+(dirty?' · 已修改':''):'正在载入…');
  }
  function change(){
    confirmClose=0;
    dirty=true;state.review=null;revision++;
    stamp();review(null);
    clearTimeout(checkTimer);
    checkTimer=setTimeout(()=>inspect(false),450);
  }
  function snapshot(plan=clone(state.plan)){
    // The saved baseline belongs to this version only. Loading another version
    // must not turn an undo into a write against the wrong revision.
    return {plan,owner:state.owner,selected:state.selected,original};
  }
  function switching(){
    // Read the current form before any request, including edits made before
    // the delayed check. Add vs Update is an explicit decision, never guessed.
    const old=snapshot(gather({ball:false}));
    if(state.ballDirty){
      const values={};
      for(const key of ['XYZ','OneD','OneB','Weight']){
        if($(key).validity.badInput)throw Error('请先修正单球输入，或撤回未应用的单球编辑。');
        values[key]=$(key).value;
      }
      old.pending={values,locked:$('Locked').checked,coords:state.coordsPending};
    }
    return old;
  }
  function saveUndo(previous=snapshot()){
    undo.push(previous);
    if(undo.length>40)undo.shift();
    $('Undo').disabled=false;
  }
  function setBusy(v){
    busy=v;$('Work').inert=v;
    $('Check').disabled=$('Save').disabled=v||!state.plan;
    $('Close').disabled=v&&Boolean(state.plan);
    if(v)clearTimeout(checkTimer);
  }
  async function run(fn){
    if(busy||closed)return;
    const fromVersion=$('Versions').contains(document.activeElement);
    setBusy(true);
    try{await fn();}
    catch(e){if(!closed)error(e.message);}
    finally{
      if(!closed){
        setBusy(false);
        // The trigger becomes hidden after loading. Keep keyboard navigation
        // in the version area, without stealing focus if the user moved on.
        if(fromVersion&&!$('Versions').open&&document.activeElement===document.body)
          $('Versions').querySelector('summary').focus({preventScroll:true});
      }
    }
  }
  function gather({ball=true,update=false}={}){
    // The same fields serve Add and Update. A timer, selection change or
    // geometry check must never guess which operation a coordinate edit meant.
    if(ball&&(state.coordsPending||state.ballDirty&&state.selected<0)&&!update)
      throw new Error(state.selected<0?'新坐标尚未应用，请点击「按坐标加球」。':
        '新坐标尚未应用，请选择「按坐标加球」或「更新选中球」。');
    const p=clone(state.plan);
    p.name=val('Name');
    pattern(p.targets[state.owner]);
    source(p);
    if(ball&&state.ballDirty&&state.selected>=0)writeBall(p.spheres[state.selected]);
    return p;
  }
  function absorb(opts){
    const p=gather(opts);
    if(!equal(p,state.plan)){
      saveUndo();state.plan=p;change();
    }
    state.ballDirty=false;
  }
  function showInfo(info){
    state.review=info;
    review(info,n=>run(()=>{absorb();choose(n);tab('ball');}));
    const i=state.selected;
    say('Detail',detail(info?.balls[i],state.plan.spheres[i],state.plan));
    if(info)status(summary(info),!!info.issues.length);
    view.redraw();
  }
  async function inspect(explicit){
    if(closed||!state.plan||busy&&!explicit)return;
    if(!explicit&&(state.coordsPending||state.ballDirty&&state.selected<0)){
      status(state.selected<0?'点击「按坐标加球」放置新球。':'坐标尚未应用。可按坐标加球，也可更新选中球。');
      return;
    }
    const token=++revision;
    try{
      const p=gather();
      const result=await api('inspect',{plan:p});
      if(closed||token!==revision)return;
      if(!equal(state.plan,p)){
        saveUndo();state.plan=p;dirty=true;stamp();
        state.ballDirty=false;
        setBall(state,view);
      }
      showInfo(result.review);
    }catch(e){if(!closed&&token===revision)error(e.message);}
  }
  function choose(index,{seek=true,owner=null}={}){
    const b=state.plan.spheres[index];
    state.selected=b?index:-1;
    state.owner=b?b.target:(owner??state.owner);
    set('Owner',state.owner);
    loadPattern(state.plan.targets[state.owner]);
    if(seek)view.seek(b?b.center_mm:view.scene.targets[state.owner].center);
    setBall(state,view);
    visibility();view.redraw();
  }
  function showDraft(p,{owner=0,index=undefined,info=null,seek=true}={}){
    revision++;clearTimeout(checkTimer);confirmClose=0;
    state.plan=p;state.review=info;
    set('Name',p.name);
    loadSource(p);
    choose(index??p.spheres.findIndex(s=>s.target===owner),{owner,seek});
    showInfo(info);stamp();
  }
  function loaded(result,seek=true,previous=null){
    original=clone(result);
    $('Versions').open=false;
    dirty=false;
    if(previous)saveUndo(previous);
    else{undo=[];$('Undo').disabled=true;}
    showDraft(result.plan,{info:result.review,seek});
    tool('pick',view);tab('pattern');
    if(previous?.pending)status('已切换方案，点「撤销」可恢复未应用的单球输入。');
  }
  function selectVersion(){
    const k=history.findIndex(v=>v.id===state.plan.id&&v.revision===state.plan.revision);
    if(k>=0)$('History').selectedIndex=k;
    historyTitle();
  }
  async function catalog(){
    const list=await api('catalog');
    if(closed)return;
    history=[...list.items].reverse();
    $('History').replaceChildren(...history.map((row,i)=>new Option(
      row.name+'  v'+row.revision+(row.latest?' · 最新':'')+' · '+row.count+' 球',String(i))));
    if(!history.length)$('History').append(new Option('暂无已保存方案',''));
    $('Load').disabled=!history.length;
    selectVersion();
  }
  function edit(kind,i,p){
    if(busy||closed)return;
    try{
      absorb();
      if(kind==='pick'){choose(i);tab('ball');return;}
      const balls=state.plan.spheres;
      if(kind==='add'&&balls.length>=64)throw new Error('当前引擎最多支持 64 个球。');
      if(kind!=='add'&&!balls[i])throw new Error('请先选中一个球。');
      saveUndo();
      if(kind==='add'){
        i=balls.length;
        balls.push({uid:uid(),target:state.owner,center_mm:p,source:'manual',locked:true,
                    diameter_mm:null,beam_mm:null,weight:1});
      }else if(kind==='move'){
        Object.assign(balls[i],{center_mm:p,locked:true,source:'manual'});
      }else if(kind==='remove'){
        const owner=balls[i].target;
        balls.splice(i,1);
        i=balls.findIndex(b=>b.target===owner);
        state.owner=owner;
      }
      change();choose(i,{seek:kind!=='remove'});
      status(kind==='remove'?'球已删除，可撤销。':'位置已更新，正在检查边界和间距。');
    }catch(e){error(e.message);}
  }
  function exit(){
    if(busy&&state.plan)return;
    const pending=state.ballDirty||undo.some(row=>row.pending);
    if((dirty||pending)&&Date.now()-confirmClose>4000){
      revision++;clearTimeout(checkTimer);confirmClose=Date.now();
      if(state.ballDirty)tab('ball');
      error((pending?'有未应用的单球输入。':'有未保存的编辑。')+'再次点击关闭或按 Esc 放弃修改。');
      return;
    }
    dialog.close();
  }
  traceController=BeamEditor.connect({on,state,redraw:()=>view?.redraw(),
    beam:()=>{const p=clone(state.plan);source(p);return p.beam;},
    apply:path=>{
      set('Mode',path.mode);
      if(path.mode==='sweep')BeamEditor.load(path.arcs,path.angular_weights,path.tilts);
      if(path.mode==='arc'){set('Angles',path.count);set('Offset',path.offset_deg);}
      visibility();change();
    }});
  let compared=null;
  const compare=BeamEditor.comparison({on,apply:(path,title)=>run(()=>{
    if(!compared||!equal(compared,gather())||document.getElementById('openPlan').disabled)
      throw Error('当前草稿或工作台状态已改变，请重新筛选。');
    // Capture even a field typed just before screening, before the delayed
    // inspect has absorbed it. Undo must restore that exact pending draft.
    absorb();saveUndo();
    const p=clone(state.plan);
    p.beam=BeamPaths.apply(p.beam,path);
    traceController.stop();set('TraceAt',0);
    set('PathPreset','');$('UsePath').disabled=true;
    showDraft(p,{owner:state.owner,index:state.selected,seek:false});
    change();status(title+' 已写入草稿，可撤销或另存副本。');
  })});
  click('Optimize',async()=>{
    const p=gather(),index=state.selected;
    revision++;
    traceController.stop();
    const saved=Boolean(p.revision&&equal(p,original.plan));
    const result=await window.LatticeInfluence.open({request,plan:p,index,
      ref:saved?{case_id:ct.id,id:p.id,revision:p.revision,sha256:original.sha256}:null,
      save:async()=>{
        const res=await api('save',{plan:p});
        loaded(res,false);await catalog();tab('source');
        return res;
      }});
    if(closed||session!==active)return;
    if(result?.copy){
      loaded(result.copy,false);await catalog();tab('source');
      status('已另存候选。点击保存并应用可切换至此副本。');
    }else if(result?.sphere){
      const modified=clone(state.plan),i=result.index;
      if(modified.spheres[i]?.uid!==result.sphere.uid||modified.spheres[i].locked)throw new Error('当前球已改变。');
      modified.spheres[i]=result.sphere;
      saveUndo();showDraft(modified,{owner:result.sphere.target,index:i});
      change();tab('ball');status('已将几何候选写入草稿，可撤销。需重新计算剂量。');
    }else if(result?.refresh)await catalog();
  });
  click('Screen',async()=>{
    const plan=gather(),grid=current.scoring?.grid??current.dose_grid??{spacing_mm:'native'};
    const token=++revision;
    traceController.stop();
    status('正在本机比较射束路径…');
    const result=await api('screen',{plan,grid});
    if(closed||token!==revision||session!==active)return;
    compared=plan;
    compare(result.screen,view.scene.targets,state.owner);
    status('路径筛选完成，当前草稿未改动。');
  });
  on($('Compare'),'close',()=>{if(!$('Compare').open)compared=null;});
  on(dialog,'cancel',ev=>{ev.preventDefault();exit();});
  on(document,'keydown',ev=>{
    if(ev.key==='Escape'&&!ev.repeat&&dialog.open&&!$('Compare').open&&!document.getElementById('influenceDialog').open){ev.preventDefault();exit();}
  });
  on($('Close'),'click',exit);
  on(dialog,'close',()=>{
    if($('Compare').open)$('Compare').close();
    traceController?.stop();traceController=null;
    closed=true;clearTimeout(checkTimer);cancel.abort();
    editLock.disconnect();
    for(const el of editControls)el.inert=false;
    session.editor=null;
    board.append(views);
    if(view){tool('pick',view);view.redraw();}
    for(const el of shellLocks)el.inert=false;
    $('Work').inert=false;$('History').replaceChildren();$('Owner').replaceChildren();
    set('Text','');set('File','');
    // The inline editor temporarily replaces the panel. Wait for the shared
    // canvases to return before restoring the launcher's viewport and focus.
    requestAnimationFrame(()=>{
      if(dialog.open||document.querySelector('dialog[open]')||active!==session)return;
      const trigger=[opener,document.getElementById('openPlan'),
        document.querySelector('#flowNav [aria-current="step"]')].find(el=>
        el instanceof HTMLElement&&el!==document.body&&el.getClientRects().length&&
        !el.matches(':disabled')&&!el.closest('[inert]'));
      if(!trigger)return;
      if(matchMedia('(max-width:1000px), (max-height:539px)').matches)window.scrollTo(startScroll);
      trigger.focus({preventScroll:true});
      trigger.scrollIntoView({block:'nearest',inline:'nearest',behavior:'instant'});
    });
  });
  on($('SweepBox'),'click',ev=>{
    const button=ev.target.closest('button');
    if(!button)return;
    if(BeamEditor.modify(button)){traceController.sync();change();}
  });
  on($('Work'),'input',ev=>{
    const node=ev.target;
    if(views.contains(node))return;
    if(node.closest('#lpTrace')||['lpPathPreset','lpPathVisible','lpEditArc'].includes(node.id))return;
    if(node.closest('#lpArcs'))BeamEditor.edit(node);
    if(!state.plan||!(node instanceof HTMLInputElement||node instanceof HTMLSelectElement||node instanceof HTMLTextAreaElement))return;
    if(['lpOwner','lpBall','lpHistory','lpFile','lpText','lpFormat','lpZoom','lpSkin','lpSurface','lpShells','lpLabels','lpSmooth'].includes(node.id))return;
    if(node.closest('[data-lp="ball"]')){
      state.ballDirty=true;
      if(node.id==='lpXYZ')state.coordsPending=true;
      show('DiscardBall',true);
      if(['lpXYZ','lpOneD','lpOneB'].includes(node.id))$('Locked').checked=true;
    }
    visibility();change();
  });
  on($('Work'),'change',ev=>{
    if(ev.target.id!=='lpOwner'&&ev.target.id!=='lpBall')visibility();
  });
  on($('Owner'),'change',()=>{
    try{
      const owner=Number(val('Owner'));
      absorb();choose(state.plan.spheres.findIndex(b=>b.target===owner),{owner});
      view.fit(owner);inspect(false);
    }catch(e){set('Owner',state.owner);error(e.message);}
  });
  on($('Ball'),'change',()=>{
    const index=Number(val('Ball'));
    try{absorb();choose(index);inspect(false);}
    catch(e){$('Ball').selectedIndex=state.selected;error(e.message);}
  });
  for(const b of $('Tools').querySelectorAll('button'))
    on(b,'click',()=>tool(b.dataset.tool,view));
  for(const b of $('Tabs').querySelectorAll('button'))
    on(b,'click',()=>{tab(b.dataset.tab);visibility();});
  click('Check',async()=>{status('正在核对所有靶区…');await inspect(true);});
  click('Undo',()=>{
    const old=undo.pop();if(!old)return;
    original=old.original;
    dirty=!!old.pending||!equal(old.plan,original.plan);
    $('Undo').disabled=!undo.length;
    showDraft(old.plan,{owner:old.owner,index:old.selected,info:dirty?null:original.review});
    selectVersion();
    if(old.pending){
      for(const [key,value] of Object.entries(old.pending.values))set(key,value);
      $('Locked').checked=old.pending.locked;
      state.ballDirty=true;state.coordsPending=old.pending.coords;
      show('DiscardBall',true);tab('ball');
      status('已恢复未应用的单球输入，请核对后加球或更新选中球。');
    }else if(dirty)change();
  });
  on($('History'),'change',historyTitle);
  click('New',async()=>{
    const previous=switching();
    const fresh=await api('new');
    saveUndo(previous);
    fresh.plan.name='新方案 '+(new Set(history.map(o=>o.id)).size+1);
    original=clone(fresh);
    dirty=true;showDraft(fresh.plan,{info:fresh.review});tab('pattern');
    if(previous.pending)status('已新建方案，点「撤销」可恢复未应用的单球输入。');
    // A new plan can be named immediately, before changing any parameters.
    $('Versions').open=true;
  });
  click('Load',async()=>{
    const row=history[Number(val('History'))];if(!row)return;
    const previous=dirty||undo.length?switching():null;
    const res=await api('load',{id:row.id,revision:row.revision});
    loaded(res,true,previous);
  });
  click('Copy',async()=>{
    const p=gather();
    const name=p.name===original.plan.name?(p.name.slice(0,74)+' 副本'):p.name;
    const copy=await api('copy',{plan:p,name});
    loaded(copy);await catalog();
    status('副本已保存为 '+copy.plan.name+' · v1。点击保存并应用切换到此方案。');
  });
  function checkApply(){
    if(beforeApply?.()===false)throw Error('病例或任务状态已改变，请核对后重试。');
  }
  click('Save',async()=>{
    revision++;
    checkApply();
    const p=gather(),unchanged=p.revision&&equal(p,original.plan);
    status('正在校验并保存…');
    const result=unchanged?
      await api('load',{id:p.id,revision:p.revision}):await api('save',{plan:p});
    if(!result.review.valid){showInfo(result.review);return;}
    original=clone(result);state.plan=result.plan;
    try{
      checkApply();
      apply(result.plan,result.sha256);
    }catch(e){
      // The server may already have committed the revision. Keep it as the
      // baseline so retrying applies exactly that version without writing again.
      dirty=false;confirmClose=0;state.ballDirty=state.coordsPending=false;
      show('DiscardBall',false);stamp();
      let note=result.plan.name+' · v'+result.plan.revision+' 已保存，未应用。'+(e?.message||'');
      if(!unchanged){
        try{await catalog();}
        catch{note+='请重新打开方案列表。';}
      }
      error(note);return;
    }
    dirty=false;dialog.close();
  });
  click('Generate',async()=>{
    const p=gather(),owner=state.owner;
    status('正在按原始轮廓和全局间距布球…');
    const res=await api('generate',{plan:p,owner});
    saveUndo();dirty=true;
    showDraft(res.plan,{info:res.review,owner});view.fit(owner);
  });
  on($('File'),'change',async()=>{
    const file=$('File').files[0];
    if(!file)return;
    try{
      if(file.size>1e6)throw new Error('球心表不能超过 1 MB。');
      const text=await file.text();
      if(!closed&&$('File').files[0]===file){
        set('Text',text);
        if(/\.fcsv$/i.test(file.name))set('Format','fcsv');
      }
    }catch(e){error(e.message);}
  });
  click('Import',async()=>{
    const p=gather(),owner=state.owner;
    const res=await api('import',{plan:p,owner,system:val('Format'),text:val('Text')});
    saveUndo();dirty=true;
    showDraft(res.plan,{owner,info:res.review,index:p.spheres.length});
    set('Text','');set('File','');
  });
  click('DiscardBall',async()=>{
    setBall(state,view);
    await inspect(true);
  });
  click('FromCursor',()=>{
    show('DiscardBall',true);
    set('XYZ',view.cross.join(' '));$('Locked').checked=true;
    state.coordsPending=state.ballDirty=true;change();
  });
  click('Add',()=>{
    const p=gather({ball:false});
    if(p.spheres.length>=64)throw new Error('当前引擎最多支持 64 个球。');
    const b={uid:uid(),target:state.owner,source:'manual'};
    writeBall(b);b.locked=true;
    p.spheres.push(b);saveUndo();state.plan=p;change();choose(p.spheres.length-1);
  });
  click('Update',async()=>{
    state.ballDirty=true;absorb({update:true});choose(state.selected);await inspect(true);
  });
  on($('Remove'),'click',()=>edit('remove',state.selected));
  set('Text','');set('File','');set('Format','fcsv');
  $('Undo').disabled=true;
  for(const id of ['Versions','ImportBox','Research'])$(id).open=false;
  stamp();status('正在读取原始 CT、靶区和历史方案…');
  $('Work').prepend(views);
  for(const el of shellLocks)el.inert=true;
  for(const el of [launcher,launcher.closest('fieldset')])
    if(el)editLock.observe(el,{attributes:true,attributeFilter:['disabled']});
  syncEditLock();
  dialog.show();
  await run(async()=>{
    const [shared,result]=await Promise.all([
      session.ready,current.plan?api('load',{id:current.plan.id,revision:current.plan.revision}):api('new')]);
    if(closed||session!==active)return;
    if(!shared)throw session.failure||new Error('影像读取失败。');
    view=shared;
    session.editor={state,edit};
    if(!current.plan&&['6mv','6fff','mono'].includes(current.spectrum))result.plan.beam.preset=current.spectrum;
    $('Owner').replaceChildren(...view.scene.targets.map((r,i)=>new Option(r.name,String(i))));
    loaded(result,false);
    await catalog();
    if(closed)return;
    if(initialTab==='versions'||(!current.plan&&history.length))$('Versions').open=true;
    if(['pattern','source','ball','shell'].includes(initialTab)){
      tab(initialTab);visibility();
    }
    if($('Versions').open&&history.length)
      status('已有 '+history.length+' 个保存版本，可从「切换方案」选择后点「载入」。');
  });
  if(initialTab==='versions'&&!closed&&dialog.open&&$('Versions').open){
    // The narrow layout puts the selector below all four canvases.
    $(history.length?'History':'New').focus({preventScroll:true});
    $('Versions').scrollIntoView({block:'nearest',inline:'nearest',behavior:'instant'});
  }
};
})();
