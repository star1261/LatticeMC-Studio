'use strict';

// Navigation delegates to the existing board and editors. There is one set of
// ROI controls and one CT buffer, including when the editor is active.
window.mountTPS = function({$,text,visible,make,openPlanEditor,longConfig,geometryOf}) {
  const menus=$('tpsMenus'), dock=$('tpsDock'), tree=$('caseTree');
  const compact=matchMedia('(max-width:1000px), (max-height:539px)');
  let current={}, treeKey, lastJob, roiKey;
  const click=id=>$(id).click();
  const available=id=>!$(id).matches(':disabled')&&!$(id).closest('[inert]');
  const workspace=$('workspace'), grid=dock.parentElement;
  function syncGrip() {
    const reviewing=workspace.classList.contains('rt-mode');
    const grip=$('configGrip'), panel=reviewing?'医院计划面板':'设置面板';
    grip.setAttribute('aria-controls',reviewing?'rtPanel':'config');
    grip.setAttribute('aria-label',panel+'宽度');
    grip.title='拖动调整'+panel+'，双击还原';
    $('gridShortcut').title=reviewing?'设置模拟剂量网格，医院剂量保持只读':'设置模拟剂量网格';
  }
  new MutationObserver(syncGrip).observe(workspace,{attributes:true,attributeFilter:['class']});

  // Keep panel sizes local to this window. A narrow window switches to a
  // stacked layout. Resizing only changes CSS widths, never the CT grid.
  const edges=[
    {node:$('caseGrip'),name:'--dock',min:196,max:440,sign:1},
    {node:$('configGrip'),name:'--parameters',min:298,max:560,sign:-1}
  ];
  const expanded=()=>workspace.classList.contains('expanded');
  function sizePanels() {
    if(compact.matches||expanded()||!grid.clientWidth)return;
    const style=getComputedStyle(grid);
    const widths=style.gridTemplateColumns.split(' ').map(parseFloat);
    if(widths.length!==3 || !widths.every(Number.isFinite))return;
    const total=grid.clientWidth-2*parseFloat(style.columnGap);
    const room=total-Math.min(570,Math.floor(total*.455));
    const sizes=[widths[0],widths[2]];
    for(let i=0;i<2;i++){
      const item=edges[i];
      const safe=Math.min(item.max,Math.floor(room-edges[1-i].min));
      sizes[i]=Math.max(item.min,Math.min(safe,item.desired??sizes[i]));
    }
    // Prefer the image area if a customized layout no longer fits.
    let extra=sizes[0]+sizes[1]-room;
    for(const i of [1,0]) {
      if(extra<=0)break;
      const take=Math.min(extra,sizes[i]-edges[i].min);
      sizes[i]-=take;extra-=take;
    }
    for(let i=0;i<2;i++){
      const edge=edges[i], width=Math.round(sizes[i]);
      edge.width=width;
      edge.limit=Math.max(width,Math.min(edge.max,Math.floor(room-sizes[1-i])));
      edge.node.setAttribute('aria-valuemin',edge.min);
      edge.node.setAttribute('aria-valuemax',edge.limit);
      edge.node.setAttribute('aria-valuenow',width);
      edge.node.setAttribute('aria-valuetext',width+' 像素');
      if(edge.desired!==undefined||Math.abs(widths[i*2]-width)>1)
        grid.style.setProperty(edge.name,width+'px');
    }
  }
  function clearWidth(edge) {
    delete edge.desired;
    grid.style.removeProperty(edge.name);
  }
  function resizePanel(edge,width) {
    if(!Number.isFinite(width)||compact.matches||expanded())return;
    edge.desired=Math.max(edge.min,Math.min(edge.limit??edge.max,Math.round(width)));
    sizePanels();
  }
  for(const edge of edges) {
    const bar=edge.node;
    let start=null;
    bar.onpointerdown=e=>{
      if(e.button!==0||!e.isPrimary)return;
      sizePanels();
      start={x:e.clientX,width:edge.width,id:e.pointerId};
      bar.setPointerCapture(e.pointerId);
      grid.classList.add('desk-dragging');
    };
    bar.onpointermove=e=>{
      if(start?.id!==e.pointerId)return;
      resizePanel(edge,start.width+edge.sign*(e.clientX-start.x));
    };
    bar.onlostpointercapture=()=>{start=null;grid.classList.remove('desk-dragging');};
    bar.ondblclick=()=>{clearWidth(edge);sizePanels();};
    bar.onkeydown=e=>{
      if(e.isComposing||e.altKey||e.metaKey||e.ctrlKey)return;
      if(!['ArrowLeft','ArrowRight','Home','End','Enter'].includes(e.key))return;
      e.preventDefault();
      if(e.key==='Enter'){clearWidth(edge);sizePanels();return;}
      sizePanels();
      const move=e.key==='ArrowLeft'?-1:1;
      resizePanel(edge,e.key==='Home'?edge.min:e.key==='End'?edge.limit:
        edge.width+move*edge.sign*(e.shiftKey?32:8));
    };
  }
  $('deskReset').onclick=()=>{
    edges.forEach(clearWidth);
    const views=$('lpGrid');
    views.classList.remove('single');
    for(const pane of views.querySelectorAll('.lp-tile.enlarged'))pane.classList.remove('enlarged');
    if(expanded())click('navHome');
    sizePanels();
  };
  let pending=0;
  const syncSize=()=>{
    if(pending)return;
    pending=requestAnimationFrame(()=>{
      pending=0;
      for(const edge of edges)grid.style.removeProperty(edge.name);
      sizePanels();
    });
  };
  window.addEventListener('resize',syncSize);
  new MutationObserver(syncSize).observe(workspace,{attributes:true,attributeFilter:['class']});
  syncSize();

  function expandTree(show) {
    $('treeToggle').setAttribute('aria-controls',compact.matches?'treeContent':'treeCases');
    $('treeContent').hidden=compact.matches&&!show;
    $('treeCases').hidden=!compact.matches&&!show;
    $('treeToggle').setAttribute('aria-expanded',String(show));
    dock.classList.toggle('closed',!show);
  }
  function layout() {expandTree(!compact.matches);}
  compact.addEventListener('change',layout);
  layout();
  $('treeToggle').onclick=()=>expandTree(dock.classList.contains('closed'));
  $('flowImport').onclick=()=>{if(available('addCase'))click('addCase');};
  $('flowHistory').onclick=()=>click('history');
  $('tpsBeam').onclick=()=>openPlanEditor('source',$('tpsBeam'));
  let roiKind='';
  const kinds=[...$('roiKinds').querySelectorAll('button')];
  for(const btn of kinds)btn.onclick=()=>{
    roiKind=btn.dataset.roi;
    filters();
    $('lpRoiList').scrollTop=0;
  };
  function filters() {
    const rows=[...$('lpRoiList').children];
    const query=$('roiSearch').value.trim().toLowerCase();
    let targets=0, checked=0, shown=0, editable=0;
    for(const row of rows) {
      const box=row.querySelector('input');
      row.hidden=!!(roiKind&&row.dataset.kind!==roiKind)||
        !(row.textContent+' '+row.dataset.kind).toLowerCase().includes(query);
      targets+=Number(row.dataset.kind==='靶区');
      checked+=Number(box.checked&&!box.disabled);
      shown+=Number(!row.hidden);
      editable+=Number(!row.hidden&&!box.disabled);
    }
    for(const btn of kinds){
      btn.setAttribute('aria-pressed',String(btn.dataset.roi===roiKind));
      btn.disabled=!rows.length;
    }
    text('roiCount',rows.length?targets+' 靶区 · '+(rows.length-targets)+' 器官':'');
    text('roiVisible',rows.length?checked+' / '+rows.length+' 可见':'');
    text('roiEmpty',rows.length?'未找到匹配的 ROI':!current.ct?'未载入结构集':
      current.ct.read_only?'仅 CT 浏览，无结构集':'无可显示轮廓');
    visible('roiEmpty',shown===0);
    $('roiSearch').disabled=!rows.length;
    $('roiShow').disabled=$('roiHide').disabled=!editable;
  }
  function setVisible(on) {
    for(const box of $('lpRoiList').querySelectorAll(':scope > div:not([hidden]) > input:enabled')) {
      if(box.checked!==on) {
        box.checked=on;
        box.dispatchEvent(new Event('change'));
      }
    }
    filters();
  }
  $('roiSearch').oninput=filters;
  $('roiShow').onclick=()=>setVisible(true);
  $('roiHide').onclick=()=>setVisible(false);
  $('lpRoiList').addEventListener('change',filters,true);
  $('lpRoiList').addEventListener('click',event=>{
    const name=event.target.closest('button');
    if(!name)return;
    for(const node of $('lpRoiList').querySelectorAll('button'))
      node.classList.toggle('located',node===name);
  });
  new MutationObserver(filters).observe($('lpRoiList'),{childList:true});

  function switchCase(id) {
    if(!available('caseSelect')||!current.state?.cases?.some(e=>e.id===id))return;
    if(id!==current.ct?.id){
      $('caseSelect').value=id;
      $('caseSelect').dispatchEvent(new Event('change',{bubbles:true}));
    }
    if(compact.matches)expandTree(false);
  }
  const icon=id=>{
    const node=document.createElementNS('http://www.w3.org/2000/svg','svg');
    node.classList.add('ico');
    node.setAttribute('aria-hidden','true');
    const ref=document.createElementNS(node.namespaceURI,'use');
    ref.setAttribute('href','#i-'+id);
    node.append(ref);
    return node;
  };
  function renderTree() {
    const {ct,draft,state}=current;
    const cases=state?.cases||[];
    const q=$('treeFilter').value.trim().toLowerCase();
    // Distinguish unsaved edits from the applied simulation draft. A case
    // imported without points may now have a full plan open in the editor.
    const editing=$('planDialog').open;
    const editorCount=editing&&!$('lpWork').inert?$('lpBall').length:null;
    const key=JSON.stringify([ct?.id,ct?.digest,draft?.plan?.name,draft?.plan?.revision,draft?.points?.length,q,editing,editorCount,
      cases.map(c=>[c.id,c.title,c.digest,c.hospital])]);
    const disabled=$('fields').disabled;
    text('treeCount',cases.length);
    if(key!==treeKey) {
      treeKey=key;
      const fragment=document.createDocumentFragment();
      let selected;
      for(const c of cases){
        if(!(c.title+' '+c.id).toLowerCase().includes(q))continue;
        const active=c.id===ct?.id;
        const row=make('button',undefined,'tree-row');
        row.type='button';
        row.dataset.case=c.id;
        row.setAttribute('aria-current',active?'true':'false');
        row.title=c.title;
        const title=c.title.replace(/ · (?:待布球|\d+ 球|CT 只读)$/,'');
        row.append(icon('patient'),make('span',title||c.title),make('small',c.read_only?'仅 CT':'CT + 结构'));
        row.onclick=()=>switchCase(c.id);
        fragment.append(row);
        if(!active)continue;
        selected=row;
        const branch=make('div',undefined,'tree-series'),g=geometryOf(c);
        const add=(name,label)=>{
          const entry=make('div');
          entry.title=label;
          if(name==='focus'){
            entry.dataset.kind='hospital';
            if(c.hospital?.skipped)entry.dataset.unverified='true';
          }
          entry.append(icon(name),make('span',label));
          branch.append(entry);
        };
        const shape=Array.isArray(c.ct)&&c.ct.length===3?c.ct:g.native?g.shape:null;
        if(shape)add('slices','CT · '+shape.join(' × '));
        if(!g.native)add('grid','旧版计分 · '+g.shape.join(' × '));
        if(!c.read_only){
          add('layers','RTSTRUCT · 结构集');
          if(c.hospital)add('focus','计划 '+c.hospital.plans+' · 剂量 '+c.hospital.doses+(c.hospital.skipped?' · 待核对':''));
          add('cluster',editing?'编辑中'+(editorCount===null?'':' · '+editorCount+' 球'):
            draft?.plan?draft.plan.name+' · v'+draft.plan.revision:
            draft?.points?.length?'晶格 · '+draft.points.length+' 球':'待布球');
        }
        fragment.append(branch);
      }
      if(!fragment.childElementCount)fragment.append(make('p',cases.length?'未找到匹配病例。':'暂无本机病例','tps-empty'));
      tree.replaceChildren(fragment);
      if(selected)tree.scrollTop=Math.max(0,selected.offsetTop-4);
    }
    for(const row of tree.querySelectorAll('button'))row.disabled=disabled;
  }
  $('treeFilter').oninput=renderTree;
  const editingState=new MutationObserver(()=>{if(current.state)renderTree();});
  editingState.observe($('planDialog'),{attributes:true,attributeFilter:['open']});
  editingState.observe($('lpWork'),{attributes:true,attributeFilter:['inert']});
  editingState.observe($('lpBall'),{childList:true});

  // Only auxiliary actions live in the tools popup. There is no run command.
  const tools=$('flowTools'), list=$('toolList');
  function closeMenu(restore=false) {
    if(list.hidden)return;
    list.hidden=true;
    tools.setAttribute('aria-expanded','false');
    if(restore)tools.focus();
  }
  function openMenu(){
    list.hidden=false;
    tools.setAttribute('aria-expanded','true');
    const {left,bottom}=tools.getBoundingClientRect();
    list.style.top=bottom+'px';
    list.style.left=Math.max(5,Math.min(left,innerWidth-list.offsetWidth-8))+'px';
  }
  tools.onclick=()=>list.hidden?openMenu():closeMenu();
  $('flowWater').onclick=()=>window.WaterLab.open(current.ct?.hospital?.plans?current.ct.id:null);
  list.addEventListener('click',e=>{
    const btn=e.target.closest('button');
    if(!btn||btn.disabled)return;
    closeMenu(true);
    if(btn.dataset.command && available(btn.dataset.command))click(btn.dataset.command);
  },true);
  menus.addEventListener('keydown',e=>{
    if(e.isComposing||!['ArrowUp','ArrowDown'].includes(e.key))return;
    e.preventDefault();
    if(list.hidden)openMenu();
    const choices=[...list.querySelectorAll('button:enabled')];
    const first=e.key==='ArrowDown', i=choices.indexOf(document.activeElement);
    choices[i<0?(first?0:choices.length-1):(i+(first?1:-1)+choices.length)%choices.length]?.focus();
  });
  document.addEventListener('keydown',e=>{
    if(!list.hidden&&e.key==='Escape'){e.preventDefault();closeMenu(true);}
  },true);
  for(const name of ['pointerdown','focusin'])document.addEventListener(name,e=>{
    if(!menus.contains(e.target))closeMenu();
  },true);
  window.addEventListener('resize',()=>closeMenu());
  window.addEventListener('scroll',()=>closeMenu(),{passive:true});

  function duration(s) {
    if(!Number.isFinite(s)||s<0)return '—';
    const t=Math.ceil(s),h=Math.floor(t/3600),m=Math.floor(t%3600/60);
    return [h,m,t%60].map(i=>String(i).padStart(2,'0')).join(':');
  }
  function metrics({online,state,active,saved}) {
    const gpu=online&&state?.gpu,live=active?.live;
    $('deviceMeter').dataset.ok=gpu?'true':'false';
    const device=Number.isInteger(gpu?.index)&&gpu.index>=0?'GPU '+gpu.index:'GPU';
    $('deviceMeter').title=gpu?device+' · '+gpu.name+' · 整卡读数，包含其他应用':'未收到显卡读数';
    text('gpuLoad',!online?'离线':gpu?(Number.isFinite(gpu.utilization_pct)?gpu.utilization_pct+'%':'已连接'):'—');
    const memory=Number.isFinite(gpu?.used_mib)&&Number.isFinite(gpu?.total_mib)&&gpu.total_mib>0;
    text('gpuMemory',memory?(gpu.used_mib/1024).toFixed(2)+' / '+(gpu.total_mib/1024).toFixed(2)+' GiB':'—');
    for(const [key,value] of [['loadGraph',gpu?.utilization_pct],
        ['memGraph',memory?100*gpu.used_mib/gpu.total_mib:null]]){
      const bar=$(key);
      bar.hidden=!Number.isFinite(value);
      if(!bar.hidden)bar.style.setProperty('--fill',Math.max(0,Math.min(100,value))+'%');
    }
    $('gpuMemory').parentElement.title='整卡显存占用，包含其他应用';
    const rate=live?.photons_per_s;
    text('tpsSpeed',online&&rate>0?(rate>=1e4?(rate/1e4).toFixed(2)+' 万':Math.round(rate))+' 光子/s':'—');
    $('tpsSpeed').title=active?.config?.engine==='pair'?'最近完成的计算段，按每端光子数折算':'最近完成的计算段，包含核验与保存时间';
    const batch=state?.experiment;
    const batchPct=batch?.total>0?100*batch.done/batch.total:0;
    const pct=state?.influence?state.influence.progress:state?.linac?state.linac.progress:
      active?(longConfig(active.config)?100*(live?.packets||0)/active.config.packets:Number(active.progress)):batchPct;
    const percent=Math.max(0,Math.min(100,Number.isFinite(pct)?pct:0));
    const paused=!active&&!state?.influence&&!state?.linac&&!state?.experiment&&saved?.paused;
    $('tpsProgress').value=online?(paused?saved.progress?.percent||0:percent):0;
    const phase=({paused:'已暂停',cancelled:'已取消',error:'未完成'})[paused?.state];
    const batchLabel=batch?'批量 '+batch.done+'/'+batch.total:'';
    $('tpsProgress').title=paused?saved.progress?.detail||phase:batchLabel;
    const value=window.LatticeSession.progressText(percent);
    text('tpsPercent',!online?'—':state?.influence?'优化 '+value:state?.linac?'水箱 '+value:
      paused?phase:!active?batchLabel||'空闲':percent>=100?'汇总中':value);
    text('tpsRemaining',online&&active&&percent<100?duration(live?.eta_s):'—');
  }
  function expandLive(expand) {
    $('job').classList.toggle('details-open',expand);
    $('tpsLiveToggle').setAttribute('aria-expanded',String(expand));
    text('tpsLiveToggle',expand?'收起详情':'详细进度');
  }
  $('tpsLiveToggle').onclick=()=>expandLive(!$('job').classList.contains('details-open'));
  function livePanel(job) {
    if(job.id!==lastJob){expandLive(false);lastJob=job.id;}
    visible('tpsLiveToggle',!$('live').hidden);
  }
  function update(data) {
    current=data;
    const {ct,state}=data, identity=ct?JSON.stringify([ct.id,ct.digest]):null;
    if(roiKey!==identity){
      roiKey=identity;roiKind='';
      $('roiSearch').value='';$('treeFilter').value='';
    }
    renderTree();
    filters();
    $('flowImport').disabled=!available('addCase');
    $('tpsBeam').disabled=$('openPlan').disabled;
    $('flowWater').disabled=!data.online;
    syncGrip();
    metrics(data);
  }
  return {update,livePanel};
};
