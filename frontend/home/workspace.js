'use strict';

// UI adapters only. The workbench retains ownership of the draft and task lifecycle.
window.mountWorkspace = function ({$, text, click, bind, visible, make, openDialog, getCases}) {
  let currentId, native, previousList, wasBusy;
  const matches = (value, input) => input.value.trim().toLowerCase().split(/\s+/)
    .every(token => value.toLowerCase().includes(token));
  const focus = el => {
    el.scrollIntoView({block:'nearest'});
    el.focus({preventScroll:true});
  };
  function setExpanded(on) {
    $('workspace').classList.toggle('expanded',on);
    const button=$('focusModel');
    button.setAttribute('aria-pressed',String(on));
    button.title=on?'退出展开 (Esc)':'展开预览';
    button.setAttribute('aria-label',button.title);
    $('ctExpand').title=on?'退出展开 (Esc)':'展开四视图';
    $('ctExpand').setAttribute('aria-label',$('ctExpand').title);
    $('ctExpand').setAttribute('aria-pressed',String(on));
    if (on) $(currentId?'ctBoard':'model').scrollIntoView({block:'nearest'});
  }
  click('ctExpand',()=>setExpanded(!$('workspace').classList.contains('expanded')));
  click('focusModel',()=>setExpanded(!$('workspace').classList.contains('expanded')));
  click('navHome',()=>{
    setExpanded(false);
    $('parameterScroll').scrollTop=0;
    window.scrollTo(0,0);
  });

  // Only resolve current entries on selection. A background import may change the catalog.
  function listCases() {
    const entries=getCases();
    const key=JSON.stringify([currentId, $('caseFilter').value, $('fields').disabled,
      entries.map(({id,title})=>[id,title])]);
    if(key===previousList)return;
    previousList=key;
    const list=$('caseList');
    list.replaceChildren();
    for (const item of entries) {
      if(!matches(item.title+' '+item.id,$('caseFilter')))continue;
      const row=make('button');
      row.type='button';
      row.disabled=$('fields').disabled;
      row.append(make('span',item.title),make('small',currentId===item.id?'当前病例':'载入'));
      row.addEventListener('click',()=>{
        if ($('fields').disabled || !getCases().some(c=>c.id===item.id))return;
        $('caseDialog').close();
        if (currentId!==item.id) {
          $('caseSelect').value=item.id;
          $('caseSelect').dispatchEvent(new Event('change'));
          $('parameterScroll').scrollTop=0;
        }
        setExpanded(false);
      });
      list.append(row);
    }
    text('caseHint',!entries.length?'尚未导入 CT。导入后即可打开三视图、布球和设置剂量网格。':
      !list.childElementCount?'没有匹配的病例，请换个关键词。':$('fields').disabled?
      '工作台忙碌，暂时无法切换病例。':'选择病例后请核对当前方案和计算参数。');
  }
  click('navCases',()=>{
    $('caseFilter').value='';
    listCases();
    openDialog('caseDialog');
  });
  bind('caseFilter','input',listCases);
  click('importLocal',()=>{
    if ($('addCase').matches(':disabled'))return;
    $('caseDialog').close();
    $('addCase').click();
  });
  click('navPlan',()=>{
    if(native) $('openPlan').click();
    else if(!currentId) $('edit').click();
    else $('navCases').click();
  });
  function jumpTo(id) {
    const control=$(id);
    const anchor=control.closest('#studySettings,#doseOptions,.info-box') || control;
    anchor.scrollIntoView({block:'start'});
    if(control.matches('input,select'))control.focus({preventScroll:true});
  }
  function openGrid() {
    $('advanced').click();
    if($('optionsDialog').open)jumpTo(native?'dosePitch':'fixedGrid');
  }
  click('navDose',openGrid);
  click('gridShortcut',openGrid);
  click('packetShortcut',()=>{
    if($('fields').disabled)return;
    document.querySelector('#flowNav [data-stage="compute"]').click();
    setExpanded(false);
    $('packets').closest('.form-group').scrollIntoView({block:'nearest'});
    $('packets').focus({preventScroll:true});
  });
  for(const button of document.querySelectorAll('[data-jump]')){
    button.addEventListener('click',()=>jumpTo(button.dataset.jump));
  }
  function updateJumps() {
    const enabled=!$('doseOptions').hidden;
    $('fixedGrid').hidden=enabled;
    for(const button of document.querySelectorAll('[data-jump]')){
      const key=button.dataset.jump;
      button.hidden=(key==='dosePitch'&&!enabled)||
        (key==='studyStorage'&&(!enabled||$('studySettings').hidden));
    }
  }

  function filterHistory() {
    const rows=$('records').querySelectorAll('article');
    let count=0;
    for(const row of rows) {
      row.hidden=Boolean($('jobState').value && $('jobState').value!==row.dataset.state)||
        !matches(row.dataset.key+' '+row.textContent,$('jobFilter'));
      if(!row.hidden)count++;
    }
    visible('filteredCount',rows.length>0 && count<rows.length);
    text('filteredCount',count?'显示 '+count+' / '+rows.length+' 条记录':'没有匹配的记录。');
  }
  bind('jobFilter','input',filterHistory);
  bind('jobState','change',filterHistory);

  // Keep this a navigation palette. Never dispatch a run, resume, stop or import request here.
  const options=[
    ['navCases','病例与导入','影像 DICOM RTSTRUCT RTST RTPLAN RTDOSE 文件夹 CT 选择 ROI 靶区 器官'],
    ['navPlan','布球与射束','晶格 球心 编辑 坐标 方案 单球 球壳 统计 自动布球 导入球心 晶格优化'],
    ['flowPlans','切换方案与版本','载入方案 切换方案 历史版本 草稿 计划'],
    ['navDose','剂量网格','计分 范围 分辨率 体素 保存'],
    ['advanced','更多参数','种子 随机 线程 保存 输出 数据'],
    ['history','运行记录','历史 进度 报告 暂停 续算 导出'],
    ['experiments','批量实验','任务 队列 批次'],
    ['evaluate','剂量评价','三维剂量 等剂量面 剖面 DVH 晶格 峰谷 PVDR 误差'],
    ['review','剂量对比','分析 DVH 区域 重算'],
    ['env','计算环境','GPU CPU 状态 检查'],
    ['flowWater','加速器水箱','直线加速器 机头 模型核验 实测 标定'],
    ['tpsBeam','射束设置','布球 能谱 射束方向 旋转路径 路径筛选 弧线'],
    ['rtOpen','医院计划','RTPLAN RTDOSE 控制点 回放'],
    ['help','使用说明','帮助 快捷键']
  ];
  function launch(id) {
    const target=$(id);
    if(target.matches(':disabled')){searchTools();return;}
    $('launchDialog').close();
    target.click();
  }
  function searchTools() {
    const list=$('launchList');
    list.replaceChildren();
    for (const [id, title, tags] of options) {
      if(id==='rtOpen'&&$('rtOpen').hidden||id==='flowPlans'&&$('planTools').hidden)continue;
      if(!matches(title+' '+tags,$('launchInput')))continue;
      const row=make('button');
      row.type='button';
      row.disabled=$(id).matches(':disabled');
      const icon=$(id).querySelector('svg')||$('gridShortcut').querySelector('svg');
      if(icon)row.append(icon.cloneNode(true));
      row.append(make('span',id==='navPlan'?$('planEntry').textContent:title));
      const newTab=$(id).target==='_blank';
      row.append(make('small',row.disabled?'暂不可用':newTab?'新标签页':'打开'));
      row.addEventListener('click',()=>launch(id));
      list.append(row);
    }
    if (!list.childElementCount)list.append(make('p','未找到功能，请换个关键词。','picker-hint'));
    else list.querySelector('button:enabled')?.classList.add('suggested');
  }
  click('findTool',()=>{
    $('launchInput').value='';
    searchTools();
    openDialog('launchDialog');
  });
  bind('launchInput','input',searchTools);
  bind('launchDialog','keydown',e=>{
    if(e.isComposing)return;
    const rows=[...$('launchList').querySelectorAll('button:enabled')];
    if(e.key==='Enter' && e.target===$('launchInput')){
      e.preventDefault();
      rows[0]?.click();
    }
    if(['ArrowDown','ArrowUp'].includes(e.key)&&rows.length){
      e.preventDefault();
      const i=rows.indexOf(document.activeElement),step=e.key==='ArrowDown'?1:-1;
      const next=i===-1&&step===-1?rows.length-1:i+step;
      focus(rows[next]||$('launchInput'));
    }
  });
  document.addEventListener('keydown',e=>{
    if(e.isComposing||e.repeat||$('workspace').hidden||document.querySelector('dialog[open]'))return;
    if((e.ctrlKey||e.metaKey)&&!e.altKey&&e.key.toLowerCase()==='k'){
      e.preventDefault();
      $('findTool').click();
    } else if(e.key==='Escape'&&!e.defaultPrevented)setExpanded(false);
  });

  function update({ct, isNative, draft, historyCount, busy}) {
    currentId=ct?.id;
    native=isNative;
    const kind=draft?.phantom==='layers'?'分层模型':'均匀水箱';
    const title=ct?.title?.replace(/ · (?:待布球|\d+ 球|CT 只读)$/,'');
    text('contextTitle',title||ct?.title||(draft?kind:'晶格放疗工作台'));
    text('contextPlan',draft?.plan?draft.plan.name+' · v'+draft.plan.revision:
      ct?.read_only?'仅浏览':ct?(native?'原生 CT':'旧版网格'):
      draft?.points.length?draft.points.length+' 个球心':draft?'待布球':'');
    text('previewBadge',ct?'CT':draft?.phantom==='layers'?'分层':'水箱');
    text('planEntry',ct&&!native?'布球与射束':ct||!draft?'布球与射束':'编辑球心');
    $('packetShortcut').disabled=$('fields').disabled||Boolean(ct?.read_only);
    text('historyCount',historyCount);
    visible('historyCount',historyCount>0);
    visible('gridShortcut',native&&!ct?.read_only);
    $('navDose').disabled=$('fields').disabled||Boolean(ct?.read_only);
    $('navPlan').disabled=ct?$('openPlan').disabled:$('fields').disabled;
    $('importLocal').disabled=$('addCase').matches(':disabled');
    if($('caseDialog').open)listCases();
    if(busy&&!wasBusy)setExpanded(false);
    wasBusy=busy;
  }
  function openEntry() {
    // Explicit deep links open read-only lists. A URL can never click an arbitrary control.
    const id=location.hash==='#cases'?'caseDialog':location.hash==='#history'?'historyDialog':null;
    if(!id || $('workspace').hidden || $(id).open)return;
    // Never dismiss a draft, confirmation, or nested viewer when the URL changes.
    const dialogs=[...document.querySelectorAll('dialog[open]')];
    if(dialogs.some(d=>!['caseDialog','historyDialog'].includes(d.id)))return;
    for(const dialog of dialogs)dialog.close();
    $(id==='caseDialog'?'navCases':'history').click();
  }
  return {update, filterHistory, updateJumps, openEntry};
};
