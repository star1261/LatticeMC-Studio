'use strict';

// Switch the right-hand panel without rebuilding the CT board or changing the draft.
// Only the workbench owns transport, edits and results. A navigation event cannot launch a job.
window.mountWorkflow = function({$,text,visible,make,resumeJob,safeLocal,geometryOf,spectra,locked,perPacket,onSelectResult}){
  const root=$('workspace'), steps=[...$('flowNav').querySelectorAll('button[data-stage]')];
  const titles={case:'病例信息',plan:'布球与射束',compute:'模拟计算',evaluate:'剂量评价'};
  const session=window.LatticeSession;
  let current={}, stage='case', identity, activeId, editingId, pausedId, resultKey, selectedId, factKey;
  // IDs distinguish retries of an identical request. Retain a user's result
  // choice while browsing, but never carry it over to another draft.
  let preferredPausedId, expectedState, selectedRequest, planId, lastCheckpoint;
  const summary=()=>session.summary(current.state,current.draft,preferredPausedId,expectedState);
  function pinCheckpoint(job){
    preferredPausedId=job?.id??null;
    // A pinned id alone does not authorize transitions from paused to failed
    // or cancelled. Those require a fresh selection in history.
    expectedState=job&&job.state!=='running'?job.state:null;
    lastCheckpoint=null;
  }
  function selectResult(id){
    selectedId=id;
    selectedRequest=id?structuredClone(current.draft):null;
    resultKey=null;
  }
  const when=job=>(job.started||'').slice(0,16);
  const study=job=>job.config?.phantom==='case'&&!!job.config.scoring;
  const number=n=>Number(n.toFixed(3));
  const status=(id,value)=>{text(id,value||'');visible(id,!!value);};
  const surface=()=>root.classList.contains('expanded')||window.HospitalReview.active();
  const compact=matchMedia('(max-width:1000px), (max-height:539px)');

  function go(next,{focus=false,job=null}={}){
    if(!Object.hasOwn(titles,next)||$('planDialog').open)return;
    const target=steps.find(b=>b.dataset.stage===next);
    if(target.disabled)return;
    if(root.classList.contains('expanded'))$('navHome').click();
    if(window.HospitalReview.active())window.HospitalReview.close();
    if(job){
      // An explicit selection owns its id, including cancelled/failed tasks.
      pinCheckpoint(job);
      selectResult(job.state==='complete'?job.id:null);
      editingId=null;
    }
    stage=next;
    update(current);
    $('parameterScroll').scrollTop=0;
    if(focus){
      const panel=$('parameterScroll');
      panel.focus({preventScroll:true});
      if(compact.matches)panel.closest('.configuration').scrollIntoView({block:'start'});
    }
  }
  steps.forEach(button=>button.addEventListener('click',()=>go(button.dataset.stage,{focus:compact.matches})));
  $('flowNav').addEventListener('keydown',e=>{
    if(!['ArrowLeft','ArrowRight','Home','End'].includes(e.key)||e.isComposing)return;
    const items=steps.filter(b=>!b.disabled), i=items.indexOf(e.target);
    if(i<0)return;
    e.preventDefault();
    const j=e.key==='Home'?0:e.key==='End'?items.length-1:i+(e.key==='ArrowRight'?1:-1);
    items[(j+items.length)%items.length].focus();
  });

  function facts(rows){
    const key=JSON.stringify(rows);
    if(key===factKey)return;
    factKey=key;
    const fragment=document.createDocumentFragment();
    for(const [term,value] of rows)if(value!=null&&value!==''){
      const dt=make('dt',term),dd=make('dd',value);
      dd.title=String(value);fragment.append(dt,dd);
    }
    $('flowFacts').replaceChildren(fragment);
  }
  function describe({ct,draft,active},paused){
    const running=stage==='compute'&&!!active;
    if(running)draft=active.config;
    const detailed=paused||running;
    const count=draft.points.length, beam=draft.plan?.beam;
    const title=$('contextTitle').textContent;
    const name=draft.plan?.name;
    const details=[];
    const known=ct?.structures||[];
    const g=ct&&geometryOf(ct);
    let note='';
    if(stage==='case'){
      if(ct){
        if(g.native){
          details.push(['影像尺寸',g.shape.join(' × ')],['体素间距',g.spacing.map(number).join(' × ')+' mm']);
        }else details.push(['计分网格','旧版网格']);
        if(!ct.read_only&&known.length){
          const targets=known.filter(r=>r.role==='GTV').map(r=>r.name);
          if(targets.length)details.push(['靶区',targets.join('、')]);
          details.push(['轮廓',known.length+' 个']);
        }
        if(ct.hospital)details.push(['医院数据',ct.hospital.plans+' 计划 · '+ct.hospital.doses+' 剂量']);
        if(ct.read_only)note='仅有 CT，可浏览影像。布球需要配套的 RTSTRUCT。';
        else if(!g.native)note='旧版网格只支持查看已有布点。';
        else if(!count)note='结构已载入，可进入计划布球。';
      }else note='使用自己的 CT 时，请从病例区导入 DICOM 文件夹。';
    }else if(stage==='plan'||stage==='compute'){
      const all=draft.plan?.spheres||[];
      const diameters=new Set(all.map(s=>s.diameter_mm??draft.plan.targets[s.target]?.diameter_mm));
      const mode=beam?.mode;
      const path=mode==='sweep'?beam.arcs.length+' 条连续弧':mode==='vectors'?beam.directions.length+' 个方向':
        mode==='arc'?beam.count+' 个方向':'24 个方向';
      if(stage==='plan'||detailed){
        if(count)details.push(['晶格球',count+' 个'+(diameters.size===1?' · 直径 '+[...diameters][0]+' mm':'')]);
        if(count)details.push(['照射方式',path]);
        if(mode==='sweep'&&beam.arcs.length<=4){
          details.push(['弧长',beam.arcs.map(a=>number(Math.abs(a[2]))+'°').join(' / ')]);
          if(beam.tilts?.some(t=>t[0]))details.push(['平面倾角',beam.tilts.map(t=>number(t[0])+'°').join(' / ')]);
        }
        if(beam||detailed)details.push(['光子能谱',spectra[draft.spectrum]]);
      }
      if(detailed){
        const grid=draft.scoring?.grid||draft.dose_grid;
        if(running)details.push(['任务编号',active.id.slice(-8)]);
        details.push(['计算方式',({gpu:'GPU',cpu:'CPU · Geant4',pair:'历史双端对照'})[draft.engine]]);
        if(grid)details.push(['计分范围',(grid.bounds_rel_mm?'局部':'全域')+(grid.spacing_mm==='native'?' · CT 原始分辨率':'')]);
        const live=running&&active.live;
        if(Number.isSafeInteger(live?.photons)&&live.photons>=0){
          details.push([draft.engine==='pair'?'每端已保存':'已保存',live.photons.toLocaleString('zh-CN')+' 光子']);
        }
      }
      if(!count)note='请先布球并保存方案。';
    }else if(stage==='evaluate'&&paused)note='当前任务尚未生成完整剂量。';
    text('flowName',stage!=='case'&&name?name:title);
    status('flowMeta',stage!=='case'&&name?title+' · v'+draft.plan.revision+
        (stage==='compute'&&!detailed?' · '+count+' 球 · '+spectra[draft.spectrum]:''):
        stage==='compute'&&!detailed?count+' 球 · '+spectra[draft.spectrum]:'');
    facts(details);
    status('flowHint',note);
  }

  function results({state,draft}){
    return state.history.filter(j=>j.state==='complete'&&j.report==='results/'+j.id+'/report.html'&&
      j.config?.phantom===draft.phantom&&
      (draft.phantom!=='case'||j.config.case_id===draft.case_id)&&safeLocal(j.report));
  }
  function selectedResult(){
    return selectedId&&results(current).find(j=>j.id===selectedId);
  }
  function renderResults(data,match){
    const jobs=results(data);
    const exact=jobs.filter(j=>session.sameRequest(j.config,data.draft));
    if(!data.ct&&!match)match=exact.find(j=>!j.experiment);
    // A selected result can be absent for one poll or expire permanently.
    // Keep its id and withhold actions until it returns or the user chooses.
    const best=jobs.find(j=>j.id===(selectedId||data.pendingId||match?.id));
    if(!selectedId&&best)selectResult(best.id);
    const key=JSON.stringify([selectedId,match?.id,data.state.version,exact.map(j=>j.id),
      jobs.map(j=>[j.id,j.report,j.version,j.started,j.config.seed,j.config.packets])]);
    if(resultKey!==key){
      resultKey=key;
      const list=$('flowResultList');
      list.replaceChildren();
      text('flowResultTitle',jobs.length?(match?'已完成的模拟':data.ct?'同一病例的其他结果':'同一模型的其他结果'):'暂无已完成的模拟');
      for(const job of jobs){
        const row=make('div',undefined,'flow-result');
        const choose=make('button'),cfg=job.config;
        choose.type='button';
        choose.setAttribute('aria-pressed',String(job===best));
        const label=cfg.plan?cfg.plan.name+' · v'+cfg.plan.revision:(cfg.points?.length||0)+' 球';
        const tag=job.id.slice(-8),engine=cfg.engine.toUpperCase();
        const version=job.version&&job.version!==data.state.version?' · 旧版':'';
        const identity=tag+' · 种子 '+cfg.seed;
        const photons=cfg.points?.length?cfg.packets*perPacket(cfg):0;
        const count=Number.isSafeInteger(photons)&&photons>0?
          (cfg.engine==='pair'?'每端 ':'')+(cfg.adaptive?'上限 ':'')+photons.toLocaleString('zh-CN')+' 光子':'';
        choose.dataset.task=job.id;
        choose.title=[job.id,count,job.version].filter(Boolean).join(' · ');
        choose.append(make('strong',label),make('span',when(job)+' · '+engine+version+
          (exact.includes(job)?' · 当前参数':'')),make('span',identity));
        choose.onclick=()=>{
          selectResult(job.id);
          onSelectResult(job);
          update(current);
          list.querySelector('[aria-pressed=true]')?.focus({preventScroll:true});
        };
        const report=make('a','报告');
        report.href=safeLocal(job.report);report.target='_blank';report.rel='noopener';
        report.setAttribute('aria-label','打开报告 '+label+' '+when(job)+' '+identity);
        row.append(choose,report);list.append(row);
      }
    }
    if(best){
      text('flowAssess',study(best)?'查看所选剂量':'查看所选报告');
      if(!exact.includes(best))status('flowHint','所选结果使用了其他参数。');
    }else if(selectedId)status('flowHint','任务 '+selectedId.slice(-8)+' 暂不可用，请核对运行记录或重新选择。');
    else if(jobs.length)status('flowHint',data.ct?'当前参数暂无完整结果，可选择同一病例的其他记录。':'请选择要查看的记录。');
    return Boolean(best);
  }

  function update(data){
    current=data;
    const {state,draft,ct,active,online}=data;
    if(!state||!draft){steps.forEach(b=>b.disabled=true);return;}
    const id=JSON.stringify([draft.phantom,ct?.id,ct?.digest]);
    if(identity!==id){
      identity=id;stage='case';planId=undefined;pinCheckpoint(null);editingId=null;selectResult(null);
      $('parameterScroll').scrollTop=0;
    }
    if(planId!==draft.plan_sha256){
      planId=draft.plan_sha256;pinCheckpoint(null);editingId=null;
    }
    if(selectedRequest&&!session.sameRequest(selectedRequest,draft))selectResult(null);
    if(active&&active.id!==activeId){
      stage='compute';pinCheckpoint(active);editingId=null;
      selectResult(null);
    }
    activeId=active?.id;
    const saved=summary();
    const match=!active&&saved.paused;
    pausedId=match?.id;
    if(match){pinCheckpoint(match);lastCheckpoint=match;}
    const calculate=stage==='compute', reviewing=stage==='evaluate';
    const paused=calculate&&!!match, compactResume=paused&&editingId!==pausedId;
    // If a known checkpoint vanishes, do not silently turn the very same
    // primary action into a fresh simulation under the user's pointer.
    const expired=calculate&&!active&&!match&&lastCheckpoint&&
      session.sameRequest(lastCheckpoint.config,draft);
    const available=!!draft.points.length;
    const setup=calculate&&!compactResume&&available&&!active;
    const needPlan=calculate&&!available;
    const planning=stage==='plan';
    for(const b of steps){
      b.disabled=!!ct?.read_only&&['plan','compute'].includes(b.dataset.stage);
      if(b.dataset.stage===stage)b.setAttribute('aria-current','step');else b.removeAttribute('aria-current');
    }
    if(root.dataset.stage!==stage)root.dataset.stage=stage;
    text('flowTitle',paused?'继续上次计算':calculate&&active?'当前计算':titles[stage]);
    visible('flowSummary',true);
    describe(data,compactResume||(reviewing&&!!match));
    if(expired)status('flowHint','任务 '+lastCheckpoint.id.slice(-8)+' 状态已变化，请核对运行记录。');
    visible('flowPaused',paused);
    if(paused){
      const prog=saved.progress;
      text('flowSavedState',({paused:'上次计算已暂停',cancelled:'已取消 · 可继续',error:'未完成 · 可继续'})[match.state]);
      text('flowWhen',when(match)+' · '+match.id.slice(-8));
      $('flowWhen').title=match.id;
      text('flowProgress',prog?.label||'已保存上次进度');
      $('flowProgress').title=prog?.detail||'';
      visible('flowBar',!!prog);
      if(prog)$('flowBar').value=prog.percent;
    }
    visible('flowCoverage',!!ct&&!ct.read_only&&stage!=='case'&&!reviewing&&$('caseDetails').classList.contains('incomplete'));
    visible('materialGroup',stage==='case');
    visible('flowPlanning',planning);
    visible('spectrumGroup',!draft.plan);
    visible('flowComputing',setup);
    visible('reset',setup&&!paused);
    visible('flowResults',reviewing);
    const hasResult=reviewing&&renderResults(data,saved.result);
    visible('flowAssess',hasResult);
    visible('flowResume',paused);
    $('flowResume').disabled=!online||!saved.canResume||locked();
    visible('flowNew',paused||expired);
    $('flowNew').disabled=locked();
    text('flowNew',expired?'准备新任务':compactResume?'调整参数，另开任务':'返回原任务');
    visible('run',setup&&!paused&&!expired);
    visible('packetShortcut',setup&&!paused&&!expired);
    const next=(stage==='case'&&!ct?.read_only)||planning&&available||needPlan;
    visible('flowNext',next);
    $('flowNext').disabled=!!locked();
    text('flowNextLabel',planning?'进入计算':needPlan?'前往计划布球':'进入计划');
    const footer=$('flowNext').parentElement;
    footer.hidden=![...footer.children].some(el=>!el.hidden);
    $('openPlan').classList.toggle('flow-start',planning&&!available);
    $('tpsBeam').hidden=!available;
    $('structureDock').hidden=!ct||!!ct.read_only;
    return saved;
  }
  $('flowNext').onclick=()=>{
    if($('flowNext').hidden||locked())return;
    go(stage==='plan'?'compute':'plan',{focus:true});
  };
  $('flowNew').onclick=()=>{
    if(locked()||$('flowNew').hidden)return;
    if(!pausedId)lastCheckpoint=null;
    editingId=editingId===pausedId?null:pausedId;
    update(current);
    $('parameterScroll').scrollTop=0;
  };
  $('flowCoverage').onclick=()=>{
    go('case',{focus:true});
    $('caseDetails').open=true;
    $('coverageLabel').focus();
  };
  $('flowResume').onclick=()=>{
    const job=summary().paused;
    if(!job||job.id!==pausedId)return;
    resumeJob(job,false,()=>stage==='compute'&&!surface()&&summary().paused?.id===job.id);
  };
  $('flowAssess').onclick=()=>{
    if(stage!=='evaluate'||!selectedId)return;
    const job=selectedResult();
    if(!job)return;
    if(study(job))window.LmcEvaluation.open({id:job.id,caseId:job.config.case_id});
    else window.open(safeLocal(job.report),'_blank','noopener');
  };
  $('flowCatalog').onclick=()=>window.LmcEvaluation.open({catalogOnly:true,caseId:current.ct?.id});
  $('flowCompare').onclick=()=>$('review').click();
  $('review').addEventListener('click',()=>{
    const job=selectedResult();
    $('review').href=safeLocal('review.html'+(job&&study(job)?'#'+job.id:''));
  });
  function canSubmit(){
    return stage==='compute'&&!surface()&&!$('run').hidden&&!$('run').disabled&&
      !$('planDialog').open&&!summary().paused;
  }
  return {update,go,canSubmit,summary,selectedResult};
};
