"""Isolated Chromium/loopback workflow, synthetic CT only. No radiation transport."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys
import tempfile
import time
import base64
import threading

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
import anatomy
import import_case
import dicom_folder
import shutil
import layout_store
import layout_api
import layout_design
import records
import server
import settings as st
import synthetic_rois
import workbench

SCENARIO=r"""
(async()=>{
  const $=id=>document.getElementById(id),t=id=>$(id).textContent;
  let scriptError='';
  window.addEventListener('error',e=>{scriptError=e.message;});
  const tick=()=>new Promise(ok=>setTimeout(ok,50));
  const sleep=async(n=2)=>{for(let j=0;j<n;++j)await tick();};
  const check=(yes,msg)=>{if(!yes)throw new Error(msg);};
  const wait=async(fn,msg)=>{
    for(let i=0;i<120;++i){if(scriptError)throw Error(scriptError);if(fn())return;await tick();}
    throw new Error(msg+' · '+t('lpStatus')+' · '+t('configError')+' · '+t('taskError'));
  };
  const fill=(id,value)=>{
    const el=$(id);
    if(el.type==='checkbox')el.checked=value;else el.value=value;
    for(const name of ['input','change'])el.dispatchEvent(new Event(name,{bubbles:true}));
  };
  const click=id=>{check(!$(id).disabled,id+' disabled');$(id).click();};
  const step=async(id)=>{
    click(id);await sleep();
    await wait(()=>!$('lpWork').inert,'busy '+id);
    if(id==='openPlan')await wait(()=>!$('lpCheck').disabled&&$('lpOwner').length===2,'load state');
    check($('lpStatus').dataset.error!=='true',t('lpStatus'));
  };
  const tab=x=>document.querySelector('[data-tab="'+x+'"]').click();
  const tool=x=>document.querySelector('[data-tool="'+x+'"]').click();
  const draw=async(i,dx=0,dy=0)=>{
    const c=$('lpView'+i),r=c.getBoundingClientRect();
    const pt={clientX:r.left+r.width/2+dx,clientY:r.top+r.height/2+dy,
              pointerId:31,pointerType:'mouse',button:0,bubbles:true};
    // Dispatch synthetic pointer events without requesting real pointer capture.
    c.setPointerCapture=()=>{};
    c.dispatchEvent(new PointerEvent('pointerdown',pt));
    c.dispatchEvent(new PointerEvent('pointerup',pt));await sleep(3);
  };
  try{
    const changeCase=id=>fill('caseSelect',id);
    await wait(()=>$('caseSelect').options.length===2,'catalog');
    const stages=[...$('flowNav').querySelectorAll('button')];
    check(stages.map(b=>b.textContent).join(' ')==='病例 计划 计算 评价','four workbench modules');
    check($('flowImport')&&$('flowTools')&&!$('deskCommands'),'single navigation bar');
    const treeCase=id=>document.querySelector('#caseTree button[data-case="'+id+'"]');
    check(treeCase('ctblank')&&treeCase('ct01'),'case tree');
    treeCase('ctblank').click();
    await wait(()=>!$('openPlan').disabled&&!$('planTools').hidden,'open');
    check($('run').disabled,'empty CT launch');
    await wait(()=>t('lpPosition').includes('HU')&&$('lpGrid').dataset.source==='CACHEMODE','initial planes '+t('lpPosition'));
    check($('ctBoard').contains($('lpGrid'))&&!$('planDialog').open,'no editor on import');
    check($('lpRoiList').children.length===5,'organ list');
    check($('structureDock').contains($('lpRoiList'))&&$('lpRegions').open,'docked ROIs');
    check($('lpGrid').querySelectorAll('canvas').length===4,'four shared views');
    check($('tpsSpeed').textContent==='—'&&t('tpsPercent')==='空闲','idle speed');
    const originalChecks=()=>[...$('lpRoiList').querySelectorAll('input')].map(b=>b.checked).join();
    const maskBefore=originalChecks();
    const selectKind=kind=>[...$('roiKinds').children].find(b=>b.dataset.roi===kind).click();
    const visibleRows=()=>[...$('lpRoiList').children].filter(r=>!r.hidden);
    selectKind('靶区');
    check(visibleRows().length===2&&visibleRows().every(r=>r.dataset.kind==='靶区'),'filter by target');
    selectKind('器官');
    check(visibleRows().length===3&&visibleRows().every(r=>r.dataset.kind==='器官'),'filter by organ');
    check(originalChecks()===maskBefore,'filter does not select or edit');
    fill('roiSearch','Central');check(visibleRows().length===1,'type and text together');
    fill('roiSearch','');selectKind('');check(visibleRows().length===5,'reset filters');
    fill('roiSearch','Central');
    check($('lpRoiList').querySelectorAll('div:not([hidden])').length===1,'ROI search');
    click('roiShow');
    check(originalChecks()!==maskBefore,'ROI visible');
    click('roiHide');
    check(originalChecks()===maskBefore,'filtered visibility must preserve targets');
    fill('roiSearch','');
    const organ=$('lpRoiList').children[2];
    const beforeOrgan=t('lpPosition');
    organ.querySelector('button').click();
    await wait(()=>t('lpPosition').includes('HU')&&t('lpPosition')!==beforeOrgan,'organ position');
    const toggle=()=>$('lpView1').dispatchEvent(new MouseEvent('dblclick',{bubbles:true}));
    toggle();await tick();
    check(!$('lpView2').clientWidth&&$('lpView1').clientWidth>100,'single coronal view');
    toggle();await tick();
    check($('lpView0').clientWidth>0,'restore grid');
    const originalChecksAtReset=originalChecks(),viewBeforeReset=$('lpView1'),pointBeforeReset=t('lpPosition');
    toggle();await tick();click('ctExpand');click('flowTools');click('deskReset');await tick();
    check(!document.querySelector('#lpGrid.single,#lpGrid .enlarged')&&
          !$('workspace').classList.contains('expanded')&&
          [...$('lpGrid').querySelectorAll('canvas')].every(c=>c.clientWidth>0&&c.clientHeight>0),'reset both layouts');
    check(viewBeforeReset===$('lpView1')&&t('lpPosition')===pointBeforeReset&&
          originalChecks()===originalChecksAtReset,'layout reset preserves CT state');
    const tile=$('lpView0');
    tile.setPointerCapture=()=>{};
    for(const [type,x] of [['pointerdown',120],['pointermove',134],['pointerup',134]]){
      tile.dispatchEvent(new PointerEvent(type,{button:2,clientX:x,clientY:120,pointerId:5,bubbles:true}));
    }
    check(+$('lpWW').value>540,'window drag');
    tile.dispatchEvent(new KeyboardEvent('keydown',{key:'r',bubbles:true}));
    check(+$('lpWW').value===540,'reset window');
    check(organ.querySelector('input').checked,'show organ');
    $('lpFit').click();
    fill('lpPreset','400,40');fill('lpZoom','1.1');
    const position=t('lpPosition'),requests=()=>performance.getEntriesByType('resource').filter(r=>r.name.includes('/layout-volume/')).length;
    const fetched=requests();
    const onScreen=el=>{
      const rect=el.getBoundingClientRect();
      return el.contains(document.elementFromPoint(rect.left+rect.width/2,rect.top+rect.height/2));
    };
    stages[1].click();
    await step('flowPlans');
    check($('lpVersions').open&&$('lpLoad').disabled&&document.activeElement===$('lpNew')&&
      onScreen($('lpNew')),'empty version picker');
    click('lpClose');
    await wait(()=>!$('planDialog').open&&document.activeElement===$('flowPlans')&&onScreen($('flowPlans')),
      'return to version launcher');
    await step('openPlan');
    check(!$('planDialog').matches(':modal'),'editor belongs to workspace');
    check($('planDialog').open&&$('lpOwner').length===2,'two targets');
    check(requests()===fetched&&t('lpPosition')===position&&$('lpWW').value==='400'&&$('lpZoom').value==='1.1','view reset or reloaded '+[fetched,requests(),position,t('lpPosition'),$('lpWW').value,$('lpZoom').value]);
    $('lpFit').click();
    await wait(()=>!!t('lpPosition')&&!!t('lpCaption0'),'views');
    check($('lpGrid').dataset.source==='CACHEMODE','unexpected CT path '+$('lpGrid').dataset.source);
    const baseCaption=t('lpCaption0');
    const wheel=deltaY=>$('lpView0').dispatchEvent(new WheelEvent('wheel',{deltaY,bubbles:true,cancelable:true}));
    for(let j=0;j<3;j++)wheel(-100);
    await wait(()=>t('lpCaption0')!==baseCaption,'no slice motion '+baseCaption);
    for(let j=0;j<3;j++)wheel(100);
    await wait(()=>t('lpCaption0')===baseCaption,'wheel round trip');
    $('lpSmooth').click();await sleep();$('lpSmooth').click();
    check($('lpSmooth').checked,'smooth mask toggle');
    fill('lpName','双靶区 A');
    fill('lpKind','sc');fill('lpSpacing',16);fill('lpCount',4);
    await step('lpGenerate');
    check($('lpBall').length===4,'first target');
    tab('ball');
    const anchor=$('lpXYZ').value;
    const shifted=anchor.split(/\s+/).map(Number); shifted[2]+=21;
    fill('lpXYZ',shifted.join(' '));
    await sleep(18);
    click('lpAdd');await sleep();
    check($('lpBall').length===5,'delayed coordinate add');
    fill('lpBall',0);
    check($('lpXYZ').value===anchor,'adding a ball moved the selected ball');
    fill('lpBall',4);click('lpRemove');await sleep();
    fill('lpBall',0);
    fill('lpOneD',8);fill('lpOneB',7);fill('lpWeight',3);await step('lpUpdate');
    check($('lpLocked').checked,'manual default locking');
    tab('pattern');fill('lpKind','hcp');await step('lpGenerate');
    check($('lpOneD').value==='8'&&$('lpLocked').checked,'lock survives generation');
    fill('lpOwner',1);
    fill('lpKind','fcc');fill('lpCount',3);fill('lpSpacing',17);await step('lpGenerate');
    check($('lpBall').length===7,'second target');
    tool('pick');await sleep(6);
    await wait(()=>t('lpCaption3').includes('7 球')&&t('lpPosition').includes('30  0  0'),'7 balls drawn');
    const volume=$('lpView3'),ctx=volume.getContext('2d');
    const density=()=>ctx.getImageData(0,0,volume.width,volume.height).data
        .filter((alpha,i)=>i%4===3&&alpha>0).length;
    check(t('lpCaption3').includes('抽样曲面'),'surface mesh missing');
    const surfaceCoverage=density();
    $('lpSurface').click();
    await wait(()=>t('lpCaption3').includes('点云'),'cloud fallback');
    check(density()<surfaceCoverage,'surface and sparse rendering identical');
    $('lpSkin').click();$('lpSurface').click();
    await wait(()=>t('lpCaption3').includes('抽样曲面')&&!t('lpCaption3').includes('体表'),'target only');
    $('lpSkin').click();await sleep();
    check(t('lpPosition').includes('30  0  0')&&$('lpBall').length===7,'view change affected position');
    if(SNAP&&!BOARD_ONLY&&!SCREEN_ONLY){
      check($('planDialog').scrollWidth<=$('planDialog').clientWidth+2,'editor overflow');
      document.title='PASS';return;
    }
    tool('remove');await draw(3);
    check($('lpBall').length===6,'3d remove '+t('lpStatus')+' '+t('lpCaption3')+' '+t('lpPosition')+' n='+$('lpBall').length);
    await step('lpUndo');
    check($('lpBall').length===7,'undo');
    tab('source');
    const candidate=id=>$('lpCompareRows').querySelector('[data-path="'+id+'"] input');
    const screenBefore=t('lpStamp'),historyBefore=t('lpHistory');
    await step('lpScreen');
    check($('lpCompare').matches(':modal')&&$('lpCompareOwner').length===2,'local screen');
    check(candidate('xz24').checked&&candidate('orthogonal')&&candidate('even30'),'short list');
    check($('lpCompareApply').disabled&&t('lpCompareMeta').includes('7–10 mm'),'current status and diameter');
    fill('lpCompareOwner',0);
    candidate('orthogonal').click();
    check(!$('lpCompareApply').disabled&&t('lpCompareDetail').includes('GTV-B'),'per-target coverage');
    if(SNAP&&SCREEN_ONLY){
      check($('lpCompare').scrollWidth<=$('lpCompare').clientWidth+2,'screen overflow');
      document.title='PASS';return;
    }
    fill('lpCompareAll',true);
    check($('lpCompareRows').children.length===20&&candidate('orthogonal').checked,'expanded catalog');
    click('lpCompareBack');await sleep();
    check(!$('lpCompare').open&&t('lpStamp')===screenBefore&&$('lpMode').value==='preset','preview changed path');
    fill('lpMode','arc');fill('lpAngles',31);
    await step('lpScreen');
    check(candidate('current').checked&&candidate('xz24'),'custom original and reference');
    candidate('orthogonal').click();await step('lpCompareApply');
    check($('lpMode').value==='sweep'&&$('lpArcs').children.length===3&&
      t('lpHistory')===historyBefore&&!$('lpUndo').disabled&&requests()===fetched,'replace draft only');
    await step('lpUndo');
    check($('lpMode').value==='arc'&&$('lpAngles').value==='31','undo did not restore current fields');
    fill('lpMode','sweep');
    check(!$('lpSweepBox').hidden&&$('lpArcs').children.length===1,'continuous source');
    $('lpQuickArcs').querySelector('[data-band="90"]').click();
    click('lpAddArc');
    check(t('lpShares')==='50% / 50%'&&$('lpArcs').children.length===2,'arc shares');
    await step('lpCheck');
    const arc=$('lpArcs').firstElementChild;
    check(arc.querySelector('[data-part="3"]').value==='-90','elevation lost');
    $('lpArcs').querySelector('[data-remove-arc="1"]').click();
    check(t('lpShares')==='100%','remove arc');
    await step('lpCheck');
    fill('lpPathPreset','cross');
    check($('lpArcs').children.length===1,'choosing a template changed the plan');
    click('lpUsePath');
    check($('lpTraceArc').length===2&&t('lpShares')==='50% / 50%','dual tilt template');
    const part=(k,i=0)=>$('lpArcs').children[i].querySelector('[data-part="'+k+'"]');
    const editArc=(k,v,i)=>{
      const item=part(k,i);item.value=v;
      for(const name of ['input','change'])item.dispatchEvent(new Event(name,{bubbles:true}));
    };
    check(part('tilt',1).value==='-30'&&part('2').disabled,'tilt and whole arc');
    editArc('extent','partial');editArc(1,350);editArc(2,10);
    editArc('weights','1 2 0 1');editArc(5,3);
    check(t('lpShares')==='75% / 25%'&&t('lpArcs').includes('+20°'),'forward wrap');
    fill('lpTraceAt',600);
    await wait(()=>t('lpCaption3').includes('停束')&&t('lpTraceLabel').includes('2°'),'zero sector');
    editArc('sign',-1);
    check(t('lpArcs').includes('-340°'),'reverse wrap');
    await step('lpCheck');
    click('lpAddArc');check(part('weights').value==='1 2 0 1','lost intensity');
    $('lpArcs').querySelector('[data-remove-arc="2"]').click();
    check(part(2).value==='10'&&part('tilt',1).value==='-30','lost angle or plane');
    fill('lpTraceArc','1');click('lpTracePlay');
    await wait(()=>+$('lpTraceAt').value>0,'no beam playback');
    click('lpTracePlay');
    const pausedAt=$('lpTraceAt').value;
    await sleep();
    check($('lpTraceAt').value===pausedAt&&t('lpTracePlay')==='回放','playback did not pause');
    fill('lpPathVisible',false);
    await wait(()=>!t('lpCaption3').includes('理想入射'),'beam overlay left behind');
    check($('lpTrace').hidden,'beam controls left behind');
    fill('lpPathVisible',true);
    await step('lpCheck');
    fill('lpPathPreset','even30');click('lpUsePath');
    check($('lpEditArc').length===30&&!$('lpArcPick').hidden,'distributed arc list');
    click('lpArcPrev');
    check($('lpTraceArc').value==='29'&&!$('lpArcs').children[29].hidden&&
      $('lpArcs').children[0].hidden,'edit previous plane');
    editArc('weights','0 1 1',29);
    await step('lpCheck');
    click('lpArcNext');click('lpArcPrev');
    check(part('weights',29).value==='0 1 1','arc paging changed intensity');
    fill('lpMode','vectors');fill('lpVectors','1,0,0,1\n0,-1,1,2');
    fill('lpSpectrum','custom');fill('lpEnergy','500,1\n1500,3');
    fill('lpFluence','custom');
    tab('shell');fill('lpSampling','custom');fill('lpRanges','0,2\n2,4\n4,7.5');
    await step('lpCheck');await step('lpSave');
    check(!$('planDialog').open&&t('planLabel').includes('v1'),'plan apply');
    check($('spectrum').value==='custom'&&!$('run').disabled,'spectrum');
    await wait(()=>$('ctBoard').contains($('lpGrid'))&&t('lpCaption3').includes('7 球'),'planned CT');
    check(requests()===fetched,'CT reloaded on save');
    stages[2].click();
    check(!$('run').hidden&&$('run').clientHeight&&requests()===fetched,'calculation visible, CT retained');
    const summary=$('runDetails').querySelector('summary');
    const collapsed=$('runDetails').offsetHeight;
    check(!$('runDetails').open&&!!t('costBrief')&&$('runDetails').contains($('packetHint'))&&collapsed<=summary.offsetHeight+14,'collapsed calculation hints');
    check(!$('flightMode')&&[...$('engine').children].map(b=>b.dataset.value).join(',')==='gpu,cpu','two engines');
    check(!t('ctReadState')&&$('engineNotice').hidden&&$('engine').querySelector('[data-value="gpu"]').getAttribute('aria-pressed')==='true','new plan GPU');
    $('runDetails').querySelector('summary').click();
    check($('runDetails').offsetHeight>collapsed&&$('packetHint').clientHeight&&$('protocol').clientHeight&&$('cost').clientHeight,'calculation details');
    $('runDetails').querySelector('summary').click();
    if(BOARD_ONLY){
      await wait(()=>$('toast').hidden,'save notice did not close');
      check($('run').getBoundingClientRect().bottom<=innerHeight,'run button overflow');
      check(document.documentElement.scrollWidth<=document.documentElement.clientWidth,'horizontal overflow');
      document.title='PASS';return;
    }
    // A second import can relabel an existing case without changing its
    // digest. Its saved layout overrides the originally empty point list.
    const originalFetch=window.fetch;
    const changeState=fn=>{
      window.fetch=async(url,args)=>{
        const reply=await originalFetch(url,args);
        if(!String(url).endsWith('/api/state'))return reply;
        const data=await reply.json();
        fn(data);
        return Response.json(data);
      };
      document.dispatchEvent(new Event('visibilitychange'));
    };
    const before=t('protocol');
    changeState(data=>{
      data.cases.find(c=>c.id==='ctblank').title='影像 01 · 布点 1 · 0 球';
    });
    await wait(()=>t('contextTitle').includes('布点 1'),'case title refresh');
    check(t('protocol')===before&&t('planLabel').includes('7 球')&&!$('run').disabled&&
          !$('warning').clientHeight&&requests()===fetched,'lost applied plan or CT after metadata refresh');
    window.fetch=originalFetch;
    document.dispatchEvent(new Event('visibilitychange'));
    await wait(()=>!t('contextTitle').includes('布点 1'),'restore catalog');
    if(innerWidth>1000){
      check($('lpView0').clientWidth>0&&$('lpView3').clientHeight>0,'visible board');
      stages[2].click();
      check(!$('tpsBeam').disabled&&!$('navDose').disabled&&$('gridShortcut').clientWidth,'parameter shortcuts');
      click('gridShortcut');
      check($('optionsDialog').open,'dose settings');
      $('optionsDialog').close();
      click('ctExpand');
      stages[1].click();check($('tpsBeam').clientWidth,'beam action visible');click('tpsBeam');
      await wait(()=>$('planDialog').open&&document.querySelector('[data-tab="source"]').getAttribute('aria-pressed')==='true','beam tab');
      check($('tpsDock').clientWidth&&!$('workspace').classList.contains('expanded'),'expanded editor lost ROIs');
      click('lpClose');await sleep();
      check(!$('planDialog').open&&requests()===fetched,'beam editor cached');
    }
    await step('openPlan');
    check($('lpBall').length===7&&$('lpEnergy').value.includes('1500'),'reopen snapshot');
    tab('source');await step('lpScreen');
    candidate('even30').click();await step('lpCompareApply');
    check($('lpArcs').children.length===30&&$('lpEnergy').value.includes('1500')&&
      $('lpFluence').value==='custom'&&$('lpHistory').length===1,'draft source changes leaked');
    fill('lpName','双靶区 B');await step('lpCopy');
    check($('lpHistory').length===2&&$('lpArcs').children.length===30,'copy selected path');
    fill('lpPathPreset','orthogonal');click('lpUsePath');
    check($('lpArcs').children.length===3,'three arc fixture');
    editArc('tilt',20,1);editArc('heading',90,1);
    fill('lpName','双靶区 B2');await step('lpSave');
    check(t('planLabel').includes('v2'),'revision');
    await step('openPlan');
    check($('lpHistory').length===3,'3 versions '+$('lpHistory').length+' '+t('lpHistory')+' '+t('lpStamp')+' '+t('lpStatus')+' '+t('planLabel'));
    fill('lpName','双靶区 B3');await step('lpSave');
    check(t('planLabel').includes('v3'),'third revision');
    await step('openPlan');
    const version=name=>[...$('lpHistory').options].find(o=>o.textContent.startsWith(name+'  v')).value;
    const loadVersion=async name=>{
      $('lpVersions').open=true;
      fill('lpHistory',version(name));await step('lpLoad');
    };
    await loadVersion('双靶区 B2');
    check($('lpArcs').children.length===3&&part('tilt',1).value==='20','older arc parameters');
    // Keep object property order out of equality, but still detect a genuine edit.
    tab('source');editArc('tilt',21,1);click('lpSave');
    await wait(()=>!$('lpWork').inert&&t('lpStatus').includes('另存'),'do not overwrite a superseded version');
    editArc('tilt',20,1);
    tab('ball');fill('lpOwner',1);
    const oldIndex=$('lpBall').value,originalXYZ=$('lpXYZ').value;
    const pending=originalXYZ.split(' ').map((x,i)=>i===0?Number(x)+1:x).join('  ');
    fill('lpXYZ',pending);fill('lpOneB',6);fill('lpOneD',7);fill('lpWeight',2);fill('lpLocked',false);
    click('lpClose');check($('planDialog').open&&t('lpStatus').includes('单球'),'confirm before discarding');
    fill('lpWeight',3);click('lpClose');
    check($('planDialog').open,'editing resets close confirmation');
    const restorePending=async()=>{
      await step('lpUndo');
      check($('lpName').value==='双靶区 B2'&&$('lpOwner').value==='1'&&$('lpBall').value===oldIndex&&
        $('lpXYZ').value===pending&&$('lpOneB').value==='6'&&$('lpOneD').value==='7'&&
        $('lpWeight').value==='3'&&!$('lpLocked').checked&&!$('lpDiscardBall').hidden,'pending sphere input lost');
      check($('lpHistory').value===version('双靶区 B2'),'wrong revision after undo');
    };
    await loadVersion('双靶区 A');await restorePending();
    await step('lpNew');await restorePending();
    await step('lpDiscardBall');
    check($('lpXYZ').value===originalXYZ&&!$('lpDiscardBall').clientHeight,'undo silently applied an uncommitted coordinate');
    await step('lpSave');
    check(!$('planDialog').open&&t('planLabel').includes('双靶区 B2 · v2'),'apply unchanged historical arcs');
    stages[1].click();
    $('openPlan').focus();
    await step('flowPlans');
    check($('lpHistory').length===4,'applying old version must not create a revision');
    check($('lpVersions').open&&document.activeElement===$('lpHistory')&&onScreen($('lpHistory')),
      'existing version picker');
    click('lpClose');
    await wait(()=>!$('planDialog').open&&document.activeElement===$('flowPlans')&&onScreen($('flowPlans')),
      'version launcher regained focus');
    await step('openPlan');
    $('lpSave').focus();$('lpSave').scrollIntoView({block:'center'});
    document.dispatchEvent(new KeyboardEvent('keydown',{key:'Escape',bubbles:true,cancelable:true}));
    await wait(()=>!$('planDialog').open&&document.activeElement===$('openPlan'),'return editor focus');
    await sleep();
    check(onScreen($('openPlan')),'return launcher outside viewport');
    await step('openPlan');
    await loadVersion('双靶区 A');await step('lpSave');
    check(t('planLabel').includes('双靶区 A'),'load old plan');
    changeCase('ct01');
    await wait(()=>t('lpPosition').includes('HU')&&t('lpCaption3').includes('0 球'),'CT only '+t('lpPosition'));
    check($('lpRoiList').childElementCount===0&&$('lpRegions').hidden&&$('lpFocus').disabled,'stale masks');
    for(const id of ['openPlan','navPlan','run','import','edit','navDose','advanced','packetShortcut'])check($(id).disabled,'CT only '+id);
    check($('tpsBeam').disabled&&$('roiShow').disabled,'CT-only dock');
    check(stages[1].disabled&&stages[2].disabled&&$('rtOpen').hidden,'CT-only actions');
    check(!$('flowImport').disabled&&$('flowHint').textContent.includes('RTSTRUCT'),'explain missing structures');
    check(t('planLabel').includes('未找到 RTSTRUCT')&&!$('planDialog').open,'read-only state');
    changeState(data=>{data.picker={serial:700,state:'error',message:'模拟导入失败',id:''};});
    await wait(()=>t('configError').includes('模拟导入失败'),'import failure');
    check($('configError').clientHeight&&!$('optionsDialog').open,'hidden read-only error');
    window.fetch=originalFetch;
    changeCase('ctblank');
    await wait(()=>!$('openPlan').disabled&&$('lpRoiList').childElementCount===5,'return from CT only');
    check(!$('advanced').disabled&&$('configError').hidden,'clear read-only restrictions');
    await step('openPlan');
    check($('lpVersions').open&&!$('lpBall').length&&$('lpHistory').length===4,
      'show saved plans without silently applying one');
    const saved=[...$('lpHistory').options].find(o=>o.textContent.includes('双靶区 A'));
    fill('lpHistory',saved.value);await step('lpLoad');await step('lpSave');
    stages[1].click();check(!$('flowNext').hidden,'saved plan can advance');click('flowNext');
    check(!$('run').hidden&&$('run').clientHeight,'reloaded plan computed from matching panel');
    const engine=mode=>document.querySelector('#engine [data-value="'+mode+'"]').click();
    engine('gpu');
    check(t('packetLabel')==='目标光子总数'&&$('longRun').parentElement.hidden,'total mode');
    fill('packets','0');check($('run').disabled,'zero total');
    fill('packets','1000000000');
    const count=Math.ceil(1e9/(9744*50))*50;
    check(t('runSummary').includes((count*9744).toLocaleString('en-US'))&&!$('run').disabled,'actual total');
    engine('cpu');
    check($('packets').valueAsNumber===count&&!$('longRun').parentElement.hidden,'CPU count conversion');
    engine('gpu');
    check($('packets').valueAsNumber===1e9,'target lost');
    click('adaptive');check($('packets').valueAsNumber%100===0,'adaptive conversion');
    click('adaptive');check($('packets').valueAsNumber===1e9,'adaptive round trip');
    click('advanced');
    check($('studyPacketSettings').hidden,'fixed mode manual segment size');
    check($('doseMode').disabled&&$('doseMode').value==='study','grid mode');
    click('studyEstimate');await wait(()=>t('studyBudget').length>0,'estimate');
    await sleep(4);
    $('optionsDialog').close();
    click('run');
    await wait(()=>t('configError').includes('验证已接收'),'validated run');
    document.title='PASS';
  }catch(e){document.title='FAIL '+String(e.message)+' '+(e.stack||'').slice(0,330);}
})();
"""


class Fixture(server.Handler):
    def output(self,body,mime,code=200,*,report=False):
        if self.path==self.server.prefix and mime.startswith("text/html"):
            body=body.replace(b"</head>",b'<script defer src="probe.js"></script></head>')
        return super().output(body,mime,code,report=report)

    def do_GET(self):
        if self.path==self.server.prefix+"probe.js" and self.allowed():
            script=SCENARIO.replace("SNAP","true" if self.server.snapshot_only else "false")
            script=script.replace("BOARD_ONLY","true" if self.server.board_only else "false")
            script=script.replace("SCREEN_ONLY","true" if self.server.screen_only else "false")
            script=script.replace("CACHEMODE","volume" if layout_api.CACHE_BYTES else "slices")
            return self.output(script.encode(),"text/javascript; charset=utf-8")
        return super().do_GET()


def run(browser,folder,width=1366,screenshot=None,*,board=False,height=950,screen=False):
    root=records.initialize(folder/"study")
    opts=synthetic_rois.create(folder/"ct")
    opts["landmarks"]=None
    case=root/"cases"/"ctblank"
    anatomy.extract(destination=case,**opts)
    only=folder/"ctonly"
    only.mkdir()
    for f in opts["image"].glob("image-*.dcm"):
        shutil.copyfile(f,only/f.name)
    choice,=dicom_folder.discover(only).choices
    assert choice.structure is None
    assert import_case.prepare(root,image=only,selection=choice)==("ct01",True,0)
    assert import_case.prepare(root,image=only,selection=choice)==("ct01",False,0)
    assert not (root/"cases"/"ct01"/"case.json").exists()
    app=workbench.Studio(root)
    for op in ("new","catalog"):
        try:layout_api.action(app,dict(case_id="ct01",action=op))
        except ValueError:pass
        else:raise AssertionError("view-only editor accessible")
    app.environment.update(state="ready")
    requests=[]
    def launch(data):
        cfg=st.validated(data,app.cases)
        layout_store.require_snapshot(layout_design.Context(case),cfg)
        requests.append(cfg)
        raise ValueError("验证已接收")
    app.run=launch
    with server.LocalServer(app) as service:
        service.RequestHandlerClass=Fixture
        service.snapshot_only=bool(screenshot)
        service.board_only=bool(board and screenshot)
        service.screen_only=bool(screen and screenshot)
        worker=threading.Thread(target=service.serve_forever,daemon=True)
        worker.start()
        try:
            # Use a real animation clock for wheel and drag tests. Virtual time
            # can race ahead of the compositor, skipping requestAnimationFrame.
            from ct_view_browser import browser as launch, evaluate
            with launch(browser,folder,width,height) as send:
                send("Page.navigate",url=service.url)
                deadline=time.monotonic()+40
                title=None
                while time.monotonic()<deadline:
                    title=evaluate(send,"document.title")
                    if title and (title=="PASS" or title.startswith("FAIL")):break
                    time.sleep(.05)
                st.check(title=="PASS",title or "未加载页面。")
                if screenshot:
                    screenshot.write_bytes(base64.b64decode(send("Page.captureScreenshot",format="png")["data"]))
                    return
            st.check(len(requests)==1,"未完整提交一次。")
            cfg=requests[0]
            st.check(cfg.get("flight")=="grouped" and cfg["spectrum"]=="custom" and cfg["plan"]["name"]=="双靶区 A"
                     and cfg["packets"]==((10**9+9744*50-1)//(9744*50))*50
                     and len(cfg["plan"]["spheres"])==7 and cfg["plan"]["revision"]==1
                     and cfg["point_targets"].count(0)==4 and cfg["point_targets"].count(1)==3
                     and len(cfg["plan"]["sampling"]["ranges_mm"])==3,"提交方案已改变。")
            print("PASS",width,cfg["plan"]["name"],cfg["plan_sha256"],flush=True)
        finally:
            service.shutdown()
            worker.join()
            app.layout_slices=None
            service.view.preview=None


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--width",type=int,default=1366)
    parser.add_argument("--screenshot",type=Path)
    parser.add_argument("--board",action="store_true",help="Capture the dashboard after saving the test plan")
    parser.add_argument("--screen",action="store_true",help="Capture direction comparison before applying a candidate")
    parser.add_argument("--height",type=int,default=950)
    parser.add_argument("--stream",action="store_true",help="Force large-volume slice streaming")
    args=parser.parse_args()
    if args.stream:layout_api.CACHE_BYTES=0
    with tempfile.TemporaryDirectory(prefix="lattice-editor-",ignore_cleanup_errors=True) as temp:
        run(os.environ["LATTICE_TEST_BROWSER"],Path(temp),args.width,args.screenshot,board=args.board,height=args.height,screen=args.screen)
