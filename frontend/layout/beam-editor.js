'use strict';
(()=>{
const $=name=>document.getElementById('lp'+name);
const {wrap,span,parseWeights,catalog,direction,frame,discrete}=BeamPaths;
const short=x=>Number(x.toFixed(4));
const part=(box,key)=>box.querySelector('[data-part="'+key+'"]');
const all=()=>Array.from($('Arcs').children);
const band=h=>['XZ',0,360,-h,h,1];
function element(name,text,cls){
  const el=document.createElement(name);
  if(text!=null)el.textContent=text;
  if(cls)el.className=cls;
  return el;
}
function row(parent,i,r,profile,tilt,count){
  const box=element('fieldset',null,'lp-cols');
  box.append(element('legend','弧 '+(i+1)));
  function field(key,title,v,options,root=box){
    const label=element('label',title);
    const el=element(options?'select':'input');el.dataset.part=key;
    if(options)for(const [id,text] of options)el.add(new Option(text,id));
    else if(key==='weights'){
      label.className='lp-weight';el.type='text';el.placeholder='均匀　例 1 2 0 1';el.maxLength=480;
    }else{
      el.type='number';el.step='any';el.required=true;
      if(key===5)el.min=0;
      else{const max=[3,4,'tilt'].includes(key)?90:360;el.min=-max;el.max=max;}
    }
    el.value=v;label.append(el);root.append(label);
    return el;
  }
  field(0,'旋转平面',r[0],['XZ','XY','YZ'].map(a=>[a,a]));
  field(5,'该弧总权重',r[5]);
  field('extent','路径',Math.abs(r[2])===360?'full':'partial',[['full','整弧 360°'],['partial','部分弧']]);
  field('sign','方向',r[2]<0?-1:1,[[1,'正转 ＋'],[-1,'反转 −']]);
  field(1,'起始角 °',r[1]);
  field(2,'终止角 °',short(wrap(r[1]+r[2])));
  // Keep the original signed span if no angle field was touched. In
  // particular a round-trip must not perturb old floating-point values.
  box.savedSpan=r[2];
  const weights=field('weights','分段强度',profile.join(' '));
  weights.parentElement.append(element('div',null,'lp-bars'));
  const more=element('details');
  more.append(element('summary','斜面与仰角'));
  const pairs=element('div',null,'lp-cols');more.append(pairs);
  field('tilt','平面倾角 °',tilt[0],null,pairs);
  field('heading','倾斜方位 °',tilt[1],null,pairs);
  field(3,'仰角下限 °',r[3],null,pairs);
  field(4,'仰角上限 °',r[4],null,pairs);
  more.open=!!(tilt[0]||tilt[1]||r[3]||r[4]);box.append(more);
  const meta=element('div',null,'lp-row lp-arc-meta');
  meta.append(element('output'));
  if(count>1){
    const drop=element('button','移除弧 '+(i+1));
    drop.type='button';drop.dataset.removeArc=i;meta.append(drop);
  }
  box.append(meta);parent.append(box);
}
function load(arcs,profiles=[],tilts=[]){
  const root=$('Arcs');
  root.replaceChildren();
  arcs.forEach((r,i)=>row(root,i,r,profiles[i]||[],tilts[i]||[0,0],arcs.length));
  $('AddArc').disabled=arcs.length>=32;
  $('ArcPick').hidden=arcs.length<=3;
  $('EditArc').replaceChildren(...arcs.map((r,i)=>new Option('编辑弧 '+(i+1)+' / '+arcs.length+' · '+r[0],i)));
  page(0);
  summary();
}
function page(index){
  const boxes=all();
  $('EditArc').selectedIndex=index;
  boxes.forEach((el,i)=>{el.hidden=boxes.length>3&&i!==index;});
  if($('TraceArc').length===boxes.length)$('TraceArc').selectedIndex=index;
}
function arc(box){
  const value=key=>part(box,key).valueAsNumber;
  const full=part(box,'extent').value==='full';
  const start=value(1),end=value(2),sign=Number(part(box,'sign').value);
  const sweep=box.savedSpan??span(start,end,sign,full);
  return [part(box,0).value,start,sweep,value(3),value(4),value(5)];
}
function read(){
  const boxes=all(),arcs=boxes.map(arc);
  const angular_weights=boxes.map((box,i)=>{
    try{return parseWeights(part(box,'weights').value);}
    catch(e){throw Error('弧 '+(i+1)+' · '+e.message);}
  });
  const tilts=boxes.map(box=>['tilt','heading'].map(k=>part(box,k).valueAsNumber));
  for(const [i,r] of arcs.entries()){
    const end=part(boxes[i],2);
    if(!r.slice(1).every(Number.isFinite)||!tilts[i].every(Number.isFinite)||
        Math.abs(r[1])>360||(!end.disabled&&Math.abs(end.valueAsNumber)>360)||
        r[3]<-90||r[4]>90||r[3]>r[4]||r[5]<=0||
        Math.abs(tilts[i][0])>90||Math.abs(tilts[i][1])>360)
      throw Error('请核对弧 '+(i+1)+' 的角度范围与权重。');
    if(!r[2])throw Error('弧 '+(i+1)+' 起止角相同，请选整弧或修改终止角。');
  }
  if(angular_weights.reduce((n,r)=>n+(r.length?r.filter(v=>v>0).length:1),0)>32)
    throw Error('所有弧合计最多 32 个非零强度区间。');
  return {arcs,...(angular_weights.some(r=>r.length)?{angular_weights}:{}),
    ...(tilts.some(r=>r[0]||r[1])?{tilts}:{})};
}
function summary(){
  const boxes=all(),arcs=boxes.map(arc),sum=arcs.reduce((s,r)=>s+r[5],0);
  const ok=sum>0&&Number.isFinite(sum)&&arcs.every(r=>r[5]>0);
  const shares=arcs.map(r=>short(+(r[5]*100/sum).toFixed(1))+'%');
  $('Shares').textContent=ok?(arcs.length>3?arcs.length+' 弧 · '+
    (new Set(shares).size===1?'每弧 '+shares[0]:'分弧权重'):shares.join(' / ')):'请填写正权重';
  boxes.forEach((box,i)=>{
    const r=arcs[i],el=part(box,'weights'),bars=box.querySelector('.lp-bars'),end=part(box,2);
    end.disabled=part(box,'extent').value==='full';
    if(end.disabled&&Number.isFinite(r[1]))end.value=short(wrap(r[1]));
    let values=[];
    try{values=parseWeights(el.value);el.removeAttribute('aria-invalid');}
    catch{el.setAttribute('aria-invalid','true');}
    bars.hidden=!values.length;bars.replaceChildren();
    const max=Math.max(...values),total=values.reduce((s,x)=>s+x,0);
    for(const [j,x] of values.entries()){
      const bar=element('i');
      bar.dataset.muted=String(!x);bar.style.height=100*x/max+'%';
      bar.title=short(wrap(r[1]+r[2]*j/values.length))+'° → '+
        short(wrap(r[1]+r[2]*(j+1)/values.length))+'° · 弧内 '+short(x*100/total)+'%';
      bars.append(bar);
    }
    box.querySelector('output').textContent=(r[2]?((r[2]>0?'+':'')+short(r[2])+'°'):'核对起止角')+
      (ok?' · '+short(r[5]*100/sum)+'% 光子':'');
  });
  for(const el of $('QuickArcs').children){
    const simple=arcs.length===1&&!part(boxes[0],'weights').value.trim()&&!+part(boxes[0],'tilt').value;
    el.setAttribute('aria-pressed',String(simple&&JSON.stringify(arcs[0])===JSON.stringify(band(+el.dataset.band))));
  }
}
function edit(node){
  const box=node.closest('fieldset');
  if(!box||!['1','2','extent','sign'].includes(node.dataset.part))return;
  delete box.savedSpan;
  if(node.dataset.part==='extent'&&node.value==='partial'){
    const a=part(box,1).valueAsNumber;
    part(box,2).value=Number.isFinite(a)?short(wrap(a+180)):'';
  }
}
function modify(button){
  if(button.dataset.band!==undefined){load([band(+button.dataset.band)]);return true;}
  if(button.id!=='lpAddArc'&&button.dataset.removeArc===undefined)return false;
  const boxes=all();
  const keep=boxes.filter((_,i)=>i!==Number(button.dataset.removeArc));
  const arcs=keep.map(arc),profiles=keep.map(box=>part(box,'weights').value);
  const tilts=keep.map(box=>['tilt','heading'].map(k=>part(box,k).valueAsNumber));
  if(button.id==='lpAddArc')arcs.push(['XY',0,360,0,0,1]);
  if(!arcs.length||arcs.length>32)return false;
  const selected=$('EditArc').selectedIndex;
  load(arcs,[],tilts);
  profiles.forEach((v,i)=>{part($('Arcs').children[i],'weights').value=v;});
  page(button.id==='lpAddArc'?arcs.length-1:Math.min(selected,arcs.length-1));
  summary();return true;
}
function trace(beam,index,step){
  if(beam.mode!=='sweep'){
    const list=discrete(beam);
    const j=Math.min(list.length-1,Math.floor(step*list.length+1e-10)),r=list[j];
    if(!r||!r.d.every(Number.isFinite))throw Error('请核对方向。');
    return {list,d:r.d,j,on:true,label:(j+1)+' / '+list.length+(r.az===undefined?'':' · '+short(wrap(r.az))+'°')};
  }
  const [plane,start,sweep,lo,hi]=beam.arcs[index],basis=frame(plane,beam.tilts?.[index]);
  const profile=beam.angular_weights?.[index]||[],u=Math.sin(lo*Math.PI/180),v=Math.sin(hi*Math.PI/180);
  const angle=start+sweep*step;
  const on=!profile.length||profile[Math.min(profile.length-1,Math.floor(step*profile.length))]>0;
  const tilt=beam.tilts?.[index]?.[0],extra=tilt?' · 倾 '+Number(tilt.toFixed(1))+'°':'';
  const others=$('TraceAll').checked?BeamPaths.expand(beam).filter(r=>r.i!==index):[];
  return {d:direction(basis,angle,(u+v)*.5),basis,profile,start,sweep,u,v,on,others,
    label:plane+' '+short(wrap(angle))+'°'+(on?extra:' · 停束')};
}

// The screen operates on the live unsaved editor state. Only the selected
// path descriptor can be handed back, never a replacement plan or a launch.
function comparison({on,apply}){
  const panel=$('Compare'),owners=$('CompareOwner'),allPaths=$('CompareAll'),rows=$('CompareRows');
  const names=new Map(catalog.map(([id,title])=>[id,title]));
  const label=id=>{
    if(id==='xz24')return '24 向 XZ · 基准';
    if(id==='current')return '自定义路径';
    if(id.startsWith('orthogonal-'))return '三正交 · '+id.slice(-3).split('').join('∶');
    if(id.startsWith('six-'))return '六斜弧 · '+id.slice(-2).split('').join('∶');
    return names.get(id)||id;
  };
  const fmt=(x,d=3)=>x==null?'—':x.toFixed(d);
  const pct=x=>Math.abs(x)<.0005?'持平':(x>0?'+':'')+fmt(100*x,1)+'%';
  const stat=(row,i=+owners.value)=>row.targets.find(t=>t.owner===i);
  let data,selected,baseline,top;
  function detail(){
    const active=data.paths.find(p=>p.id===selected);
    const box=$('CompareDetail');
    box.replaceChildren();
    for(const tr of rows.children){
      const radio=tr.querySelector('input');
      radio.checked=radio.value===selected;
      tr.dataset.picked=String(radio.checked);
    }
    const current=selected===data.current;
    $('CompareApply').disabled=!active||current;
    $('CompareChoice').textContent=active?(current?'当前路径':label(selected)+' · 仅更改射束方向'):'请选择一条路径';
    if(!active)return;
    const s=stat(active);
    const group=element('div',null,'lp-direction-values');
    group.append(element('strong','中点比中位数'));
    for(const k of ['X','Y','Z','oblique']){
      const r=s.directions[k];
      if(r)group.append(element('span',(k==='oblique'?'斜向':k)+' '+fmt(r.mid_over_core)+' · '+r.count+' 对'));
    }
    if(!s.neighbours)group.append(element('span','无同靶区近邻'));
    else if(s.direction_gap==null)group.append(element('span','仅一组方向，无法比较方向差'));
    box.append(group);
    if(active.targets.length>1){
      const others=element('div',null,'lp-screen-others');
      for(const item of active.targets){
        if(item===s)continue;
        const ref=stat(baseline,item.owner);
        const node=element('button',owners.options[item.owner].dataset.name+'　核心 '+
          pct(item.core_p10/ref.core_p10-1)+' · 方向差 '+fmt(item.direction_gap));
        node.type='button';node.dataset.owner=item.owner;
        others.append(node);
      }
      box.append(others);
    }
  }
  function draw(){
    const base=stat(baseline);
    const visible=allPaths.checked?[...new Set([...top,...data.paths])]:top;
    if(!visible.some(r=>r.id===selected))selected=data.current;
    rows.replaceChildren();
    for(const row of visible){
      const target=stat(row),delta=target.core_p10/base.core_p10-1;
      const tr=element('tr'),th=element('th'),line=element('label'),radio=element('input');
      th.scope='row';tr.dataset.path=row.id;
      radio.type='radio';radio.name='lpScreenPath';radio.value=row.id;
      line.append(radio,element('span',label(row.id)));
      if(row.id===data.current)line.append(element('small','当前'));
      else if(row!==baseline&&data.selected.includes(row.id))line.append(element('small','入选'));
      th.append(line);
      tr.append(th,element('td',fmt(100*target.core_p10,2)+'%'),
        element('td',row===baseline?'—':pct(delta),delta<-.0005?'lp-loss':delta>.0005?'lp-gain':''),
        element('td',fmt(target.direction_gap)),element('td',fmt(target.mid_over_core_p90)),
        element('td',target.neighbours?target.empty_midpoints+' / '+target.neighbours:'—'));
      rows.append(tr);
    }
    detail();
  }
  on(owners,'change',draw);
  on(allPaths,'change',draw);
  on(rows,'change',ev=>{selected=ev.target.value;detail();});
  on(rows,'click',ev=>{
    if(ev.target.closest('label'))return;
    const radio=ev.target.closest('tr')?.querySelector('input');
    if(radio){radio.focus();radio.click();}
  });
  on($('CompareDetail'),'click',ev=>{
    const owner=ev.target.closest('button')?.dataset.owner;
    if(owner!==undefined){owners.value=owner;draw();owners.focus();}
  });
  for(const id of ['CompareClose','CompareBack'])on($(id),'click',()=>panel.close());
  on($('CompareApply'),'click',()=>{
    const item=data?.paths.find(row=>row.id===selected);
    if(!item||selected===data.current)return;
    panel.close();apply(item.path,label(item.id));
  });
  on(panel,'close',()=>{
    if(panel.open)return;
    rows.replaceChildren();owners.replaceChildren();$('CompareDetail').replaceChildren();
    data=selected=baseline=top=null;
    $('Screen').focus();
  });
  return (result,targets,owner)=>{
    data=result;selected=data.current;
    const paths=new Map(data.paths.map(r=>[r.id,r]));
    baseline=paths.get('xz24');
    top=[...new Set([data.current,'xz24','orthogonal','even30',...data.selected])]
      .map(id=>paths.get(id)).filter(Boolean);
    owners.replaceChildren(...targets.map(({name},i)=>{
      const r=stat(baseline,i);
      const opt=new Option(name+(r?' · '+r.cores+' 球 / '+r.neighbours+' 对':' · 暂无球'),i);
      opt.dataset.name=name;opt.disabled=!r;
      return opt;
    }));
    owners.value=stat(baseline,owner)?owner:baseline.targets[0].owner;
    allPaths.checked=false;
    $('CompareHelp').open=false;
    $('CompareCount').textContent='全部 '+data.paths.length+' 条';
    const diam=[...new Set(data.beam_mm.map(short))].join('–');
    $('CompareMeta').textContent='束径 '+diam+' mm · '+(data.full?'全域':'局部')+'计分';
    $('CompareGrid').textContent='计分间距 '+data.spacing.map(short).join(' × ')+' mm · '+
      data.samples.toLocaleString('zh-CN')+' 个取样格中心。保留各球束径及相对光子权重。';
    const warnings=[data.note,data.missing.length?'已排除 '+data.missing.length+' 条有球核未命中的路径。':''];
    if(!stat(baseline,owner))warnings.push('当前靶区未布球，正显示有球的靶区。');
    $('CompareWarning').textContent=warnings.filter(Boolean).join(' ');
    $('CompareWarning').hidden=!$('CompareWarning').textContent;
    draw();
    panel.showModal();
    panel.querySelector('.dialog-body').scrollTop=0;
    panel.querySelector('.lp-screen-scroll').scrollTop=0;
  };
}
function connect({on,state,beam,redraw,apply}){
  const sel=$('TraceArc'),at=$('TraceAt'),play=$('TracePlay'),vis=$('PathVisible'),choice=$('PathPreset');
  choice.replaceChildren(new Option('选择路径模板…',''),...catalog.map(([id,title])=>new Option(title,id)));
  $('UsePath').disabled=true;
  on(choice,'change',()=>{$('UsePath').disabled=!choice.value;});
  vis.checked=true;$('TraceAll').checked=true;at.value='0';sel.replaceChildren();
  let timer;
  function stop(){clearInterval(timer);timer=null;play.textContent='回放';}
  function sync(){
    const active=vis.checked&&!$('Mode').closest('section').hidden;
    $('Trace').hidden=!active;state.trace=null;
    if(!active||!state.plan){stop();redraw();return;}
    try{
      const b=beam(),n=b.arcs?.length||0;
      if(sel.length!==n){
        sel.replaceChildren(...Array.from({length:n},(_,i)=>new Option('弧 '+(i+1),i)));
        if(n)sel.selectedIndex=$('EditArc').selectedIndex;
      }
      sel.hidden=$('OtherArcs').hidden=n<=1;
      const t=trace(b,+sel.value,+at.value/1000);
      $('TraceLabel').textContent=t.label;
      state.trace=t;
    }catch{stop();$('TraceLabel').textContent='请核对参数';}
    redraw();
  }
  on($('UsePath'),'click',()=>{
    const selected=catalog.find(([id])=>id===choice.value);
    if(!selected)return;
    stop();at.value=0;sel.selectedIndex=0;
    apply(selected[2]);sync();
  });
  on(at,'input',()=>{stop();sync();});
  const move=index=>{stop();at.value=0;page(index);sync();};
  on(sel,'change',()=>move(sel.selectedIndex));
  on($('EditArc'),'change',()=>move($('EditArc').selectedIndex));
  for(const [id,d] of [['ArcPrev',-1],['ArcNext',1]])on($(id),'click',()=>{
    const field=$('EditArc');move((field.selectedIndex+field.length+d)%field.length);
  });
  on(vis,'change',sync);
  on($('TraceAll'),'change',sync);
  on(document,'visibilitychange',()=>{if(document.hidden)stop();});
  on(play,'click',()=>{
    if(timer){stop();return;}
    if(!state.trace)return;
    if(+at.value===1000)at.value=0;
    play.textContent='暂停';
    timer=setInterval(()=>{
      const n=state.trace?.list?.length;
      at.value=Math.min(1000,n?Math.ceil((state.trace.j+1)*1000/n):+at.value+8);
      sync();
      if(+at.value===1000)stop();
    },state.trace.list?Math.max(40,Math.min(260,7000/state.trace.list.length)):55);
  });
  return {sync,stop};
}
window.BeamEditor={load,read,edit,modify,summary,connect,band,comparison};
})();
