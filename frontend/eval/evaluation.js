'use strict';
// Evaluate a verified archive without rebinding the open planner. Closing the
// dialog releases the volume, its texture, all event handlers and pending reads.
(()=>{
const M=window.LmcEvalModel,U=window.LmcEvalLayout;
const num=(x,n=3)=>Number.isFinite(x)?String(Number(x.toFixed(n))):'—';
const dose=x=>Number.isFinite(x)?x===0?'0':String(Number(x.toPrecision(6))):'—';
const percent=x=>Number.isFinite(x)?(x!==0&&Math.abs(x)<.01?x.toExponential(2):num(x,2))+'%':'—';
const asInt=n=>n.toLocaleString('zh-CN');
const idPattern=/^\d{8}-\d{6}-[0-9a-f]{8}$/;
const slot=k=>({id:k.id,arm:k.arm});
const same=(a,b)=>!!a&&!!b&&a.id===b.id&&a.arm===b.arm&&a.digest===b.digest;
const key=k=>k.id+'/'+k.arm;
const date=k=>k.id.slice(4,6)+'/'+k.id.slice(6,8)+' '+k.id.slice(9,11)+':'+k.id.slice(11,13);
const stamp=c=>'#'+c.id.slice(-8)+' · '+(Number.isInteger(c.seed)?'种子 '+c.seed:'种子未记录');
const planName=c=>(c.plan||c.name||'导入球心')+(c.revision?' · v'+c.revision:'');
const origin=c=>(c.arm==='cpu'?'CPU · Geant4':'GPU')+(c.spectrum?' · '+c.spectrum.toUpperCase():'');
const caption=c=>[c.case.toUpperCase(),planName(c),origin(c),stamp(c),date(c)].join(' · ');
const colors=['#4ff2a2','#ff9c45','#fc7e9d','#6fcdf7','#ddd563','#bb9bff','#88d35a','#f39cff','#70ecdb'];
const dosed=s=>s.source==='A'||s.source==='B';
const fmtCase=st=>st.case.toUpperCase()+'  /  '+st.plan+(st.revision?' · v'+st.revision:'')+'  /  '+date(st)+' · '+st.arm.toUpperCase();
const hashPattern=/^#evaluate\/(\d{8}-\d{6}-[0-9a-f]{8})(?:\/(\d{1,5})-(\d{1,5})-(\d{1,5}))?$/;
let current;
async function request(body,signal,binary=false){
 const response=await fetch('api/evaluation',{method:'POST',headers:{'Content-Type':'application/json','X-Lattice':'1'},
   body:JSON.stringify(body),signal,cache:'no-store',credentials:'same-origin',redirect:'error'});
 const type=response.headers.get('Content-Type')||'';
 if(!response.ok||!binary){
   if(!type.startsWith('application/json'))throw Error('本机服务没有返回有效结果，请重新打开工作台。');
   const reply=await response.json();
   if(!response.ok||reply.error||!reply.ok)throw Error(reply.error||'归档校验失败。');
   if(binary)throw Error('未收到体素数据。');
   return reply;
 }
 if(type!=='application/octet-stream')throw Error('体素格式不正确。');
 return response.arrayBuffer();
}
async function read(study,op,signal,roi){
 const body={op,picks:[slot(study)],digest:study.digest};
 if(op==='mask')body.roi=roi;
 const buf=await request(body,signal,true),size=M.count(study.record.geometry.shape);
 const n=op==='mask'?Math.ceil(size/8):op==='ct'?size:M.count(study.shape);
 const Constructor=op==='mask'?Uint8Array:op==='ct'&&study.scan_type==='<i2'?Int16Array:Float32Array;
 if(n*Constructor.BYTES_PER_ELEMENT!==buf.byteLength)throw Error('体素数据长度不符，请重新打开。');
 return new Constructor(buf);
}
function open(opts={}){
 // Replacing an open bookmark aborts its outstanding requests before the new pick.
 if(current)current.end();
 const root=document.getElementById('evaluation'),title=document.title;
 const life=new AbortController(),signal=life.signal;
 root.className='';root.innerHTML=U.controls();
 const $=id=>document.getElementById('ev'+id);
 const all=q=>Array.from(root.querySelectorAll(q));
 const txt=(id,str)=>{if($(id).textContent!==String(str))$(id).textContent=str};
 const show=(id,on)=>{$(id).hidden=!on};
 const click=(id,fn)=>$(id).addEventListener('click',fn,{signal});
 const pressed=(e,b)=>e.setAttribute('aria-pressed',String(!!b));
 const put=(e,val)=>{if(String(val)!==e.value)e.value=String(val)};
 const ctl=k=>root.querySelector('[data-ev="'+k+'"]');
 const pairs=all('[data-ev]'),views=all('.ev-pane');
 let data=null,s=M.defaults(),catalog=[],loading,session=new AbortController(),rasters=new Map(),pending=new Map(),visible=new Set();
 let frameId=0,fast=false,keys={},sources=[],pathRows=[],optionMode='A',warningTimer=0;
 const planes=[0,1,2].map(i=>window.LmcPlanes.create($('Plane'+i),i,change));
 const analysis=window.LmcAnalysis.create($('Analysis'),change);
 const scene=window.LmcDoseScene.create($('Scene'),change,(label,reason,quick)=>{
   txt('Engine',label);txt('SceneEmpty',reason);show('SceneEmpty',!!reason);
   $('Scene').dataset.rendered=quick?'draft':'ready';
   if(!quick&&data)document.title='剂量评价 · '+asInt(data.studies[0].photons)+' 光子 · LatticeMC';
 });
 const obs=new ResizeObserver(()=>schedule());
 obs.observe($('Panes'));obs.observe($('Bar'));
 function alertUser(message,persist=false){
   clearTimeout(warningTimer);$('Alert').querySelector('span').textContent=message;show('Alert',true);
   if(!persist)warningTimer=setTimeout(()=>show('Alert',false),6500);
 }
 function fail(err){
   if(err?.name==='AbortError'||signal.aborted)return;
   alertUser(err instanceof RangeError?'本机可用内存不足，无法载入所选网格。':err.message||'读取失败，请重新选择。',true);
 }
 function end(){
   if(signal.aborted)return;
   life.abort();session.abort();loading?.abort();obs.disconnect();clearTimeout(warningTimer);cancelAnimationFrame(frameId);
   planes.forEach(p=>p.destroy());scene.destroy();analysis.destroy();data=null;rasters.clear();pending.clear();
   document.title=title;current=null;
   if(root.open)root.close();
   root.replaceChildren();
 }
 function busy(message,task){
   loading?.abort();const flow=loading=new AbortController();
   show('Alert',false);show('Loading',true);txt('Wait',message);$('Body').inert=true;$('Tool').inert=true;$('Catalog').inert=true;
   for(const a of all('#evTop a'))a.inert=true;
   const status=t=>{if(flow===loading)txt('Wait',t)};
   return Promise.resolve().then(()=>task(flow.signal,status)).catch(e=>{
     if(!flow.signal.aborted)fail(e);
   }).finally(()=>{
     if(flow!==loading||signal.aborted)return;
     loading=null;show('Loading',false);$('Body').inert=false;$('Tool').inert=!data;
     for(const a of all('#evTop a'))a.inert=false;
     $('Catalog').inert=false;
     if(data)selectOptions(data.studies);
     else{
       root.dataset.state='catalog';
       selectOptions([]);
       renderCatalog();
     }
   });
 }
 function cancel(){
   if(!data){end();return}
   loading?.abort();loading=null;show('Loading',false);$('Body').inert=false;$('Tool').inert=false;$('Catalog').inert=false;
   for(const a of all('#evTop a'))a.inert=false;
   selectOptions(data.studies);
 }
 function selectOptions(selected){
   function fill(select,choices,placeholder,chosen){
     select.replaceChildren();
     if(placeholder)select.add(new Option(placeholder,''));
     for(const c of choices){
       const option=new Option(caption(c),key(c));
       option.title=caption(c)+' · '+c.id+' · '+c.balls+' 球';
       select.add(option);
     }
     select.value=chosen?key(chosen):'';
     select.title=chosen?caption(chosen)+' · '+chosen.id:'';
     select.disabled=!choices.length;
   }
   const [a,b]=selected;
   fill($('A'),catalog,a?'':'选择已完成的 CT 结果',a);
   fill($('B'),catalog.filter(c=>a&&c.case===a.case&&key(c)!==key(a)),a?'添加同病例对照':'请先选择 A',b);
   if($('B').disabled&&a)$('B').options[0].textContent='无同病例对照';
 }
 function choose(){
   const a=catalog.find(c=>key(c)===$('A').value),b=catalog.find(c=>key(c)===$('B').value);
   if(!a)return;
   const picks=b&&b.case===a.case&&key(a)!==key(b)?[slot(a),slot(b)]:[slot(a)];
   load(picks);
 }
 async function load(picks,xyz){
   return busy('正在校验结果、病例与计分记录…',async (sig,status)=>{
     const info=await request({op:'open',picks},sig),[a,b]=info.studies,old=data?.studies||[];
     sig.throwIfAborted();
     if(!a||info.studies.length!==picks.length||info.studies.some((x,i)=>
       key(x)!==key(picks[i])||!idPattern.test(x.id)||x.case!==a.case||
       !catalog.some(c=>key(c)===key(x)&&c.case===x.case)||
       (x.record?.config?.case_id!=null&&x.record.config.case_id!==x.case)))
       throw Error('返回的结果编号与所选记录不一致。');
     const keep=same(a,old[0])&&data.case_digest===info.case_digest;
     const reuse=data&&data.case_digest===info.case_digest&&data.studies[0].case===a.case;
     const roi=keep?s.roi:(info.presets.find(r=>r.role==='target_union')||info.presets[0])?.index;
     status('正在加载原始 CT 与三维剂量…');
     // The server verifies both receipts before any previous buffers are reused.
     const scan=reuse?data.scan:await read(a,'ct',sig);
     for(const f of info.studies){
       const match=old.find(v=>same(v,f));
       f.values=match?match.values:await read(f,'dose',sig);
     }
     const mask=roi==null?null:keep&&rasters.has(roi)?rasters.get(roi):await read(a,'mask',sig,roi);
     sig.throwIfAborted();
     const next=M.init(info,scan);
     next.outliers=window.LmcAnalysis.outliers;
     if(keep&&data.field('rse'))next.attach('rse',data.field('rse').values);
     session.abort();session=new AbortController();pending=new Map();
     if(!keep){rasters=new Map();visible=new Set();if(mask)visible.add(roi)}
     if(mask)rasters.set(roi,mask);
     analysis.draw(null,null);planes.forEach(v=>v.draw(null,null));
     data=next;
     if(!keep){
       const g=info.geometry,pts=a.record.config.points,initial=pts.length?
         pts.reduce((sum,p)=>M.plus(sum,p),[0,0,0]).map(v=>v/pts.length):a.axes.map(x=>x[Math.floor(x.length/2)]);
       const indices=xyz&&xyz.every((i,j)=>i>=0&&i<g.shape[j])?xyz:M.ctIndex(g,initial);
       s={...M.defaults(),roi,p:M.ctPoint(g,indices),ref:a.max||1,collapsed:innerHeight<610};
       s.focus=targetFocus();
       optionMode='A';$('Find').value='';$('Role').value='';root.classList.remove('ev-expanded');
     }else{
       if(optionMode==='B'&&!b)optionMode='A';
       s={...s,source:'A',ball:-1,pair:-1,beamOn:false,ray:null,drawing:false,line:s.line.length===2?s.line:[],paint:s.paint+1};
       s.ref=reference(optionMode);
     }
     keys={};sources=info.studies;selectOptions(sources);buildRois();buildLevels();refreshMasks();prepareStudy();
     show('Manual',false);root.dataset.record=a.id;root.dataset.state='ready';
     $('CatalogRows').replaceChildren();
     $('Settings').inert=false;$('Middle').inert=false;$('Lattice').inert=false;
     $('Scene').dataset.rendered='loading';
     if(innerWidth<=820)$('Body').scrollLeft=$('Middle').offsetLeft;
     if(xyz&&!xyz.every((i,j)=>i>=0&&i<gSize(j)))alertUser('书签层号超出 CT，已定位到方案中心。');
     schedule();
   });
 }
 function gSize(j){return data.geometry.shape[j]}
 function targetFocus(){
   const st=M.doseStudy(data,s),points=st.record.config.points;
   if(!points.length)return null;
   const box=[0,1,2].map(j=>points.reduce(([a,b],p)=>[Math.min(a,p[j]),Math.max(b,p[j])],[Infinity,-Infinity]));
   const margin=Math.max(37,...st.balls.map(b=>b.radius_mm+16));
   return {stamp:(s.focus?.stamp||0)+1,center:box.map(([a,b])=>(a+b)/2),span:box.map(([a,b])=>b-a+2*margin)};
 }
 function renderCatalog(){
   const term=$('CatalogFind').value.trim().toLowerCase();
   const rows=document.createDocumentFragment();
   let count=0;
   for(const c of catalog){
     const label=caption(c);
     if(term&&!(label+' '+c.id).toLowerCase().includes(term))continue;
     const row=document.createElement('button');
     row.type='button';row.dataset.id=c.id;row.dataset.arm=c.arm;row.title=c.id;
     const primary=c.case===opts.caseId;
     const fields=[c.case.toUpperCase()+(primary?' · 当前':''),planName(c),origin(c),stamp(c),date(c)];
     for(const [i,value] of fields.entries()){
       const cell=document.createElement(i===0?'strong':'span');
       cell.textContent=value;row.append(cell);
     }
     rows.append(row);count++;
   }
   $('CatalogRows').replaceChildren(rows);
   const currentCase=opts.caseId&&catalog.some(c=>c.case===opts.caseId);
   txt('CatalogNote',!catalog.length?'暂无已完成的 CT 剂量结果。':!count?'没有匹配的结果。':
     opts.caseId&&!currentCase?'当前病例尚无已完成的剂量，以下为其他病例的结果。':
     currentCase&&!term?'当前病例排在前面。共 '+count+' 项。':'共 '+count+' 项。');
 }
 function list(options={}){
   return busy('读取已完成的 CT 结果…',async sig=>{
     const reply=await request({op:'list'},sig);sig.throwIfAborted();
     const updated=reply.studies.filter(a=>idPattern.test(a.id))
       .sort((a,b)=>Number(b.case===opts.caseId)-Number(a.case===opts.caseId)||b.id.localeCompare(a.id))
       .flatMap(a=>a.arms.map(arm=>({...a,arm,plan:a.name})));
     // A refresh must not detach the visible data from its selected A/B rows.
     if(data&&data.studies.some(st=>!updated.some(c=>key(c)===key(st)&&c.case===st.case))){
       alertUser('已打开的记录不在最新目录中，仍显示原结果。请返回工作台重新选择。',true);
       return;
     }
     catalog=updated;
     if(data||options.catalogOnly||!Object.hasOwn(options,'id'))return;
     const k=catalog.find(c=>c.id===options.id&&(!options.caseId||c.case===options.caseId)&&
       (!options.arm||c.arm===options.arm));
     if(k){
       await load([slot(k)],options.xyz);
       return;
     }
     alertUser('指定的 CT 剂量结果不可用，请重新选择。',true);
   });
 }
 function reference(mode){
   const [a,b]=data.studies;
   return (mode==='common'?Math.max(a.max,b?.max||0):mode==='B'?b?.max:mode==='custom'?s.ref:a.max)||a.max||1;
 }
 function prepareStudy(){
   const st=M.doseStudy(data,s);
   pathRows=M.paths(st);
   $('Ball').replaceChildren(new Option('定位晶格球','-1'));
   st.record.config.points.forEach((_,i)=>$('Ball').add(new Option('晶格球 '+String(i+1).padStart(2,'0'),i)));
   $('Path').replaceChildren(...pathRows.map((v,i)=>new Option(v.title,i)));
   const have=!!st.record.config.points.length;
   $('Ball').disabled=!have;$('Focus').disabled=!have;
   for(const k of ['beamOn','showPairs','showBalls','showShells','show3DBalls','showPeaks','showIssues'])ctl(k).disabled=!have;
   ctl('beamOn').disabled||=!pathRows.length;
   txt('BallCount',st.record.config.points.length+' 球');
   txt('CaseTop',fmtCase(st));txt('Plan',st.plan+(st.revision?' · v'+st.revision:'')+' · '+st.arm.toUpperCase());
   $('Plan').title=st.id;txt('Photons',asInt(st.photons)+' 光子 · '+st.blocks+' 批');
   txt('Origin',stamp(st));$('Origin').title=caption(st)+' · '+st.id;
   const spacing=st.spacing_mm.map(x=>num(x,4)).join(' × ')+' mm';
   txt('Grid',spacing);$('Grid').title=st.shape.join(' × ')+' 体素 · '+st.spacing_mm.join(' × ')+' mm';
   $('Report').href='results/'+st.id+'/report.html';
   $('Export').href='results/'+st.id+'/dose.npz';$('Export').download='dose-'+st.id+'.npz';
   // Keep the historical link for the primary arm. A paired job can also
   // expose a different dose under the same ID, so name that arm explicitly.
   const primary=catalog.find(c=>c.id===st.id);
   $('Compare').href='review.html#'+st.id+(primary?.arm===st.arm?'':'/'+st.arm);
   $('RefMode').querySelectorAll('option').forEach(o=>o.disabled=!sources[1]&&['B','common'].includes(o.value));
   for(const e of all('[data-source]')){
     const src=e.dataset.source;
     e.disabled=src==='B'?!sources[1]:src==='delta'?!sources[1]||!data.same_grid:src==='rse'?!canRse():false;
     if(src==='delta')e.title=e.disabled?'需要同一病例、相同剂量网格和单位的 B 结果':'B 减 A，同一坐标与单位';
   }
   $('Error').disabled=!canRse();
   const g=data.geometry;
   const max=Math.ceil(2*Math.hypot(...g.half_mm));
   ctl('offset').min=-max;ctl('offset').max=max;
   keys.rois=null;
 }
 function canRse(){return sources[0].storage!=='compact'&&sources[0].blocks>1&&sources[0].record.cost.stored_cells>0}
 function rse(switchTo){
   if(!canRse())return;
   if(data.field('rse')){if(switchTo)source('rse');return}
   busy('读取 A 的 '+asInt(sources[0].blocks)+' 批体素，计算相对标准误…',async sig=>{
     const values=await read(sources[0],'rse',sig);
     sig.throwIfAborted();data.attach('rse',values);
     if(switchTo)source('rse');else schedule();
   });
 }
 function source(src){
   if(src==='rse'&&!data.field('rse')){rse(true);return}
   if(src==='delta'&&!data.field(src)){
     const model=data;
     if(model.large())return busy('正在逐块计算 B − A 差图…',async sig=>{
       await model.differenceAsync(sig);
       if(!sig.aborted&&model===data)source(src);
     });
     try{model.difference()}catch(e){fail(e);return}
   }
   if(!data.field(src))return;
   const reset=(src==='B')!==(s.source==='B');
   change({source:src,...(reset?{pair:-1,ball:-1,beamOn:false,sector:0}:{}),
       mode:src==='delta'||src==='rse'?'mip':s.mode});
   if(src!=='delta')data.releaseDifference();
   if(reset){prepareStudy();if(s.focus)change({focus:targetFocus()})}
 }

 function refreshMasks(){
   data.selectedBits=rasters.get(s.roi)||null;
   data.overlays=data.presets.flatMap((r,i)=>visible.has(r.index)&&rasters.has(r.index)?
     [{bits:rasters.get(r.index),index:r.index,color:colors[i%colors.length]}]:[]);
   for(const index of rasters.keys()){
     if(rasters.size>8&&!visible.has(index)&&s.roi!==index)rasters.delete(index);
   }
   keys.rois=null;schedule();
 }
 async function mask(index){
   if(index==null||rasters.has(index)||pending.has(index))return;
   const sig=session.signal;pending.set(index,true);keys.rois=null;schedule();
   try{
     const bits=await read(sources[0],'mask',sig,index);
     sig.throwIfAborted();rasters.set(index,bits);
   }catch(e){
     if(!sig.aborted){visible.delete(index);fail(e)}
   }finally{if(!sig.aborted){pending.delete(index);refreshMasks()}}
 }
 function buildRois(){
   const rows=$('Rois');rows.replaceChildren();
   for(const [i,r] of data.presets.entries()){
     const row=document.createElement('div'),toggle=document.createElement('input'),btn=document.createElement('button');
     row.className='ev-roi';row.dataset.roi=r.index;
     toggle.type='checkbox';toggle.setAttribute('aria-label','显示 '+r.label);
     toggle.onchange=()=>{
       if(toggle.checked){visible.add(r.index);mask(r.index)}else visible.delete(r.index);
       refreshMasks();
     };
     btn.type='button';btn.title=r.label+' · 选为分析结构';
     const swatch=document.createElement('i'),name=document.createElement('span');
     swatch.style.background=colors[i%colors.length];name.textContent=r.label;
     btn.append(swatch,name);btn.onclick=()=>change({roi:r.index,tab:'dvh',collapsed:false});
     row.append(toggle,btn,document.createElement('small'));rows.append(row);
   }
   rows.append(document.createElement('p'));rows.lastChild.textContent='没有匹配的结构';
   keys.rois=null;
 }
 function showRois(){
   const query=$('Find').value.trim().toLowerCase(),role=$('Role').value;
   const hash=[s.roi,s.source,s.ref,query,role].join('|');
   if(keys.rois===hash)return;
   keys.rois=hash;let n=0;
   const rois=$('Rois').children;
   data.presets.forEach((r,i)=>{
     const row=rois[i],item=r.items[s.source==='B'?1:0],v=item.values?.mean;
     row.hidden=!(r.label.toLowerCase().includes(query)&&(!role||(role==='target')===(r.role!=='OAR')));
     n+=Number(!row.hidden);
     row.classList.toggle('active',r.index===s.roi);row.firstChild.checked=visible.has(r.index);
     const out=row.lastChild,partial=item.state==='partial';
     out.textContent=pending.has(r.index)?'…':Number.isFinite(v)?(partial?'*':'')+num(100*v/s.ref,2):'—';
     out.title=(partial?'局部覆盖 · ':'')+'均值 '+dose(v)+' µGy / 10⁶';
     if(r.index===s.roi)txt('HotRoi','范围 · '+r.label);
   });
   $('Rois').lastChild.hidden=!!n;
   txt('RoiUnit',(s.source==='B'?'B':'A')+' 均值 %');
   $('RoiNav').querySelectorAll('button').forEach(el=>el.disabled=!data.selectedBits);
   $('ClearRoi').disabled=!visible.size;
 }
 function buildLevels(){
   const list=$('LevelsList');list.replaceChildren();
   for(const [i,l] of s.levels.entries()){
     const row=document.createElement('div');row.className='ev-level';
     row.innerHTML='<input type="checkbox"><input type="color"><input type="number" min="0.01" max="1000" step="any">'+
      '<label><input type="range" min="0.01" max="1" step="0.01"><output></output></label>';
     const [on,sw,v,a]=row.querySelectorAll('input'),out=row.querySelector('output');
     on.checked=l.on;sw.value=l.color;v.value=l.pct;a.value=l.alpha;out.textContent=percent(100*l.alpha);
     for(const [j,t] of ['显示','颜色','相对剂量 %','三维面不透明度'].entries()){
       const q=row.querySelectorAll('input')[j];q.setAttribute('aria-label','等级 '+(i+1)+' · '+t);
       q.title=t;
     }
     const patch=(fields,quick=false)=>{
       const levels=s.levels.map((item,k)=>k===i?{...item,...fields}:item);
       change({levels},quick);
     };
     on.onchange=()=>patch({on:on.checked});
     sw.oninput=()=>patch({color:sw.value},true);
     a.oninput=()=>{out.textContent=percent(100*a.valueAsNumber);patch({alpha:a.valueAsNumber},true)};
     v.onchange=()=>{
       const pct=v.valueAsNumber;
       if(!v.checkValidity()||!Number.isFinite(pct)||s.levels.some((k,j)=>j!==i&&Math.abs(k.pct-pct)<1e-8)){
         v.value=s.levels[i].pct;alertUser('等级须在 0.01% 至 1000% 之间且不能重复。');return;
       }
       change({levels:s.levels.map((l,j)=>j===i?{...l,pct}:l).sort((a,b)=>b.pct-a.pct)});buildLevels();
     };
     list.append(row);
   }
 }
 function change(patch,quick=false){
   if(!data||signal.aborted)return;
   if('roi' in patch){
     visible.add(patch.roi);mask(patch.roi);
   }
   if('p' in patch){
     if(!patch.p?.every(Number.isFinite))return;
     patch.p=patch.p.map((x,i)=>M.clamp(x,-data.geometry.half_mm[i],data.geometry.half_mm[i]-1e-7));
   }
   if(patch.collapsed)patch.large=false;
   if(patch.large||patch.drawing)patch.collapsed=false;
   if(patch.beamOn&&s.ball<0&&patch.ball==null){patch.ball=0;patch.pair=-1}
   if(patch.ball<0)patch.beamOn=false;
   const recolor=['source','style','cut','upper','ref','sqrt','levels','rseMax','diffMax','diffCut',
                   'hideUpper','bandWidth','cold','hot'].some(k=>k in patch);
   s={...s,...patch,paint:s.paint+Number(recolor)};
   s.ray=M.ray(M.doseStudy(data,s),s,pathRows);
   if('roi' in patch)refreshMasks();
   schedule(quick);
 }
 function schedule(quick=false){
   if(signal.aborted||!data)return;
   fast=quick;
   if(!frameId)frameId=requestAnimationFrame(()=>{
     frameId=0;
     if(signal.aborted||!data)return;
     try{draw(fast)}catch(e){fail(e);throw e}
   });
 }
 function syncControls(){
   const isDose=dosed(s),study=M.doseStudy(data,s);
   for(const el of pairs){
     const v=s[el.dataset.ev];
     if(el.type==='checkbox')el.checked=!!v;
     else if(document.activeElement!==el||el.type==='range'||el.tagName==='SELECT')put(el,v);
   }
   const win=s.ww+','+s.wl;
   put($('Window'),[...$('Window').options].some(o=>o.value===win)?win:'custom');
   for(const el of all('[data-source]'))pressed(el,el.dataset.source===s.source);
   for(const el of all('[data-min]'))pressed(el,+el.dataset.min===s.cut&&s.upper===100);
   pressed($('Low'),s.cut===0&&s.upper===10&&s.style==='wash');
   for(const el of all('#evTool select,#evTool input[type=number]'))el.disabled=!s.ct;
   put($('Ball'),s.ball);put($('Path'),s.sector);
   pressed($('Draw'),s.drawing);pressed($('ClipQuick'),s.clip!=='none');
   pressed($('Expand'),root.classList.contains('ev-expanded'));
   $('Draw').title=s.drawing?'取消绘制':'从任一切面点选两个位置';
   const r=s.ray,path=pathRows[s.sector];
   show('Beam',!!r);
   if(r){
     show('Azimuth',!path.d);show('Elevation',!path.d&&path.lo!==path.hi);
     $('Azimuth').querySelector('output').textContent=num(r.az,1)+'°';
     $('Elevation').querySelector('output').textContent=num(r.el,1)+'°';
     txt('BeamNote','束径 '+num(2*r.radius,2)+' mm · 几何轴，显示总剂量');
   }
   show('MarkKey',s.showPeaks||s.showIssues);
   show('DoseOnly',isDose);show('DiffOnly',s.source==='delta');show('RseOnly',s.source==='rse');
   show('Scale',isDose);show('Hot',s.style==='hotcold');show('Band',s.style==='bands');
   show('IsoConfig',s.mode==='iso');show('CloudConfig',s.mode==='cloud');show('Oblique',s.clip==='oblique');
   $('Mode').querySelector('[value=iso]').disabled=!isDose;
   $('Reverse').disabled=s.clip==='none';
   ctl('isolines').disabled=s.style==='lines';ctl('sqrt').disabled=s.style!=='wash'&&s.mode==='iso';
   txt('Levels',s.levels.every(l=>l.on)?'全关':'全选');
   txt('Opacity',percent(s.opacity*100));txt('Density',num(s.density,1));
   txt('Az',s.az+'°');txt('El',s.el+'°');txt('Offset',s.offset+' mm');
   txt('RseNote','已保存 '+asInt(sources[0].record.cost.stored_cells)+' 个体素 · 琥珀斜纹为未知');
   txt('DiffUnit','100% = '+dose(s.ref)+' µGy / 10⁶');
   txt('Coverage',study.grid.full?'':'局部计分 · 灰色斜纹为范围外');
   put($('RefMode'),optionMode);if(document.activeElement!==$('Ref'))put($('Ref'),Number(s.ref.toPrecision(10)));
   txt('SceneTag',(s.source==='rse'?'A · RSE':s.source==='delta'?'B − A':s.source)+
       (s.mode==='iso'?'  ·  '+s.levels.filter(l=>l.on&&l.pct>=s.cut&&(!s.hideUpper||l.pct<=s.upper)).length+' 级':
        s.mode==='mip'&&s.source==='delta'?' · 最大绝对差':'')+
       (s.clip==='none'?'':s.clip==='slice'?' · '+U.labels[s.axis]+'剖切':' · 斜切'));
 }
 function legend(){
   const canvas=$('Bar').querySelector('canvas'),w=canvas.width;
   const hash=s.paint+'/'+s.style+'/'+Math.round($('Bar').clientWidth/80);
   if(hash===keys.scale)return;
   keys.scale=hash;
   const diff=s.source==='delta',err=s.source==='rse';
   const low=diff?-s.diffMax:0,top=err?s.rseMax:diff?s.diffMax:s.upper;
   const g=canvas.getContext('2d'),img=g.createImageData(w,1);
   const lines=s.style==='lines'&&dosed(s);
   const lo=lines?{...s,style:'bands',bandWidth:Math.max(.6,s.upper*.012)}:s;
   for(let i=0;i<w;i++){
     const q=low+i/(w-1)*(top-low),c=M.color(err?q:q*s.ref/100,lo);
     if(c<0)continue;
     img.data[4*i]=c>>16;img.data[4*i+1]=c>>8&255;img.data[4*i+2]=c&255;img.data[4*i+3]=255;
   }
   g.putImageData(img,0,0);
   const ticks=$('Ticks'),count=$('Bar').clientWidth<210?2:4;ticks.replaceChildren();
   for(let i=0;i<=count;i++){
     const v=document.createElement('span');v.style.left=i/count*100+'%';v.textContent=num(low+(top-low)*i/count,2)+'%';ticks.append(v);
   }
   txt('SourceLabel',err?'A · 相对标准误':diff?'B − A · 相对差':s.source+' · '+ctl('style').selectedOptions[0].textContent);
 }
 function readout(){
   const g=data.geometry,ijk=M.ctIndex(g,s.p),ct=data.scan[M.off(g.shape,...ijk)];
   const source=s.source==='rse'?'A':s.source;
   const v=data.sample(s.p,source),relative=v/s.ref*100;
   const lps=M.plus(s.p,g.center_mm);
   txt('Lps','LPS  '+lps.map(x=>num(x,2)).join('   /   ')+' mm');
   $('Lps').title='CT 体素 (1 起)  '+ijk.map(n=>n+1).join(' × ');
   txt('HU',(g.virtual?'CT 值  ':'HU  ')+num(ct,2));
   const unit=' µGy / 10⁶';
   txt('Dose',(source==='delta'?'B − A':source)+'   '+(Number.isFinite(v)?dose(v)+unit:'未计分'));
   txt('Pct',Number.isFinite(v)?percent(relative):'—');
   const rse=data.sample(s.p,'rse');
   txt('Error',!canRse()?'A · 无逐批误差':data.field('rse')?'A · RSE '+(Number.isFinite(rse)?percent(rse):
     M.gridIndex(sources[0],s.p)?'未知':'未计分'):'读取 A 体素误差');
   if(sources[1])$('Dose').title='A '+dose(data.sample(s.p,'A'))+' / B '+dose(data.sample(s.p,'B'))+unit;
   else $('Dose').title='定位点所在计分体素的原始剂量';
   const sample=data.sample(s.p,s.source),q=M.gridIndex(data.field(s.source),s.p);
   txt('Probe',s.drawing?(s.line.length?'点选剖面终点':'点选剖面起点'):!q?'未计分':
     s.source==='rse'?'RSE '+(Number.isFinite(sample)?percent(sample):'未知'):
     dosed(s)&&v>0&&relative<s.cut?'低于显示下限 · '+percent(relative):
     dosed(s)&&s.hideUpper&&relative>s.upper?'高于显示上限 · '+percent(relative):
     s.source==='delta'?dose(v)+unit:'100% = '+dose(s.ref)+unit);
   for(let i=0;i<3;i++){
     const e=$('Range'+i);e.max=g.shape[i]-1;put(e,ijk[i]);
     txt('Count'+i,(ijk[i]+1)+' / '+g.shape[i]);txt('Mm'+i,num(lps[i],2)+' mm');
   }
 }
 function draw(quick){
   root.classList.toggle('ev-large',s.large&&!s.collapsed);
   root.classList.toggle('ev-collapsed',s.collapsed);
   $('Panes').classList.toggle('ev-solo',s.solo>=0);
   for(const v of views){
     const i=+v.dataset.axis;
     v.hidden=s.solo!==-1&&s.solo!==i;
     v.classList.toggle('active',s.axis===i);
     const btn=$('Solo'+i);btn.title=s.solo===i?'还原四视图':'放大'+U.labels[i];btn.setAttribute('aria-label',btn.title);
   }
   show('Unfold',s.collapsed);$('Analysis').inert=s.collapsed;
   syncControls();showRois();readout();legend();
   for(let i=0;i<3;i++)if(s.solo===-1||s.solo===i)planes[i].draw(data,s);
   scene.draw(data,s,quick);
   if(!s.collapsed)analysis.draw(data,s);
 }

 function jump(i,k){
   if(!data)return;
   const g=data.geometry,ijk=M.ctIndex(g,s.p);ijk[i]=M.clamp(k,0,g.shape[i]-1);
   const p=s.p.slice();p[i]=M.ctPoint(g,ijk)[i];change({p,axis:i},true);
 }
 function extreme(minimum,roi){
   if(!data||roi&&!data.selectedBits)return;
   const model=data,src=s.source,bits=roi?data.selectedBits:null;
   if(model.large())return busy('正在分块查找剂量极值…',async sig=>{
     const r=await model.extremaAsync(src,bits,sig);
     if(!sig.aborted&&model===data&&src===s.source&&(!roi||bits===data.selectedBits))locate(r,minimum);
   });
   locate(model.extrema(src,bits),minimum);
 }
 function locate(r,minimum){
   if(!r){alertUser('当前区域没有有效的计分体素中心。');return}
   const p=minimum?r.min:r.max;
   change({p});planes.forEach(v=>v.reset());
   if(s.solo===3){scene.st={...s,p};scene.preset('center')}
 }
 function input(el,quick){
   if(!data)return;
   const k=el.dataset.ev,val=el.type==='checkbox'?el.checked:el.tagName==='SELECT'?el.value:el.valueAsNumber;
   const fields={[k]:val},n={...s,...fields};
   if((el.type==='number'&&(!Number.isFinite(val)||!el.checkValidity()))||
      !(n.upper>n.cut&&n.hot>n.cold&&n.diffMax>n.diffCut)){
     put(el,s[k]);alertUser('请输入有效范围，下限需小于上限。');return;
   }
   if(k==='beamOn'&&val&&s.ball<0){
     fields.ball=0;fields.pair=-1;fields.p=M.doseStudy(data,s).record.config.points[0];
   }
   change(fields,quick);
 }
 function setMode(mode){
   if(!data)return;
   optionMode=mode;
   if(mode==='custom'){$('Ref').focus();$('Ref').select()}
   else change({ref:reference(mode)});
 }
 function onError(){if(data)rse(false)}
 click('Back',end);click('Cancel',cancel);click('Reload',()=>list());click('Dismiss',()=>show('Alert',false));
 click('Help',()=>show('Manual',$('Manual').hidden));click('HideHelp',()=>show('Manual',false));
 click('CatalogReload',()=>list());
 $('CatalogFind').oninput=renderCatalog;
 $('CatalogRows').onclick=e=>{
   const row=e.target.closest('button[data-id]');
   if(!row||data||loading)return;
   const selected=catalog.find(c=>c.id===row.dataset.id&&c.arm===row.dataset.arm);
   if(selected)load([slot(selected)]);
 };
 click('Error',onError);
 $('A').onchange=()=>{$('B').value='';choose()};
 $('B').onchange=choose;
 $('Find').oninput=$('Role').onchange=()=>{if(data)showRois()};
 click('ClearRoi',()=>{visible.clear();refreshMasks()});
 click('RoiLow',()=>extreme(true,true));click('RoiHigh',()=>extreme(false,true));
 click('Max',()=>extreme(false,false));
 click('Focus',()=>{
   const focus=targetFocus();
   if(focus){change({focus,p:M.ctPoint(data.geometry,M.ctIndex(data.geometry,focus.center))});scene.preset('focus')}
 });
 click('Low',()=>change({style:'wash',upper:10,cut:0,hideUpper:false}));
 click('Unfold',()=>change({collapsed:false}));
 click('Draw',()=>change({drawing:!s.drawing,tab:'line',line:[],ball:-1,pair:-1,collapsed:false}));
 click('Expand',()=>{root.classList.toggle('ev-expanded');schedule()});
 click('Fit',()=>{planes.forEach(v=>v.reset());scene.preset('reset');change({solo:-1,focus:null})});
 click('Reverse',()=>change({side:-s.side}));
 click('ClipQuick',()=>change({clip:s.clip==='none'?'slice':'none'}));
 click('Levels',()=>{
   const on=!s.levels.every(l=>l.on);
   change({levels:s.levels.map(l=>({...l,on}))});buildLevels();
 });
 click('ResetColor',()=>{
   const cfg=M.defaults(),next={};
   for(const k of ['cut','upper','hideUpper','style','opacity','sqrt','levels','isolines','cold','hot','bandWidth','diffCut',
      'diffMax','rseMax','opaque','mesh','density'])next[k]=cfg[k];
   optionMode='A';change({...next,ref:reference('A')});buildLevels();
 });
 $('RefMode').onchange=e=>setMode(e.target.value);
 $('Ref').onchange=e=>{
   const v=e.target.valueAsNumber;
   if(!(v>=1e-30&&v<1e15)){put(e.target,s.ref);alertUser('请输入可显示的正参考剂量。');return}
   optionMode='custom';change({ref:v});
 };
 $('Window').onchange=e=>{
   if(e.target.value==='custom'){ctl('ww').focus();ctl('ww').select();return}
   const [ww,wl]=e.target.value.split(',').map(Number);change({ww,wl});
 };
 $('Ball').onchange=e=>{
   const ball=+e.target.value,fields={ball,pair:-1};
   if(ball>=0)Object.assign(fields,{p:M.doseStudy(data,s).record.config.points[ball],showBalls:true});
   change(fields);
 };
 $('Path').onchange=e=>change({sector:+e.target.value});
 $('Camera').onchange=e=>{scene.preset(e.target.value);e.target.value=''};
 for(const el of pairs){
   el.onchange=()=>input(el,false);
   if(el.type==='range')el.oninput=()=>input(el,true);
 }
 all('[data-view]').forEach(e=>e.onclick=()=>scene.preset(e.dataset.view));
 all('[data-source]').forEach(e=>e.onclick=()=>source(e.dataset.source));
 all('[data-min]').forEach(e=>e.onclick=()=>change({cut:+e.dataset.min,upper:100,hideUpper:false}));
 for(let i=0;i<4;i++){
   click('Fit'+i,()=>i===3?scene.preset('reset'):planes[i].reset());
   click('Solo'+i,()=>change({solo:s.solo===i?-1:i}));
   if(i===3)continue;
   const slider=$('Range'+i);slider.oninput=()=>jump(i,slider.valueAsNumber);
   slider.parentNode.querySelectorAll('button').forEach(btn=>btn.onclick=()=>jump(i,slider.valueAsNumber+Number(btn.dataset.step)));
 }
 root.addEventListener('cancel',e=>{
   e.preventDefault();
   if(!$('Manual').hidden){show('Manual',false);return}
   if(loading){cancel();return}
   if(s.drawing){change({drawing:false,line:[]});return}
   if(s.solo>=0){change({solo:-1});return}
   if(root.classList.contains('ev-expanded')){root.classList.remove('ev-expanded');schedule();return}
   end();
 },{signal});
 root.addEventListener('close',()=>{if(!root.open)end()},{signal});
 root.addEventListener('keydown',e=>{if(e.key!=='Escape')e.stopPropagation()},{signal});
 current={end};
 root.dataset.record='';root.dataset.state='loading';
 root.showModal();$('Tool').inert=true;
 $('Settings').inert=true;$('Middle').inert=true;$('Lattice').inert=true;$('ClearRoi').disabled=true;
 analysis.draw(null,null);
 list(opts);
}
function openEntry(){
 const m=hashPattern.exec(location.hash);
 if(m)open({id:m[1],xyz:m[2]?m.slice(2).map(Number):undefined});
}
window.LmcEvaluation={open,openEntry};
})();
