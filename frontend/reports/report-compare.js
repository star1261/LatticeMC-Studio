'use strict';

function setupStudyView(opts){
 const {$,node,nf,record,arms,frames,primary,unbase}=opts;
 const {grid,geometry:ct,config:cfg,devices}=record;
 const axes=['yz','xz','xy'],cursor=frames.initial.slice();
 const lower=grid.bounds_rel_mm.map(q=>q[0]),upper=grid.bounds_rel_mm.map(q=>q[1]);
 const clamp=(v,a,b)=>Math.max(a,Math.min(b,v));
 const cellCenter=(k,a)=>lower[a]+.5*(k*grid.spacing_mm[a]+Math.min(upper[a]-lower[a],(k+1)*grid.spacing_mm[a]));
 let outside=null;
 const point=()=>cursor.map((k,a)=>outside&&a!==outside.axis?outside.q[a]:cellCenter(k,a));
 const lps=q=>q.map((v,a)=>v+ct.center_mm[a]);
 const offset=(v,a)=>Math.floor((v-lower[a])/grid.spacing_mm[a]);
 const peak=()=>devices[primary()].dose_max;
 const match=location.pathname.match(/\/results\/([0-9]{8}-[0-9]{6}-[a-f0-9]{8})\/(?:report|comparison)\.html$/);
 const connected=!!match&&location.protocol==='http:'&&location.hostname==='127.0.0.1';
 const choices=[],cache=new Map(),pending=new Map();
 let ids,scan,online=false,maskPromise,viewport,analysis,paired=false,axis=2,ref=null;
 let geometry=null,cover=false,stopReplay=()=>{},showScreen=()=>{},deferReference=false;
 let revision=0,request=0,drawID=0,currentPath=null,total=0,manualMode=false;
 const scope={PLAN:'全计划',FRACTION:'分次组全程',FRACTION_SESSION:'分次组单次',BEAM:'射束全程',
    CONTROL_POINT:'控制点',BRACHY:'近距离',BEAM_SESSION:'单次射束',BRACHY_SESSION:'单次近距离'};
 async function api(action,extra={},binary=false){
   const resp=await fetch('../../api/report',{method:'POST',cache:'no-store',redirect:'error',
    headers:{'X-Lattice':'1','Content-Type':'application/json'},
    body:JSON.stringify({action,id:match[1],digest:frames.digest,arm:primary(),...extra})});
   if(!resp.ok)throw Error((await resp.json().catch(()=>null))?.error||'读取报告数据失败。');
   return binary?resp.arrayBuffer():resp.json();
 }
 const inflate=async bytes=>new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('deflate'))).arrayBuffer();
 function mask(required=false){
   if(!frames.gtv||(!required&&(!$('smooth').checked||!$('contour').checked)))return null;
   maskPromise??=inflate(unbase(frames.gtv)).then(data=>new Uint8Array(data));
   return maskPromise;
 }
 async function decode(key,normal){
   let compressed;
   if(online){
     const resp=await fetch('plane/detail-'+key,{cache:'no-store',redirect:'error',headers:{'X-Lattice':'1'}});
     if(!resp.ok)throw Error('读取切片失败，请核对模拟记录。');
     compressed=await resp.arrayBuffer();
   }else{
     if(!frames.data[key])throw Error('本地副本未保存此切片。');
     compressed=unbase(frames.data[key]);
   }
   const raw=await inflate(compressed);
   const size=indices=>indices.reduce((m,v,a)=>a===normal?m:m*v.length,1);
   const n=size(ids),m=size(scan);
   if(raw.byteLength!==4*n*arms.length+5*m)throw Error('计分图层长度无效。');
   const result={dose:arms.map((_,i)=>new Float32Array(raw,4*i*n,n)),
    hu:new Float32Array(raw,4*arms.length*n,m),target:new Uint8Array(raw,4*(arms.length*n+m),m),
    size:raw.byteLength};
   while(cache.size&&(cache.size>=9||total+result.size>72*1024*1024)){
     const key=cache.keys().next().value;total-=cache.get(key).size;cache.delete(key);
   }
   cache.set(key,result);total+=result.size;return result;
 }
 function load(a,k){
   const key=axes[a]+'/'+k;
   if(cache.has(key))return cache.get(key);
   if(!pending.has(key))pending.set(key,decode(key,a).finally(()=>pending.delete(key)));
   return pending.get(key);
 }
 const sync=(a,k,preserve=false)=>{
   if(!preserve)outside=null;
   k=clamp(k,0,grid.shape[a]-1);
   const options=frames.stored[axes[a]];
   cursor[a]=online||!options.length?k:options.reduce((x,y)=>Math.abs(y-k)<Math.abs(x-k)?y:x);
 };
 function locate(q,p){
   const valid=q.every((v,d)=>v>=lower[d]&&v<upper[d]);
   if(!valid){
     if(paired){
       outside={q,axis:p.a};
       refresh();
     }else $('problem').textContent='此处未计分。';
     return;
   }
   for(const a of [p.x,p.y])sync(a,offset(q[a],a));
   refresh();
 }
 function slice(a,k){
   sync(a,k,true);schedule();
 }
 async function samplePath(line,n){
   if(online)return (await api('sample',{start:line.from,end:line.to,steps:n})).samples;
   const [x,y]=[...axes[line.a]].map(v=>'xyz'.indexOf(v));
   if(ids[x].length!==grid.shape[x]||ids[y].length!==grid.shape[y])
     throw Error('离线切片经过抽样，请从工作台打开原始数据后画线。');
   const frame=await load(line.a,line.layer),field=frame.dose[arms.indexOf(primary())];
   return Array.from({length:n+1},(_,i)=>{
     const v=line.from.map((q,d)=>q+(line.to[d]-q)*i/n);
     if(v.some((q,d)=>q<lower[d]||q>=upper[d]))return null;
     return field[offset(v[x],x)+grid.shape[x]*offset(v[y],y)];
   });
 }
 function sourceChanged(){
   analysis?.source(paired&&!cover?ref:null,currentPath);
 }
 function measure(line){
   currentPath=line;
   $('quickProfile').value=line?.pair?'pair'+line.index:line?.direction??'';
   analysis.path(line);
 }
 function clearPath(){
   viewport.clearLine();measure(null);
 }
 function direction(d){
   if(ct.shape[d]<2)return;
   const a=axis!==d?axis:d===2?1:2;
   if(paired&&axis!==a)$('axis').querySelector('[data-axis="'+a+'"]').click();
   const from=point(),to=from.slice();
   from[d]=ct.first_center_mm[d]-ct.center_mm[d];
   to[d]=from[d]+ct.spacing_mm[d]*(ct.shape[d]-1);
   const line={a,layer:cursor[a],from,to,direction:d};
   viewport.setLine(line);measure(line);
 }
 function neighbour(index){
   const pair=opts.profiles.pairs[index];
   if(!pair?.samples)return;
   const relative=p=>p.map((v,i)=>v-ct.center_mm[i]);
   const line={pair,index,from:relative(pair.a_lps_mm),to:relative(pair.b_lps_mm)};
   viewport.setLine(line);measure(line);
 }
 function focusSample(pos){
   const target=pos.map(offset);
   if(!outside&&target.every((v,i)=>cursor[i]===v))return;
   target.forEach((v,i)=>sync(i,v));schedule();
 }
 function schedule(){
   revision++;
   if(!drawID)drawID=requestAnimationFrame(()=>{drawID=0;refresh()});
 }
 async function refresh(){
   if(!viewport)return;
   if(drawID){cancelAnimationFrame(drawID);drawID=0}
   const token=++revision;
   if(currentPath&&!currentPath.pair){
     if(paired&&currentPath.a!==axis)clearPath();
     else if(currentPath.direction!=null){
       const line=currentPath;
       if(point().some((v,i)=>i!==line.direction&&line.from[i]!==v))direction(line.direction);
     }else if(currentPath.layer!==cursor[currentPath.a])clearPath();
   }
   $('problem').textContent='';$('isoNames').hidden=!$('iso').checked;
   viewport.invalidate();
   const visible=paired?[axis]:[0,1,2];
   const timer=setTimeout(()=>{if(token===revision)$('views').classList.add('busy')},160);
   try{
     const rows={};
     const [bits]=await Promise.all([mask(),...visible.map(async a=>{
       const k=cursor[a];
       // Coalesce scroll bursts instead of decoding every skipped slice.
       while(online&&pending.size>=3&&!pending.has(axes[a]+'/'+k)&&!cache.has(axes[a]+'/'+k)){
         await Promise.race(pending.values()).catch(()=>{});
         if(token!==revision)return;
       }
       rows[a]=await load(a,k);
     })]);
     if(token!==revision)return;
     const pos=point(),values=cursor.map((k,a)=>ids[a].indexOf(k));
     let raw=null;
     for(const a of outside?[]:visible){
       const [x,y]=[...axes[a]].map(v=>'xyz'.indexOf(v));
       if(values[x]>=0&&values[y]>=0){
         raw=rows[a].dose[arms.indexOf(primary())][values[x]+values[y]*ids[x].length];break;
       }
     }
     if(raw===null&&online&&!outside){
       raw=(await api('sample',{start:pos,end:pos,steps:0})).samples[0];
       if(token!==revision)return;
     }
     viewport.render(rows,bits,raw,cover?geometry:paired?ref.dose:null);
     const spot='LPS ('+lps(pos).map(t=>nf(t,7)).join(', ')+') mm';
     $('readout').textContent=spot+'　·　'+(peak()?'100% 对应模拟 '+nf(peak(),6)+' µGy / 10⁶':'模拟无正剂量')+
       (paired&&!cover?'，医院 '+nf(ref.dose.peak,6)+' '+ref.dose.unit:'');
     document.body.dataset.ready=String(token);
   }catch(e){
     if(token!==revision)return;
     viewport.clear();$('readout').textContent='';$('problem').textContent=e.message;
   }finally{
     clearTimeout(timer);
     if(token===revision)$('views').classList.remove('busy');
   }
 }
 function setMode(wantPair,wantCover=false){
   cover=!!(wantCover&&geometry);
   paired=cover||!!(wantPair&&ref&&peak()>0);
   if(!cover)stopReplay();
   if(!paired)outside=null;
   $('beamTools').hidden=!cover;
   showScreen(cover);
   $('reference').hidden=cover||!choices.length;
   $('compareStatus').hidden=cover;
   $('beamCover').setAttribute('aria-pressed',String(cover));
   $('compare').disabled=!(peak()>0)||(!ref&&!deferReference&&!(cover&&choices.length));
   $('axis').hidden=!paired;
   $('dualDVH').hidden=!paired||cover;
   $('compare').setAttribute('aria-pressed',String(paired&&!cover));
   $('three').setAttribute('aria-pressed',String(!paired));
   for(const btn of $('axis').children)btn.setAttribute('aria-pressed',String(+btn.dataset.axis===axis));
   $('normal').textContent=cover?'左图 · 模拟全局峰值为 100%':paired?'两图各自峰值为 100%':'模拟全局峰值为 100%';
   const sampled=ids.some((v,i)=>v.length<grid.shape[i])||scan.some((v,i)=>v.length<ct.shape[i]);
   $('geometry').textContent=(cover?'左图与剖面保留全部模拟剂量。右图仅示理想直射路径，不含衰减与散射。无直射处也可能有剂量。':
    paired?'同一 CT 坐标，各自峰值归一。下方统计以模拟为准。':'滚轮切层，单击定位，Ctrl + 滚轮缩放。')+
    (grid.full?'':' 蓝框为模拟计分边界。')+(sampled?' 预览已抽样。':'')+(online?'':' 离线仅显示已存切片。');
   viewport.show(paired,axis,cover);
   if(paired&&currentPath&&!currentPath.pair&&currentPath.a!==axis)clearPath();
   sourceChanged();refresh();
 }
 async function choose(auto=false){
   const index=$('reference').value,serial=++request;
   deferReference=false;
   ref=null;
   if(!auto)manualMode=false;
   if(index===''){
     $('compareStatus').textContent='请选择要对照的医院计划和剂量。';setMode(false);return;
   }
   const chosen=choices[+index];
   $('compareStatus').textContent='正在核对医院剂量…';
   if(!auto)setMode(false);
   try{
     const raw=await api('dose',chosen.ref,true);
     if(request!==serial)return;
     const digest=await crypto.subtle.digest('SHA-256',raw);
     if(request!==serial)return;
     if(Array.from(new Uint8Array(digest),x=>x.toString(16).padStart(2,'0')).join('')!==chosen.info.sha)
       throw Error('医院剂量文件与所选记录不一致。');
     const dose=new HospitalDose(chosen.info,raw);
     if(!(dose.peak>0))throw Error('医院剂量无正峰值，无法计算相对分布。');
     ref={...chosen,dose};
     $('compareStatus').textContent='';
     setMode(!manualMode,cover);
   }catch(e){
     if(serial!==request)return;
     ref=null;setMode(false,cover);
     $('compareStatus').textContent='仅显示模拟。'+e.message+' ';
     const retry=node('button','重新读取');retry.onclick=()=>choose();$('compareStatus').append(retry);
   }
 }
 function populate(plans){
   const select=$('reference');
   plans.forEach((row,p)=>row.doses.forEach((info,d)=>{
     const r=info.reference;
     const relation=r?.verified?r.groups.map(g=>'组 '+g.no+(r.period==='course'?' × '+(g.fractions||'？')+' 次':'')+
       (info.scope.startsWith('BEAM')||info.scope==='CONTROL_POINT'?' 束 '+g.beams.join('、'):'')+
       g.segments.map(([b,i,j])=>' CP '+b+'/'+i+'–'+j).join('')).join(' / '):'引用未核实';
     const medium=({DOSE_TO_WATER:'水剂量',DOSE_TO_MEDIUM:'介质剂量',INVALID:'介质标记异常'})[r?.medium]||'介质未注明';
     const tag='计划 '+(p+1)+' · '+row.beams+' 束 · '+row.controls+' 控制点 · 剂量 '+(d+1)+' · '+
       (scope[info.scope]||info.scope)+' · '+relation+' · '+medium+' · '+(info.unit==='GY'?'Gy':'相对值');
     choices.push({info,tag,ref:{plan:row.plan,bundle:row.bundle,dose:d,sha:info.sha},planNo:p+1});
   }));
   if(!choices.length){
     $('mode').hidden=true;
     if(plans.length)$('compareStatus').textContent='当前计划没有可配对的医院剂量。';
     return;
   }
   const auto=plans.length===1&&choices.length===1&&choices[0].info.scope==='PLAN';
   select.hidden=cover;
   select.replaceChildren(new Option('选择医院计划与剂量…',''),...choices.map((c,i)=>new Option(c.tag,i)));
   select.onchange=()=>choose();
   if(auto){
     select.value='0';
     if(cover)deferReference=true;
     else choose(true);
   }else{
     select.value='';$('compareStatus').textContent='请选择要对照的医院计划和剂量。';
   }
 }
 function scaleWindow(event){
   const low=$('doseLow'),high=$('doseHigh');
   if(+low.value>=+high.value){
     if(event?.target===high)low.value=+high.value-1;
     else high.value=+low.value+1;
   }
   $('lowValue').textContent=low.value+'%';$('highValue').textContent=high.value+'%';
   const root=$('doseScale').value==='sqrt';
   $('range').textContent='0 – '+high.value+'% · '+$('doseScale').selectedOptions[0].textContent+'色标';
   $('ticks').replaceChildren(...[0,.2,.4,.6,.8,1].map(k=>node('span',nf((root?k*k:k)*high.value)+'%')));
   $('cut').style.left=100*(root?Math.sqrt(low.value/high.value):low.value/high.value)+'%';
   $('cut').hidden=+low.value===0;
   $('cut').title='隐藏低于 '+low.value+'% 的剂量';
   if(event)schedule();
 }
 function ctWindow(){
   const custom=$('window').value==='custom';
   $('customWindow').hidden=!custom;
   if(!custom){
     const [ww,wl]=$('window').value.split(',');
     $('ctWidth').value=ww;$('ctLevel').value=wl;
   }
   for(const id of ['ctWidth','ctLevel']){
     const el=$(id);
     if(!el.value||!el.validity.valid){
       $('problem').textContent='请检查窗宽与窗位，保留上次有效设置。';return;
     }
   }
   viewport.setWindow(+$('ctWidth').value,+$('ctLevel').value);
   schedule();
 }
 function controls(){
   $('arm').hidden=arms.length<=1;
   $('doseLow').oninput=$('doseHigh').oninput=$('doseScale').onchange=scaleWindow;
   $('resetScale').onclick=e=>{$('doseLow').value=0;$('doseHigh').value=100;scaleWindow(e)};
   $('hospitalScale').onclick=e=>{
     $('doseScale').value='linear';$('doseLow').value=20;$('doseHigh').value=100;
     $('window').value='540,50';$('opacity').value=60;$('alpha').textContent='60%';ctWindow();scaleWindow(e);
   };
   scaleWindow();
   $('window').onchange=ctWindow;
   $('ctWidth').oninput=$('ctLevel').oninput=ctWindow;
   for(const k of ['spots','contour','iso','smooth'])$(k).onchange=refresh;
   $('opacity').oninput=()=>{$('alpha').textContent=$('opacity').value+'%';schedule()};
   $('three').onclick=()=>{manualMode=true;setMode(false)};
   $('compare').onclick=()=>{
     manualMode=false;
     if(deferReference){choose();return;}
     setMode(true);
     if(!ref)$('reference').focus();
   };
   if(cfg.points?.length&&(!cfg.plan||opts.review?.balls?.length===cfg.points.length)){
     const cells=[];
     const gapCells=d=>cells[d]??=(online?Array.from({length:grid.shape[d]},(_,k)=>k):frames.stored[axes[d]])
       .map(k=>({k,mm:cellCenter(k,d)}));
     function change(path){
       const chosen=geometry?Number($('beamSpot').value):-1;
       stopReplay.dispose?.();
       const candidate=path?{...cfg,plan:{beam:BeamPaths.apply(cfg.plan?.beam||{},path)}}:cfg;
       geometry=new BeamCoverage(candidate,opts.review,ct);
       geometry.candidate=!!path;
       stopReplay=bindBeamCoverage(geometry,$,schedule,q=>{
         outside=null;q.forEach((v,i)=>sync(i,offset(v,i)));
       },gapCells,(d,k)=>{
         sync(d,k);
         if(axis===d)$('axis').querySelector('[data-axis="'+(d===2?1:2)+'"]').click();
         else schedule();
       },chosen);
       if(cover)schedule();
     }
     change(null);
     showScreen=BeamScreen.mount(opts,{
       change,mask:()=>mask(true),
       snapshot:()=>({point:point().slice(),cursor:cursor.slice(),outside,axis}),
       back:pos=>{
         pos.cursor.forEach((k,a)=>sync(a,k));outside=pos.outside;
         if(axis!==pos.axis)$('axis').querySelector('[data-axis="'+pos.axis+'"]').click();
         outside=pos.outside;schedule();$('beamTools').scrollIntoView({block:'start'});
       },
       measured:async(set,pos)=>{
         if(!grid.full||!grid.native||pos.outside||!set.on.length||!set.off.length||
            ids.some((v,i)=>v.length!==ct.shape[i]))return null;
         const frame=await load(2,pos.cursor[2]);
         return Object.fromEntries(arms.map((key,i)=>{
           const values=points=>points.map(q=>frame.dose[i][offset(q[0],0)+grid.shape[0]*offset(q[1],1)]);
           return [key,BeamScreen.strip(values(set.on),values(set.off))];
         }));
       }
     });
     $('beamCover').hidden=false;
     $('beamCover').onclick=()=>{manualMode=true;setMode(false,true)};
   }
   $('clearPath').onclick=clearPath;
   const quick=$('quickProfile'),group=node('optgroup');
   group.label='近邻球对';
   for(let i=0;i<3;i++)quick.options[i+1].disabled=ct.shape[i]<2;
   opts.profiles.pairs.forEach((pair,i)=>{
     if(pair.samples)group.append(new Option('球 '+pair.a+' – '+pair.b,'pair'+i));
   });
   if(group.children.length)quick.append(group);
   quick.onchange=()=>{
     const key=quick.value;
     if(!key)clearPath();
     else if(key.startsWith('pair'))neighbour(+key.slice(4));
     else direction(+key);
   };
   $('comparePair').onclick=()=>{
     neighbour(+$('lineSelect').value);
     $('views').scrollIntoView({block:'start'});
   };
   for(const btn of $('axis').children)btn.onclick=()=>{
     const a=+btn.dataset.axis;
     if(a===axis)return;
     axis=a;outside=null;viewport.show(true,axis,cover);
     if(!currentPath?.pair)clearPath();
     for(const b of $('axis').children)b.setAttribute('aria-pressed',String(b===btn));
     refresh();
   };
 }
 async function start(){
   let catalog;
   if(connected){
     try{
       catalog=await api('catalog');online=true;
       if(catalog.unavailable)$('compareStatus').textContent='医院计划索引校验失败，已保留模拟视图。';
     }catch(e){
       // A damaged optional RT attachment must not hide the simulation.
       online=frames.live;
       $('compareStatus').textContent='医院计划不可用。'+e.message;
     }
   }
   if(frames.live&&!online){
     $('problem').textContent='请从本机运行记录打开同层剂量对照。';return;
   }
   ids=online?frames.detail_ids:frames.ids;scan=online?frames.detail_ct:frames.ct;
   viewport=reportViewport({...opts,ct,cfg,grid,axes,cursor,point,peak,ids,scan,online,stored:frames.stored,
      cellCenter,lower,upper,offset,locate,slice,measure});
   analysis=reportAnalysis({...opts,ct,grid,api,samplePath,peak,lps,focusSample,marker:p=>viewport.marker(p)});
   controls();
   manualMode=!!geometry&&(location.hash==='#beams'||frames.startCoverage===true);
   if(manualMode){
     // Opening a geometry review should not fetch a hospital dose volume.
     cover=true;populate(catalog?.plans||[]);setMode(false,true);
     if(frames.startCoverage===true){
       if(BeamPaths.catalog.some(([id])=>id===frames.previewPath)){
         $('beamPreset').value=frames.previewPath;$('beamPreset').onchange();
       }
       $('screenDepth').value='33';$('screenPaths').click();
     }
   }else{
     setMode(false);populate(catalog?.plans||[]);
   }
 }
 function switchArm(){
   if(viewport){viewport.clear();setMode(paired||(!manualMode&&ref),cover)}
 }
 return {start,refresh,switchArm,cursor,lower,upper,offset,sync,lps};
}
