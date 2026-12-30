'use strict';

// Descriptive peaks on an arbitrary line, separate from the archived
// core/shell metrics. A gap, a clipped endpoint or an isolated single peak
// never supplies an artificial neighbour. Tied plateaus use their centre.
function reportPeakPairs(values){
 let highest=0;
 for(const x of values)if(Number.isFinite(x))highest=Math.max(highest,x);
 if(!highest)return [];
 const delta=highest*.05,pairs=[];
 let base=Infinity,top=-Infinity,left=0,right=0,prev=null,rising=false;
 for(let i=0;i<values.length;i++){
   const v=values[i];
   if(!Number.isFinite(v)){
     base=Infinity;top=-Infinity;prev=null;rising=false;continue;
   }
   if(!rising){
     base=Math.min(base,v);
     if(v-base>=delta){left=right=i;top=v;rising=true}
     continue;
   }
   if(v>top){left=right=i;top=v}
   else if(v===top&&right===i-1)right=i;
   if(top-v<delta)continue;
   const peak=Math.floor((left+right)/2);
   if(prev!==null&&peak>prev+1){
     const mid=(peak+prev)/2;
     let valley=prev+1;
     for(let k=valley+1;k<peak;k++){
       if(values[k]<values[valley]||(values[k]===values[valley]&&Math.abs(k-mid)<Math.abs(valley-mid)))valley=k;
     }
     if(Math.min(values[peak],values[prev])-values[valley]>=delta)
       pairs.push({a:prev,b:peak,v:valley,ratio:values[valley]>0?
         (values[prev]+values[peak])/(2*values[valley]):null});
   }
   prev=peak;base=v;top=-Infinity;rising=false;
 }
 return pairs;
}

// Peak intervals within one trace have disjoint interiors. Require a unique
// match in both directions, with both endpoints nearer than half the shorter
// spacing. Unmatched pairs stay selectable for single-trace PVDR.
function reportPairChoices(sim,rt=[]){
 const a=sim.map(()=>[]),b=rt.map(()=>[]);
 let start=0;
 sim.forEach((p,i)=>{
   while(start<rt.length&&rt[start].b<=p.a)start++;
   for(let j=start;j<rt.length&&rt[j].a<p.b;j++){
     const q=rt[j],radius=Math.min(p.b-p.a,q.b-q.a)/2;
     if(Math.abs(p.a-q.a)<radius&&Math.abs(p.b-q.b)<radius){
       a[i].push(j);b[j].push(i);
     }
   }
 });
 const used=new Set(),groups=sim.map((p,i)=>{
   const j=a[i][0];
   if(a[i].length!==1||b[j].length!==1)return [p,null];
   used.add(j);return [p,rt[j]];
 });
 rt.forEach((p,j)=>{if(!used.has(j))groups.push([null,p])});
 return groups.sort((p,q)=>Number(q.every(Boolean))-Number(p.every(Boolean))||
   (p[0]||p[1]).a-(q[0]||q[1]).a);
}

function neighbourPeaks(pair,arm,hospital){
 const v=pair.arms[arm],sim=[],rt=[];
 if(pair.state!=='full'||!v.valley)return [sim,rt];
 sim.push({a:v.peak_a.index,b:v.peak_b.index,v:v.valley.index,ratio:v.pvdr,se:v.error?.pvdr});
 if(!hospital||!hospital.every(Number.isFinite))return [sim,rt];
 // Use the very same sample distances and sphere bounds as the archived
 // neighbour metric. Require a measurable dip on the reference trace.
 const [left,right]=pair.search_mm,tol=1e-10*Math.max(1,pair.length_mm);
 let a=0,b=hospital.length-1,low=null;
 for(let i=0;i<hospital.length;i++){
   const x=i*pair.step_mm;
   if(x<=left+tol){if(hospital[i]>hospital[a])a=i}
   else if(x>=right-tol){if(hospital[i]>=hospital[b])b=i}
   else if(low===null||hospital[i]<hospital[low]||
     (hospital[i]===hospital[low]&&Math.abs(x-pair.length_mm/2)<Math.abs(low*pair.step_mm-pair.length_mm/2)))low=i;
 }
 const max=Math.max(...hospital);
 if(low!==null&&max>0&&Math.min(hospital[a],hospital[b])-hospital[low]>=.05*max)
   rt.push({a,b,v:low,ratio:hospital[low]>0?(hospital[a]+hospital[b])/(2*hospital[low]):null});
 return [sim,rt];
}

function reportAnalysis(s){
 const {$,node,nf,grid,ct,primary,engines,peak,api,samplePath,lps,download,marker}=s;
 const colors=['#006d68','#b65414'],unit='µGy / 10⁶';
 const names=()=>['模拟 · '+engines[primary()],'医院 · RTDOSE'];
 const pct=(v,max)=>Number.isFinite(v)&&max>0?100*v/max:null;
 const text=(v,u)=>Number.isFinite(v)?nf(v,6)+' '+u:'未覆盖';
 const csv=(name,header,rows)=>{
   const encode=v=>v==null||typeof v==='number'&&!Number.isFinite(v)?'':String(v);
   const body=[header,...rows].map(r=>r.map(encode).join(',')).join('\r\n');
   download('\ufeff'+body,'text/csv;charset=utf-8',name+'.csv');
 };
 const area={left:54,right:740,top:28,bottom:211};
 const X=t=>area.left+(area.right-area.left)*t,Y=v=>area.bottom-(area.bottom-area.top)*v/100;
 function svg(parent,tag,attrs,label){
   const el=document.createElementNS('http://www.w3.org/2000/svg',tag);
   for(const [k,v] of Object.entries(attrs))el.setAttribute(k,v);
   if(label!=null)el.textContent=label;
   parent.append(el);return el;
 }
 function graph(el,rows,maxX,dvh=false){
   el.replaceChildren();
   const {left:l,right:r,bottom:b,top:t}=area;
   const label=(x,y,v,anchor='start')=>svg(el,'text',{x,y,'text-anchor':anchor},v);
   for(let n=0;n<=4;n++){
     const x=X(n/4),y=Y(25*n);
     svg(el,'line',{x1:l,y1:y,x2:r,y2:y,stroke:'#dce6ea'});
     label(l-9,y+4,n*25,'end');label(x,b+19,nf(maxX*n/4,4),'middle');
   }
   label(0,16,dvh?'覆盖体积 %':'相对剂量 %');
   label((l+r)/2,251,dvh?'相对剂量 / 各自峰值 %':'距 A 点的距离 mm','middle');
   for(const {values,color,markers} of rows){
     if(!values)continue;
     let path='',connected=false;
     values.forEach((y,i)=>{
       if(!Number.isFinite(y)){connected=false;return}
       path+=(connected?'L':'M')+X(i/(values.length-1)).toFixed(3)+' '+Y(y).toFixed(3);
       connected=true;
     });
     if(path)svg(el,'path',{d:path,fill:'none',stroke:colors[color],'stroke-width':2.6,
       'stroke-linejoin':'round','stroke-dasharray':color?'8 4':'none'});
     if(markers){
       for(const [key,tag] of [['a','峰 1'],['v','谷'],['b','峰 2']]){
         const i=markers[key],x=X(i/(values.length-1)),y=Y(values[i]);
         const dot=svg(el,'circle',{cx:x,cy:y,r:5,stroke:colors[color],fill:'white','stroke-width':2.5});
         svg(dot,'title',{},names()[color]+' · '+tag+' · '+nf(i*maxX/(values.length-1))+' mm');
       }
     }
   }
   return svg(el,'line',{x1:l,x2:l,y1:t,y2:b,stroke:'#526c7c','stroke-width':1.25,'stroke-dasharray':'3 3'});
 }
 let ref=null,plot=null,lineSerial=0,regionSerial=0,dvhOpen=false;
 const statsCache=new Map();
 const referenceUnit=()=>ref.dose.unit==='Gy'?'Gy':'relative';
 const identifiers=()=>[primary(),s.frames.digest,peak(),ref?.planNo??'',ref?ref.ref.dose+1:'',
   ref?.info.scope??'',ref?.info.sha??'',ref?.dose.peak??'',ref?.ref.bundle??'',ref?.ref.plan??''];
 const idHeader=['Simulation_arm','Measurement_sha256','Simulation_3D_max','Plan_no','Dose_no',
   'Dose_scope','RTDOSE_sha256','RTDOSE_3D_max','Bundle_sha256','Plan_index_in_bundle'];
 function labelKeys(){
   document.querySelectorAll('.keyStudy').forEach(el=>el.textContent=names()[0]);
   document.querySelectorAll('.keyRef').forEach(el=>{el.hidden=!ref;el.textContent=names()[1]});
 }
 function readMarker(){
   if(!plot)return;
   const {line,n,mm,values,units,peaks,guide}=plot,index=+$('pathIndex').value;
   const p=line.from.map((x,i)=>x+(line.to[i]-x)*index/n);
   const items=values.map((v,j)=>{
     const y=v[index],pc=pct(y,peaks[j]);
     return names()[j]+' '+text(y,units[j])+(pc===null?'':' ('+nf(pc)+'%)');
   });
   $('pathProbe').textContent=nf(mm*index/n)+' mm　·　'+items.join('　·　');
   guide.setAttribute('x1',X(index/n));guide.setAttribute('x2',X(index/n));
   if(line.pair)s.focusSample(p);
   marker(p);
 }
 function plotLine(){
   if(!plot)return;
   const {values,peaks,units,n,mm,pairs}=plot,ds=mm/n;
   const markers=plot.groups[+$('peakIndex').value]||[null,null];
   const chosen=markers[0]||markers[1];
   plot.markers=markers;
   const rows=values.map((v,j)=>({values:v.map(x=>pct(x,peaks[j])),color:j,markers:markers[j]}));
   plot.guide=graph($('pathGraph'),rows,mm);
   const stats=$('pathStats');stats.replaceChildren();
   values.forEach((v,j)=>{
     const pair=markers[j],box=node('div',undefined,j?'rt':'');
     const pos=i=>nf(i*ds)+' mm';
     const valid=v.filter(Number.isFinite);
     box.append(node('b',names()[j]+(pair?.ratio!=null?'　PVDR '+nf(pair.ratio,5):'')+
       (pair?.se!=null?' ± '+nf(pair.se,3):'')));
     if(pair){
       box.append(node('p','峰 1　'+pos(pair.a)+' · '+text(v[pair.a],units[j])),
        node('p','谷值　'+pos(pair.v)+' · '+text(v[pair.v],units[j])),
        node('p','峰 2　'+pos(pair.b)+' · '+text(v[pair.b],units[j])));
       if(pair.ratio===null)box.append(node('p','谷值为零，无法计算比值。'));
     }else{
       if(valid.length)box.append(node('p','最高 '+text(Math.max(...valid),units[j])));
       box.append(node('p',!valid.length?'全线未覆盖':!pairs[j].length?'未识别到完整峰对':'无唯一对应峰对，可切换峰对单独查看。'));
     }
     stats.append(box);
   });
   if(markers.every(Boolean)){
     const shift=key=>nf((markers[1][key]-markers[0][key])*ds,4);
     stats.append(node('p','沿 A → B 的偏移（医院减模拟）　峰 1 '+shift('a')+' mm　谷 '+shift('v')+' mm　峰 2 '+shift('b')+' mm'));
   }
   $('pathHint').textContent='全长 '+nf(mm)+' mm，步长 '+nf(ds)+' mm。'+
     (values.some(v=>v.some(x=>!Number.isFinite(x)))?'未覆盖处断线。':'')+
     (plot.line.pair?'模拟沿用归档球心连线与 PVDR。医院沿同一组坐标取样，须覆盖全线且峰谷落差达到 5%。':
     'PVDR 取相邻双峰均值除以谷值。峰两侧升降须达到本线最高值的 5%，不取端点。');
   $('pathIndex').value=chosen?chosen.v:Math.round(n/2);readMarker();
 }
 $('peakIndex').onchange=plotLine;
 $('pathIndex').oninput=readMarker;
 $('pathGraph').onclick=e=>{
   if(!plot)return;
   const svg=$('pathGraph'),m=svg.getScreenCTM();
   if(!m)return;
   const p=new DOMPoint(e.clientX,e.clientY).matrixTransform(m.inverse());
   $('pathIndex').value=Math.round(plot.n*(p.x-area.left)/(area.right-area.left));readMarker();
 };
 $('downloadPath').onclick=()=>{
   if(!plot)return;
   const {line,n,mm,values,peaks,markers}=plot;
   const headers=['Distance_mm','X_LPS_mm','Y_LPS_mm','Z_LPS_mm','Simulation_uGy_per_1e6','Simulation_pct','Simulation_marker','Simulation_PVDR'];
   if(ref)headers.push('RTDOSE_'+referenceUnit(),'RTDOSE_pct','RTDOSE_marker','RTDOSE_PVDR','Hospital_minus_simulation_mm');
   const rows=values[0].map((_,i)=>{
     const pos=lps(line.from.map((x,j)=>x+(line.to[j]-x)*i/n)),row=[mm*i/n,...pos];
     values.forEach((v,j)=>{
       const m=markers[j],tag=m?.a===i?'Peak1':m?.v===i?'Valley':m?.b===i?'Peak2':'';
       row.push(v[i],pct(v[i],peaks[j]),tag,tag==='Valley'?m.ratio:null);
     });
     if(ref){
       const k=markers.every(Boolean)&&['a','v','b'].find(k=>markers[0][k]===i);
       row.push(k?(markers[1][k]-i)*mm/n:null);
     }
     return [...row,line.pair?'archived_pair':line.direction!=null?'XYZ'[line.direction]:'drawn',
       line.pair?.a,line.pair?.b,markers[0]?.v===i?markers[0].se:null,...identifiers()];
   });
   csv('LatticeMC-profile',[...headers,'Profile_kind','Ball_A','Ball_B','Simulation_PVDR_SE',...idHeader],rows);
 };
 async function path(line){
   const serial=++lineSerial;
   plot=null;marker(null);
   $('pathBox').hidden=!line;$('downloadPath').disabled=$('pathIndex').disabled=true;
   $('peakChoice').hidden=true;
   $('pathGraph').replaceChildren();$('pathStats').replaceChildren();$('pathProbe').textContent='';
   if(!line)return;
   $('pathTitle').textContent=line.pair?'近邻球 '+line.pair.a+' – '+line.pair.b:
     line.direction!=null?'十字线 · '+'XYZ'[line.direction]+' 轴剖面':'沿线剖面';
   $('pathHint').textContent='正在读取原始计分单元…';
   try{
     const {from,to}=line,d=to.map((v,i)=>v-from[i]),mm=Math.hypot(...d);
     const steps=d.map((v,i)=>Math.abs(v)/Math.min(grid.spacing_mm[i],ct.spacing_mm[i]));
     if(ref){
       const info=ref.info;
       const motion=info.inverse.map(r=>Math.abs(r.reduce((sum,q,i)=>sum+q*d[i],0)));
       let min=Infinity;
       for(let j=1;j<info.offsets.length;j++)min=Math.min(min,Math.abs(info.offsets[j]-info.offsets[j-1]));
       steps.push(motion[0],motion[1],motion[2]/min);
     }
     // Refine distance along the line, never smooth the recorded cell values.
     // Keep the midpoint and limit discretisation of plateau markers on coarse CT.
     const n=line.pair?line.pair.samples-1:Math.max(2,2*Math.ceil(Math.max(mm*2,...steps)));
     if(n>32768)throw Error('该剖面需要的采样点过多，请缩短所选线段。');
     const values=[line.pair?line.pair.arms[primary()].dose:await samplePath(line,n)];
     if(serial!==lineSerial)return;
     if(values[0].length!==n+1)throw Error('剖面取样数量不一致。');
     const peaks=[peak()],units=[unit];
     if(ref){
       const rt=ref.dose;
       values.push(Array.from({length:n+1},(_,i)=>rt.sample(...lps(from.map((x,j)=>x+d[j]*i/n)))));
       peaks.push(rt.peak);units.push(rt.unit);
     }
     const pairs=line.pair?neighbourPeaks(line.pair,primary(),values[1]):values.map(reportPeakPairs);
     const groups=reportPairChoices(...pairs);
     const options=groups.map(([a,b],i)=>{
       const p=a||b,tag=!ref?'':a&&b?'双图 · ':a?'模拟 · ':'医院 · ';
       return new Option(tag+nf(mm*p.a/n)+' – '+nf(mm*p.b/n)+' mm',i);
     });
     $('peakIndex').replaceChildren(...options);
     $('peakChoice').hidden=options.length<2;
     $('pathIndex').max=n;
     plot={line,n,mm,peaks,values,units,pairs,groups};
     plotLine();$('downloadPath').disabled=$('pathIndex').disabled=false;
   }catch(e){if(serial===lineSerial)$('pathHint').textContent=e.message}
 }
 const roi=$('dualROI');
 roi.replaceChildren(...s.roiRows.map(r=>new Option(s.regionTitle(r),r.index)));
 const first=s.roiRows.find(r=>r.role==='GTV');
 if(first)roi.value=String(first.index);
 roi.onchange=()=>dvh(true);
 function renderDVH(result,intersection=false){
   const source=intersection?result.common:result;
   const fields=[source.study,source.hospital];
   const both=fields.every(f=>(f.full||intersection)&&f.dvh&&f.peak>0);
   $('dualStats').replaceChildren();$('dualGraphs').replaceChildren();
   const parent=$('dualGraphs');parent.classList.toggle('split',!both);
   const charts=both?[[0,1]]:[[0],[1]];
   for(const indices of charts){
     const card=node('div'),k=indices[0];
     if(!both)card.append(node('div',names()[k]+(fields[k].full?' · 完整覆盖':' · 仅已覆盖部分')));
     if(!fields[k].dvh||!(fields[k].peak>0))card.append(node('p',fields[k].covered?'无正峰值，不能归一化。':'未覆盖'));
     else{
       const el=svg(card,'svg',{viewBox:'0 0 760 254',role:'img','aria-label':both?'同结构剂量体积对照':names()[k]+' DVH'});
       graph(el,indices.map(i=>({values:fields[i].dvh,color:i})),100,true).remove();
     }
     parent.append(card);
   }
   const cover=f=>f.original?100*f.covered/f.original:null;
   const table=node('table'),head=table.createTHead().insertRow(),body=table.createTBody();
   for(const name of ['来源','单位','中心点覆盖率','覆盖 / 原体积 mL','均值','最高','D2','D50','D95','D98'])head.append(node('th',name));
   fields.forEach((f,i)=>{
     const row=body.insertRow();
     const coverage=f.full?'100%':!f.original?'—':(Math.floor(cover(f)*100)/100)+'%（部分）';
     for(const value of [names()[i],i?ref.dose.unit:unit,coverage,nf(f.sampled_ml,5)+' / '+nf(f.volume_ml,5),
         nf(f.mean),nf(f.max),...[2,50,95,98].map(k=>nf(f.dxx?.['D'+k]))])row.append(node('td',value));
   });
   $('dualStats').append(table);
   const partial=!result.study.full||!result.hospital.full;
   const note=$('dualStatus');
   note.textContent=intersection?'仅共同覆盖区 · 各自峰值归一 · 不推断完整结构指标':
     both?'同一 ROI · 各自峰值归一':'各自覆盖范围 · 未覆盖处不补零';
   if(partial&&result.common){
     if(result.common.covered&&result.study.peak>0&&result.hospital.peak>0){
       const toggle=node('button',intersection?'查看各自范围':'对比共同覆盖区 · '+nf(result.common.ml,5)+' mL');
       toggle.type='button';toggle.id='commonDVH';toggle.onclick=()=>renderDVH(result,!intersection);
       note.append('　',toggle);
     }else if(!result.common.covered)note.append(' · 无共同取样点');
   }
   const downloadButton=$('downloadDVH');
   downloadButton.disabled=!fields.some(f=>f.dvh);
   downloadButton.onclick=()=>{
     const rows=[];
     fields.forEach((f,j)=>{
       if(!f.dvh)return;
       f.dvh.forEach((v,i)=>{
         const t=i/(f.dvh.length-1);
         rows.push([j?'RTDOSE':'simulation',+roi.value,j?referenceUnit():'uGy_per_1e6',f.peak*t,f.peak>0?t*100:null,v,
           cover(f),f.sampled_ml,f.volume_ml,f.full?1:0,intersection?'shared_ct_centres':'individual',...identifiers()]);
       });
     });
     csv('LatticeMC-DVH',['Source','ROI_index','Unit','Dose','Dose_pct_of_own_max','Covered_volume_pct',
       'CT_center_coverage_pct','Sampled_mL','Original_mL','Full_coverage','Sampling_region',...idHeader],rows);
   };
 }
 async function dvh(want){
   const serial=++regionSerial;
   dvhOpen=!!(want&&ref);
   $('dualBox').hidden=!dvhOpen;$('dualDVH').setAttribute('aria-expanded',String(dvhOpen));
   $('downloadDVH').disabled=true;$('downloadDVH').onclick=null;
   $('dualStats').replaceChildren();$('dualGraphs').replaceChildren();
   $('dualStatus').textContent='';
   if(!dvhOpen)return;
   $('dualStatus').textContent='正在核对原始结构覆盖率…';
   const args={...ref.ref,roi:+roi.value},key=JSON.stringify([primary(),args]);
   try{
     const result=statsCache.get(key)||await api('dvh',args);
     if(serial!==regionSerial)return;
     if(statsCache.size>=48)statsCache.delete(statsCache.keys().next().value);
     statsCache.set(key,result);renderDVH(result);
   }catch(e){if(serial===regionSerial)$('dualStatus').textContent=e.message}
 }
 $('dualDVH').onclick=()=>dvh(!dvhOpen);
 $('closeDVH').onclick=()=>dvh(false);
 return {path,source(selected,line){
   ref=selected;labelKeys();path(line);dvh(dvhOpen);
 }};
}
