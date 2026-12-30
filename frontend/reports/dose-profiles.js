'use strict';
function setupDoseProfiles({$,record,profiles,arms,primary,engines,colors,nf,table,
                             name,download,bytes,coverage,locate}){
 const {locations}=record;
 const reasons={outside:'连线超出计分范围',touching:'球面相切或相交',coarse:'网格无法分辨球间区域',
   no_sample:'两球面之间没有采样点',zero_valley:'谷剂量为零',missing_voxels:'连线部分体素未存逐批数据',
   no_blocks:'此模式未保存逐批体素'};
 const lineSelect=$('lineSelect'),bandSelect=$('radialSelect'),slider=$('profileIndex');
 const selected=()=>profiles.pairs[lineSelect.value];
 const band=()=>profiles.radial[bandSelect.value];
 const L=64,R=577,T=42,B=227;
 const units='µGy / 10⁶';
 function svg(container,tag,attrs,text){
   const el=document.createElementNS('http://www.w3.org/2000/svg',tag);
   for(const [k,v] of Object.entries(attrs))el.setAttribute(k,v);
   if(text!==undefined)el.textContent=text;
   container.append(el);return el;
 }
 function empty(id,msg){
   const chart=$(id);chart.replaceChildren();
   svg(chart,'text',{x:300,y:138,'text-anchor':'middle'},msg);
 }
 function axis(id,xmax,ymin,ymax,xlabel,ylabel,shade=[]){
   const chart=$(id);chart.replaceChildren();
   if(!(ymax>ymin))ymax=ymin+1;
   const x=s=>L+(R-L)*s/xmax,y=v=>B-(B-T)*(v-ymin)/(ymax-ymin);
   const segment=(x1,y1,x2,y2,stroke,size=1,attr={})=>
     svg(chart,'line',{x1,y1,x2,y2,stroke,'stroke-width':size,...attr});
   for(const [a,b] of shade)svg(chart,'rect',{x:x(a),width:Math.max(0,x(b)-x(a)),y:T,height:B-T,fill:'#e7f4ef'});
   for(let j=0;j<=4;j++){
     const v=ymin+(ymax-ymin)*j/4,s=xmax*j/4;
     segment(L,y(v),R,y(v),'#d7e2e4');
     svg(chart,'text',{x:L-9,y:y(v)+5,'text-anchor':'end'},nf(v,3));
     svg(chart,'text',{x:x(s),y:B+21,'text-anchor':'middle'},nf(s,4));
   }
   if(ymin<0)segment(L,y(0),R,y(0),'#718590');
   svg(chart,'text',{x:L,y:20},ylabel);
   svg(chart,'text',{x:R,y:270,'text-anchor':'end'},xlabel);
   arms.forEach((a,i)=>{
     const start=R-(arms.length-i)*150;
     segment(start,15,start+21,15,colors[i],3,i?{'stroke-dasharray':'5 3'}:{});
     svg(chart,'text',{x:start+27,y:20},engines[a]);
   });
   return {chart,x,y,segment};
 }
 function read(){
   const p=selected();
   if(!p?.samples)return;
   const j=+slider.value;
   const pos=p.a_lps_mm.map((v,i)=>v+(p.b_lps_mm[i]-v)*j/(p.samples-1));
   const text=arms.map(a=>engines[a]+' '+nf(p.arms[a].dose[j],5)).join('　');
   $('profileReading').textContent='距球 '+p.a+' 为 '+nf(j*p.step_mm)+' mm　·　'+text+' '+units+
       '\nLPS ('+pos.map(v=>nf(v,6)).join(', ')+') mm';
   const marker=$('profileCursor'),x=L+(R-L)*j/(p.samples-1);
   marker.setAttribute('x1',x);marker.setAttribute('x2',x);
 }
 function chartLine(reset){
   const p=selected(),v=p?.arms[primary()];
   $('locateValley').disabled=!v?.valley;
   if($('comparePair'))$('comparePair').disabled=!p?.samples;
   $('lineCsv').disabled=!p?.samples;
   $('gradient').disabled=!p?.samples;
   $('scrub').hidden=!p?.samples;
   if(!p?.samples){
     const why=p?reasons[p.state]:'当前靶区没有近邻球对';
     $('lineHeadline').textContent=why;
     $('lineNote').textContent=p?'只有完整计分的球心连线可以搜索峰谷。':'同一靶区至少需要两个球。';
     empty('profileChart','无可用连线');return;
   }
   const grad=$('gradient').checked;
   const series=arms.map(a=>{
     const d=p.arms[a].dose;
     return grad?d.slice(1).map((b,i)=>(b-d[i])/p.step_mm):d;
   });
   let min=0,max=0;
   for(const row of series)for(const dose of row){min=Math.min(min,dose);max=Math.max(max,dose)}
   const {x,y,chart,segment}=axis('profileChart',p.length_mm,min*1.06,max*1.06,
     '距球 '+p.a+' 的距离 (mm)',grad?units+' / mm':units,
     [[0,Math.min(p.length_mm,p.radii_mm[0])],[Math.max(0,p.search_mm[1]),p.length_mm]]);
   segment(x(p.length_mm/2),T,x(p.length_mm/2),B,'#899ba7',1.4,{'stroke-dasharray':'3 4'});
   series.forEach((row,k)=>{
     const points=row.map((q,i)=>x((i+(grad ? .5 : 0))*p.step_mm)+','+y(q)).join(' ');
     svg(chart,'polyline',{points,fill:'none',stroke:colors[k],'stroke-width':2.5,
         'stroke-linejoin':'round','stroke-dasharray':k?'6 3':'none'});
   });
   const markers=grad?[{s_mm:v.gradient.s_mm,dose:v.gradient.slope}]:[v.peak_a,v.valley,v.peak_b];
   for(const m of markers.filter(Boolean))svg(chart,'circle',{cx:x(m.s_mm),cy:y(m.dose),r:5,
     fill:'#fff',stroke:colors[arms.indexOf(primary())],'stroke-width':2.5});
   segment(L,T,L,B,'#324966',1.3,{id:'profileCursor','stroke-dasharray':'5 3'});
   $('lineHeadline').textContent=grad?'最陡处 '+nf(v.gradient.slope)+' '+units+' / mm　·　距起点 '+nf(v.gradient.s_mm)+' mm':
     v.reason?reasons[v.reason]:'PVDR '+nf(v.pvdr,5)+(v.error?' ± '+nf(v.error.pvdr,3):'')+'　·　谷值 '+nf(v.valley.dose,5);
   $('lineNote').textContent=engines[primary()]+'　·　步长 '+nf(p.step_mm)+' mm，共 '+p.samples+
     ' 点。'+(v.valley?'谷值距起点 '+nf(v.valley.s_mm)+' mm。':'')+
     (v.error?'± 为固定位置的标准误。':v.uncertainty?reasons[v.uncertainty]+'，无法计算标准误。':'');
   slider.max=p.samples-1;
   if(reset)slider.value=v.valley?.index??v.mid.index;
   read();
 }

 function radial(){
   const sel=band();
   if(!sel){
     empty('radialChart','当前靶区没有晶格球');$('bands').replaceChildren();
     $('radialHeadline').textContent='没有可用球壳';return;
   }
   const rows=sel.sites.map(k=>locations[k]);
   const high=rows.at(-1).rmax_mm;
   let max=0;
   for(const r of rows)for(const a of arms){
     const v=r.stats?.[a];if(v)max=Math.max(max,v.mean+(v.se||0));
   }
   const {segment,x,y}=axis('radialChart',high,0,max*1.08,'距球心半径 (mm)',units,[[0,rows[0].rmax_mm]]);
   for(const r of rows)arms.forEach((a,k)=>{
     const stats=r.stats?.[a];
     if(!stats||stats.mean==null)return;
     const lo=x(r.rmin_mm),hi=x(r.rmax_mm),mid=(lo+hi)/2;
     segment(lo,y(stats.mean),hi,y(stats.mean),colors[k],3,k?{'stroke-dasharray':'6 3'}:{});
     if(stats.se!=null){
       const y0=y(Math.max(0,stats.mean-stats.se)),y1=y(stats.mean+stats.se);
       segment(mid,y0,mid,y1,colors[k],1.6);
       for(const v of [y0,y1])segment(mid-4,v,mid+4,v,colors[k],1.6);
     }
   });
   $('radialHeadline').textContent=name(sel.owner)+'　·　半径 '+nf(rows[0].rmax_mm)+' mm　·　'+(rows.length-1)+' 层球壳';
   table('bands',['半径 mm','覆盖',...arms.map(a=>engines[a]+' ± SE')],rows.map(r=>[
     nf(r.rmin_mm)+' – '+nf(r.rmax_mm),coverage(r),...arms.map(a=>{
       const stat=r.stats?.[a];return stat?nf(stat.mean)+' ± '+nf(stat.se,3):'—';
     })]));
 }
 function pairs(){
   const rows=Array.from(lineSelect.options,x=>profiles.pairs[x.value]);
   const a=primary();
   table('pairTable',['球对','靶区','中心距 mm','峰均值','采样谷值','PVDR ± SE','距起点 mm',
      '中点单点','中点区域均值','最陡梯度 / mm',engines[a]+' · 状态'],rows.map(p=>{
     const m=p.arms[a],r=locations[p.midpoint_site];
     return [p.a+' – '+p.b,name(p.owner),nf(p.length_mm),nf(m.peak_mean),nf(m.valley?.dose),
       m.pvdr==null?'—':nf(m.pvdr)+(m.error?' ± '+nf(m.error.pvdr,3):''),
       nf(m.valley?.s_mm),nf(m.mid?.dose),nf(r.stats?.[a]?.mean)+(r.state==='partial'?' 局部':''),
       nf(m.gradient?.slope),reasons[m.reason]||reasons[m.uncertainty]||'完整'];
   }));
   $('pairTable').querySelectorAll('tbody tr').forEach((row,i)=>{
     const b=document.createElement('button');
     b.textContent=row.cells[0].textContent;row.cells[0].replaceChildren(b);
     row.onclick=()=>{lineSelect.selectedIndex=i;choose()};
   });
 }
 function choose(){
   $('pairTable').querySelectorAll('tbody tr').forEach((row,i)=>row.setAttribute('aria-selected',i===lineSelect.selectedIndex));
   chartLine(true);
 }
 function update(){pairs();choose();radial()}
 function filter(){
   const target=$('target').value;
   for(const [el,rows,label] of [[lineSelect,profiles.pairs,r=>'球 '+r.a+' – '+r.b],
     [bandSelect,profiles.radial,r=>'球 '+r.ball]]){
     const old=el.value;
     el.replaceChildren();
     rows.forEach((r,i)=>{
       if(target==='all'||String(r.owner)===target)el.add(new Option(label(r)+' · '+name(r.owner),String(i)));
     });
     if(old!==''&&Array.from(el.options).some(o=>o.value===old))el.value=old;
     el.disabled=!el.length;
   }
   update();
 }
 $('profileCsv').disabled=!profiles.pairs.length;
 $('profileCsv').onclick=()=>download(bytes('profileTable'),'text/csv','profiles.csv');
 $('lineCsv').onclick=()=>{
   const p=selected();
   const rows=[['target_index','ball_a','ball_b','s_mm','x_lps_mm','y_lps_mm','z_lps_mm',
     ...arms.map(a=>a+'_ugy_per_million')]];
   for(let i=0;i<p.samples;i++){
     const f=i/(p.samples-1),xyz=p.a_lps_mm.map((v,j)=>v+(p.b_lps_mm[j]-v)*f);
     rows.push([p.owner,p.a,p.b,i*p.step_mm,...xyz,...arms.map(a=>p.arms[a].dose[i])]);
   }
   download('\ufeff'+rows.map(r=>r.join(',')).join('\n')+'\n','text/csv','line-'+p.a+'-'+p.b+'.csv');
 };
 $('locateValley').onclick=()=>{
   const v=selected().arms[primary()].valley;
   slider.value=v.index;read();
   const exact=locate(v.lps_mm);
   $('lineNote').textContent=exact?'十字线显示包含谷值采样点的体素中心。':'离线报告显示离谷值最近的可用切片。';
   $('geometry').scrollIntoView({block:'end',behavior:'smooth'});
 };
 $('profileChart').onclick=e=>{
   if(!selected()?.samples)return;
   const graph=$('profileChart'),pt=graph.createSVGPoint();
   pt.x=e.clientX;pt.y=e.clientY;
   const x=pt.matrixTransform(graph.getScreenCTM().inverse()).x;
   slider.value=Math.round((x-L)/(R-L)*(selected().samples-1));read();
 };
 slider.oninput=read;
 lineSelect.onchange=choose;bandSelect.onchange=radial;
 $('gradient').onchange=()=>chartLine(false);
 filter();
 return {update,filter};
}
