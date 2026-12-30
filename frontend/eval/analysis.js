'use strict';
// Read-only views of the verified dose records. Coordinates passed back to
// the CT workstation are in mm relative to the CT centre, never LPS.
(()=>{
const finite=Number.isFinite,slots=['A','B'],unit='µGy / 10⁶ 入射光子';
const fmt=(x,n=4)=>finite(x)?String(+x.toPrecision(n)):'—';
const signed=x=>finite(x)&&x>0?'+'+fmt(x):fmt(x);
const pct=x=>finite(x)?fmt(100*x,3)+'%':'—';
const sub=(b,a)=>finite(a)&&finite(b)?b-a:null;
const valid=p=>p?.length===3&&p.every(finite);
const mix=(a,b,t)=>a.map((x,i)=>t===0?x:t===1?b[i]:x+(b[i]-x)*t);
const rel=(data,p)=>valid(p)&&valid(data.geometry?.center_mm)?p.map((x,i)=>x-data.geometry.center_mm[i]):null;
const clamp=(k,n)=>Math.max(0,Math.min(n,Math.round(k)));
const reasons={outside:'计分区外',touching:'球面相切或相交',coarse:'网格无法分辨球间区',no_sample:'球间无采样点',
  zero_valley:'谷剂量为零',no_blocks:'未存逐批体素',missing_voxels:'逐批体素不全',unscored:'未计分',
  unresolved:'无采样中心',no_centres:'无采样中心',partial:'部分覆盖',full:'完整'};
function coverage(r){
  if(!r)return '无对应项';
  if(r.state==='partial'&&finite(r.coverage))return '局部 '+Math.floor(r.coverage*10000)/100+'%';
  return reasons[r.state]||'无记录';
}
function keyed(rows){
  const map=new Map();
  for(const item of rows)if(item.key)map.set(item.key,map.has(item.key)?null:item);
  return map;
}
function indexStudy(study){
  const {record={},arm}=study,locations=record.locations||[],owners=new Map(),byBall=new Map();
  for(const r of locations)if(r.role==='GTV')owners.set(r.owner,r.label);
  const cores=locations.filter(r=>r.role==='site'&&r.kind==='core').map(row=>{
    const i=row.a-1,p=record.config?.points?.[i]??row.center,stats=row.stats?.[arm];
    if(!owners.has(row.owner))owners.set(row.owner,'靶区 '+(row.owner+1));
    const key=valid(p)&&row.rmax_mm>0?JSON.stringify([row.owner,...p,row.rmax_mm]):null;
    const core={i,p,key,row,stats,owner:row.owner,mean:stats?.mean,full:row.state==='full'&&finite(stats?.mean)};
    byBall.set(row.a,core);
    return core;
  });
  // Ball numbers are local to a plan. A match must describe the same two
  // physical sampling regions, allowing for a reversed neighbour order.
  const pairs=(record.profiles?.pairs||[]).map((row,i)=>{
    const a=byBall.get(row.a),b=byBall.get(row.b);
    const key=a?.key&&b?.key?JSON.stringify([a.key,b.key].sort()):null;
    return {i,row,key,a,b,owner:row.owner,v:row.arms?.[arm]};
  });
  const bounds=byTarget(cores);
  return {study,owners,cores,pairs,bounds,coreMap:keyed(cores),pairMap:keyed(pairs)};
}
// Descriptive Tukey fences, separately by target. Type 7 quartiles use
// linear interpolation between ranks. A flagged core is not a failed plan.
const minCount=8;
function byTarget(cores){
  const groups=new Map();
  for(const core of cores){
    if(!groups.has(core.owner))groups.set(core.owner,[]);
    if(core.full)groups.get(core.owner).push(core.mean);
  }
  const bounds=new Map();
  for(const [owner,values] of groups){
    const n=values.length,block={n};
    if(n>=minCount){
      values.sort((a,b)=>a-b);
      const quartile=f=>{
        const rank=(n-1)*f,i=Math.floor(rank);
        return values[i]+(values[i+1]-values[i])*(rank-i);
      };
      const q1=quartile(.25),q3=quartile(.75),iqr=q3-q1;
      Object.assign(block,{low:q1-1.5*iqr,high:q3+1.5*iqr,iqr});
    }
    bounds.set(owner,block);
  }
  for(const core of cores){
    const b=core.bounds=bounds.get(core.owner);
    core.flag=!core.full||b.n<minCount?null:core.mean>b.high?1:core.mean<b.low?-1:0;
  }
  return bounds;
}
const flags=new WeakMap();
function outliers(study){
  if(!study?.record)return new Set();
  let cached=flags.get(study);
  if(!cached||cached.arm!==study.arm||cached.record!==study.record){
    const selected=new Set(indexStudy(study).cores.filter(c=>c.flag).map(c=>c.i));
    cached={arm:study.arm,record:study.record,selected};flags.set(study,cached);
  }
  return cached.selected;
}
function match(model,primary,item,kind){
  const other=model[1-primary];
  if(!other||!item.key||model[primary][kind].get(item.key)!==item)return null;
  return other[kind].get(item.key)??null;
}
const filtered=(rows,owner)=>owner==null?rows:rows.filter(r=>r.owner===owner);
function distribution(index,owner){
  // Descriptive population spread of fully sampled core means. Each core
  // contributes once; this is not the mass mean of the union or an SE.
  const all=filtered(index.cores,owner),values=all.filter(r=>r.full).map(r=>r.mean),n=values.length;
  const mean=n?values.reduce((sum,x)=>sum+x,0)/n:null;
  const sd=n>=2?Math.sqrt(values.reduce((sum,x)=>sum+(x-mean)**2,0)/n):null;
  const ratio=index.study.record?.ratios?.find(r=>r.owner===owner);
  return {n,total:all.length,mean,sd,cv:finite(sd)&&mean>0?sd/mean:null,
    low:n?Math.min(...values):null,high:n?Math.max(...values):null,
    regionRatio:ratio?.complete?ratio.stats?.[index.study.arm]?.mean:null};
}
function ballRows(model,primary,owner){
  const summary=model.map(m=>distribution(m,owner)),avg=summary[primary].mean;
  const rows=filtered(model[primary].cores,owner).map(core=>{
    const peer=match(model,primary,core,'coreMap');
    const [a,b]=primary?[peer,core]:[core,peer];
    const delta=a?.full&&b?.full?b.mean-a.mean:null;
    return {core,a,b,delta,deviation:core.full&&avg>0?(core.mean-avg)/avg:null};
  });
  return {summary,rows};
}
function pairRows(model,primary,owner){
  return filtered(model[primary].pairs,owner).map(item=>{
    const peer=match(model,primary,item,'pairMap');
    const [a,b]=primary?[peer,item]:[item,peer];
    return {item,a,b,delta:sub(b?.v?.pvdr,a?.v?.pvdr)};
  });
}
function ordered(rows,get,descending){
  if(!get)return rows;
  return rows.slice().sort((a,b)=>{
    const x=get(a),y=get(b);
    if(!finite(x)||!finite(y))return Number(finite(y))-Number(finite(x));
    return descending?y-x:x-y;
  });
}
function pairTrace(data,selected,primary){
  const {item,a,b}=selected,{row,v}=item;
  const start=item.a?.p??rel(data,row.a_lps_mm),end=item.b?.p??rel(data,row.b_lps_mm);
  const traces=data.studies.map((_,k)=>{
    const entry=k?b:a,values=entry?.v?.dose;
    if(!values?.length||values.length!==entry.row.samples)return null;
    const reverse=entry.a?.key!==item.a?.key;
    return reverse?Array.from(values).reverse():values;
  });
  const n=Math.max(0,(row.samples||0)-1);
  if(!n)traces.fill(null);
  function point(i){
    if(!(n>0)||!valid(start)||!valid(end))return null;
    return mix(start,end,i/n);
  }
  const marks=[v?.peak_a,v?.valley,v?.peak_b].filter(m=>finite(m?.index)&&finite(m.dose));
  return {traces,n,point,marks,primary,mm:row.length_mm,step:row.step_mm,start,end,shade:row.search_mm,
    first:v?.valley?.index??v?.mid?.index??0,note:row.state==='full'?'无归档读数':reasons[v?.reason||row.state]||'无归档读数'};
}
function lineEnds(data,state,axis){
  if(state.line?.length===2&&state.line.every(valid))return state.line;
  if(state.drawing||state.line?.length===1||!valid(state.p))return null;
  const axes=data.studies.map(s=>s.axes?.[axis]).filter(a=>a?.length);
  if(!axes.length)return null;
  const start=state.p.slice(),end=state.p.slice();
  start[axis]=Math.min(...axes.map(a=>a[0]));
  end[axis]=Math.max(...axes.map(a=>a[a.length-1]));
  return [start,end];
}
function lineTrace(data,ends){
  if(!ends)return null;
  const [start,end]=ends,d=end.map((v,i)=>v-start[i]),mm=Math.hypot(...d);
  if(!(mm>0))return {note:'起点与终点重合'};
  // The shared path has both endpoints and the exact midpoint. Sample
  // each dose volume in physical space; never fill an uncovered gap.
  let half=2*mm;
  for(const study of data.studies)d.forEach((v,i)=>{
    const pitch=study.spacing_mm?.[i]??study.grid?.spacing_mm?.[i];
    if(pitch>0)half=Math.max(half,Math.abs(v)/pitch);
  });
  const n=2*Math.ceil(half);
  if(n>32768)return {note:'采样点过多，请缩短剖面'};
  const step=mm/n,point=i=>mix(start,end,i/n);
  const traces=data.studies.map((_,k)=>Array.from({length:n+1},(_,i)=>data.sample(point(i),slots[k],true)));
  const stats=traces.map(values=>{
    let count=0,min=null,max=null,slope=null,total=0;
    values.forEach((dose,i)=>{
      if(!finite(dose))return;
      count++;total+=dose;
      if(!min||min.dose>dose)min={i,dose};
      if(!max||max.dose<dose)max={i,dose};
      if(i&&finite(values[i-1])){
        const rate=(dose-values[i-1])/step;
        if(!slope||Math.abs(rate)>Math.abs(slope.rate))slope={i:i-.5,rate};
      }
    });
    return {count,min,max,slope,mean:count?total/count:null};
  });
  return {start,end,mm,n,step,traces,stats,point,first:n/2,note:'全线未覆盖'};
}
function nearest(trace,p){
  if(!trace?.n||!valid(trace.start)||!valid(trace.end)||!valid(p))return trace?.first||0;
  const d=trace.end.map((v,i)=>v-trace.start[i]);
  const t=d.reduce((sum,v,i)=>sum+v*(p[i]-trace.start[i]),0)/trace.mm**2;
  const q=mix(trace.start,trace.end,t);
  if(t<0||t>1||Math.hypot(...q.map((x,i)=>x-p[i]))>1e-5)return trace.first;
  return clamp(trace.n*t,trace.n);
}
function reading(plot,i){
  // Never subtract values at different sample positions on unequal grids.
  return plot.traces.map(values=>{
    if(!values?.length)return null;
    const k=plot.dvh?i:i*(values.length-1)/plot.n;
    return Math.abs(k-Math.round(k))<1e-7?values[Math.round(k)]:null;
  });
}
function dvhTrace(items){
  const traces=items.map(r=>r?.values?.dvh?.length===101?r.values.dvh:null);
  return {traces,dvh:true,n:100,first:95,full:items.every(r=>r?.state==='full'),note:'所选结构未覆盖'};
}
function csvCell(value){
  if(value==null||typeof value==='number'&&!finite(value))return '';
  if(typeof value==='number')return String(value);
  const s=String(value);
  return '"'+(/^\s*[=+\-@]/.test(s)?"'":'')+s.replaceAll('"','""')+'"';
}
function encode(rows){return '\ufeff'+rows.map(row=>row.map(csvCell).join(',')).join('\r\n')+'\r\n';}

function save(name,rows){
  const file=new Blob([encode(rows)],{type:'text/csv;charset=utf-8'});
  const a=document.createElement('a'),url=URL.createObjectURL(file);
  a.download='LatticeMC-'+name+'.csv';a.href=url;a.click();
  setTimeout(()=>URL.revokeObjectURL(url),1500);
}
function node(tag,cls,label){
  const el=document.createElement(tag);
  if(cls)el.className=cls;
  if(label!=null)el.textContent=label;
  return el;
}
function btn(label,title,run,cls=''){
  const b=node('button',cls,label);
  b.type='button';b.title=title;b.setAttribute('aria-label',title);b.onclick=run;
  return b;
}
function glyph(path){
  const ns='http://www.w3.org/2000/svg',svg=document.createElementNS(ns,'svg'),p=document.createElementNS(ns,'path');
  svg.setAttribute('viewBox','0 0 16 16');svg.setAttribute('aria-hidden','true');
  p.setAttribute('d',path);svg.append(p);return svg;
}
function choose(title,entries,value,change){
  const el=node('select');el.setAttribute('aria-label',title);el.title=title;
  for(const [key,text] of entries){
    const opt=node('option','',text);opt.value=key;el.append(opt);
  }
  el.value=String(value);el.disabled=!entries.length;el.onchange=()=>change(el.value);
  return el;
}
function fill(el,value){
  if(el.textContent!==value)el.textContent=value;
}
function put(parent,value,tag='td'){
  const cell=node(tag);
  if(value&&typeof value==='object')cell.append(value);
  else cell.textContent=value??'—';
  parent.append(cell);return cell;
}
function sheet(head,cls=''){
  const table=node('table',cls),thead=node('thead'),tr=node('tr'),body=node('tbody');
  head.forEach(h=>put(tr,h,'th'));
  thead.append(tr);table.append(thead,body);
  return {table,head:tr,body,add(values){
    const row=node('tr');
    values.forEach(v=>put(row,v));body.append(row);return row;
  }};
}
const colors=['#58e1d4','#ffbe69'];
function paint(canvas,plot,cursor,primary,sqrt){
  const w=canvas.clientWidth,h=canvas.clientHeight;
  if(w<100||h<55)return null;
  const dpi=Math.max(1,Math.min(3,window.devicePixelRatio||1));
  const width=Math.round(w*dpi),height=Math.round(h*dpi);
  if(canvas.width!==width)canvas.width=width;
  if(canvas.height!==height)canvas.height=height;
  const ctx=canvas.getContext('2d');
  ctx.setTransform(width/w,0,0,height/h,0,0);ctx.clearRect(0,0,w,h);
  ctx.font='12px "Segoe UI","Microsoft YaHei UI",sans-serif';
  ctx.textBaseline='middle';ctx.lineJoin='round';
  function label(x,y,text,align='left',color='#c7d8e6'){
    ctx.fillStyle=color;ctx.textAlign=align;ctx.fillText(text,x,y);
  }
  function segment(x,y,u,v,color='#344b60',dash=[]){
    ctx.lineWidth=1;ctx.strokeStyle=color;ctx.setLineDash(dash);
    ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(u,v);ctx.stroke();
  }
  let max=-Infinity;
  for(const values of plot.traces||[])if(values)for(const x of values)if(finite(x))max=Math.max(max,x);
  if(!finite(max)){label(w/2,h/2,plot.note||'无读数','center');return null;}
  const dvh=plot.dvh,top=10,bottom=h-22,yMax=dvh?100:max>0?max*1.07:1,xMax=dvh?(max>0?max*1.03:1):plot.mm;
  const left=dvh?46:Math.max(47,Math.ceil(ctx.measureText(fmt(yMax,3)).width+13)),right=w-24;
  const X=x=>left+(right-left)*(sqrt&&dvh?Math.sqrt(x/xMax):x/xMax);
  const Y=y=>bottom-(bottom-top)*y/yMax;
  if(plot.shade){
    ctx.fillStyle='#244356';
    const [u,v]=plot.shade;
    ctx.fillRect(left,top,X(Math.min(u,xMax))-left,bottom-top);
    ctx.fillRect(X(Math.max(0,v)),top,right-X(Math.max(0,v)),bottom-top);
    segment(X(xMax/2),top,X(xMax/2),bottom,'#8ea7bc',[3,4]);
  }
  const nx=Math.min(8,Math.max(2,Math.floor((right-left)/64))),ny=bottom-top<82?2:4;
  for(let j=0;j<=nx;j++){
    const x=xMax*(j/nx)**(sqrt&&dvh?2:1);
    segment(X(x),top,X(x),bottom);
    label(X(x),bottom+12,fmt(x,3),j===nx?'right':'center');
  }
  for(let j=0;j<=ny;j++){
    const y=yMax*j/ny;
    segment(left,Y(y),right,Y(y),j?'#3a5065':'#7890a6');
    label(left-7,Y(y),fmt(y,3)+(dvh?'%':''),'right');
  }
  if(!dvh)label(w-2,bottom+12,'mm','right');
  const dot=(x,y,r,color,inside)=>{
    ctx.beginPath();ctx.arc(x,y,r,0,2*Math.PI);ctx.fillStyle=inside;ctx.fill();
    ctx.setLineDash([]);ctx.strokeStyle=color;ctx.lineWidth=1.6;ctx.stroke();
  };
  plot.traces.forEach((values,k)=>{
    if(!values?.length)return;
    ctx.strokeStyle=colors[k];ctx.lineWidth=k===primary?2.1:1.8;ctx.setLineDash(k?[6,3]:[]);
    ctx.beginPath();
    let open=false;
    if(dvh&&finite(values[100])){ctx.moveTo(left,top);open=true;}
    const isolated=[];
    for(let j=0;j<values.length;j++){
      const i=dvh?100-j:j,v=values[i];
      if(!finite(v)){open=false;continue;}
      const x=X(dvh?v:i*xMax/(values.length-1)),y=Y(dvh?i:v);
      if(open)ctx.lineTo(x,y);else ctx.moveTo(x,y);
      if(!open&&!finite(values[i+1]))isolated.push([x,y]);
      open=true;
    }
    ctx.stroke();
    isolated.forEach(([x,y])=>dot(x,y,1.8,colors[k],colors[k]));
  });
  for(const m of plot.marks||[])dot(X(m.s_mm),Y(m.dose),3.4,colors[primary],'#112435');
  if(dvh)segment(left,Y(cursor),right,Y(cursor),'#b5cce0',[4,3]);
  else segment(X(cursor*plot.step),top,X(cursor*plot.step),bottom,'#b5cce0',[4,3]);
  reading(plot,cursor).forEach((v,k)=>{
    if(finite(v))dot(X(dvh?v:cursor*plot.step),Y(dvh?cursor:v),3.2,'#122332',colors[k]);
  });
  return (x,y)=>dvh?clamp(100*(bottom-y)/(bottom-top),100):clamp(plot.n*(x-left)/(right-left),plot.n);
}
function chart(container,action){
  const box=node('div','eva-chart'),canvas=node('canvas'),legend=node('div','eva-reading');
  const distance=node('span'),cells=slots.map(k=>node('span','eva-key eva-'+k)),difference=node('span');
  legend.append(distance,...cells,difference);box.append(legend,canvas);container.append(box);
  canvas.tabIndex=0;
  let plot=null,primary=0,sqrt=false,base=0,cursor=0,hit=null;
  function show(i,force=false){
    if(!plot||!force&&cursor===i)return;
    cursor=i;
    hit=paint(canvas,plot,i,primary,sqrt);
    legend.hidden=!plot.n||!plot.traces?.some(v=>v?.length);
    if(legend.hidden){canvas.setAttribute('aria-label',plot.note||'无读数');return;}
    const vals=reading(plot,i);
    fill(distance,plot.dvh?'D'+i:fmt(i*plot.step)+' mm');
    cells.forEach((cell,k)=>{
      cell.hidden=k>=vals.length;
      fill(cell,slots[k]+' '+fmt(vals[k],5));
    });
    const diff=plot.dvh&&!plot.full?null:sub(vals[1],vals[0]);
    difference.hidden=!finite(diff);
    fill(difference,finite(diff)?'B−A '+signed(diff):'');
    canvas.setAttribute('aria-label',(plot.dvh?'剂量体积直方图':'沿线剖面')+'，'+distance.textContent+'，'+
      vals.map((v,k)=>slots[k]+' '+fmt(v,5)).join('，')+' '+unit);
  }
  function pick(e,commit){
    if(!hit)return;
    const rect=canvas.getBoundingClientRect();
    const i=hit(e.clientX-rect.left,e.clientY-rect.top);
    show(i);
    if(commit){base=i;action(i);}
  }
  canvas.onpointermove=e=>pick(e,false);canvas.onclick=e=>pick(e,true);
  canvas.onpointerleave=()=>show(base);
  canvas.onkeydown=e=>{
    if(!hit)return;
    const to={ArrowLeft:cursor-1,ArrowRight:cursor+1,ArrowUp:cursor+1,ArrowDown:cursor-1,Home:0,End:plot.n};
    if(!(e.key in to))return;
    e.preventDefault();e.stopPropagation();
    base=clamp(to[e.key],plot.n);show(base);action(base);
  };
  const resize=new ResizeObserver(()=>show(cursor,true));
  resize.observe(canvas);
  return {box,clear(){
      hit=plot=null;box.hidden=true;
      for(const part of [distance,...cells,difference])fill(part,'');
      canvas.removeAttribute('aria-label');
      if(canvas.width)canvas.getContext('2d').clearRect(0,0,canvas.width,canvas.height);
    },
    set(next,k,pos,scale=false){
      box.hidden=false;
      const redraw=plot!==next||primary!==k||sqrt!==scale;
      plot=next;primary=k;sqrt=scale;
      if(redraw||pos!==base){base=pos;show(pos,true);}
    },
    destroy(){resize.disconnect();hit=plot=null;}
  };
}

function provenance(studies){
  const header=[],values=[];
  studies.forEach((s,k)=>{
    header.push(...['result','arm','digest','photons'].map(key=>slots[k]+'_'+key));
    values.push(s.id,s.arm,s.digest,s.photons);
  });
  return rows=>rows.map((r,i)=>r.concat(i?values:header));
}
function dvhCSV(data){
  const rows=[['ROI_index','ROI','role','source','coverage_state','coverage_fraction','sampled_mL','cells',
    'mass_mean_uGy_per_1e6','mean_SE_uGy_per_1e6','RSE_fraction','volume_mean_uGy_per_1e6',
    ...Array.from({length:101},(_,i)=>'D'+i+'_uGy_per_1e6')]];
  for(const roi of data.presets)roi.items.forEach((r,i)=>{
    const v=r.values;
    rows.push([roi.index,roi.label,roi.role,slots[i],r.state,r.coverage,r.volume_ml,r.cells,
      v?.mean,v?.se,v?.rse,v?.volume_mean,...(v?.dvh||Array(101).fill(null))]);
  });
  return provenance(data.studies)(rows);
}
function lineCSV(data,trace){
  const rows=[['distance_mm','x_rel_mm','y_rel_mm','z_rel_mm',...data.studies.map((_,i)=>slots[i]+'_uGy_per_1e6'),
    ...(data.studies.length>1?['B_minus_A_uGy_per_1e6']:[])]];
  for(let i=0;i<=trace.n;i++){
    const vals=reading(trace,i);
    rows.push([i*trace.step,...trace.point(i),...vals,...(vals.length>1?[sub(vals[1],vals[0])]:[])]);
  }
  return provenance(data.studies)(rows);
}
function pairsCSV(data,rows,primary){
  const result=[['selection','source','target_index','ball_a','ball_b','length_mm','step_mm','samples','state',
    'peak_a_uGy_per_1e6','peak_b_uGy_per_1e6','mean_peak_uGy_per_1e6','valley_uGy_per_1e6','valley_mm',
    'valley_x_LPS_mm','valley_y_LPS_mm','valley_z_LPS_mm','PVDR','PVDR_SE_fixed_sites','uncertainty',
    'midpoint_uGy_per_1e6','steepest_gradient_uGy_per_1e6_per_mm','B_minus_A_PVDR']];
  for(const item of rows)[item.a,item.b].forEach((entry,k)=>{
    if(!entry)return;
    const {row,v}=entry;
    result.push([slots[primary],slots[k],row.owner,row.a,row.b,row.length_mm,row.step_mm,row.samples,v?.reason||row.state,
      v?.peak_a?.dose,v?.peak_b?.dose,v?.peak_mean,v?.valley?.dose,v?.valley?.s_mm,...(v?.valley?.lps_mm||[null,null,null]),
      v?.pvdr,v?.error?.pvdr,v?.uncertainty,v?.mid?.dose,v?.gradient?.slope,item.delta]);
  });
  return provenance(data.studies)(result);
}
function pairSamplesCSV(data,selected){
  const result=[['source','target_index','ball_a','ball_b','sample','distance_mm','x_LPS_mm','y_LPS_mm','z_LPS_mm',
    'archived_uGy_per_1e6','marker','PVDR','PVDR_SE_fixed_sites']];
  [selected.a,selected.b].forEach((entry,k)=>{
    if(!entry?.v?.dose?.length)return;
    const {row,v}=entry;
    v.dose.forEach((dose,i)=>{
      const p=mix(row.a_lps_mm,row.b_lps_mm,i/(row.samples-1)),valley=v.valley?.index===i;
      result.push([slots[k],row.owner,row.a,row.b,i,row.step_mm*i,...p,dose,
        ['peak_a','valley','peak_b','mid'].filter(key=>v[key]?.index===i).join('|'),
        valley?v.pvdr:null,valley?v.error?.pvdr:null]);
    });
  });
  return provenance(data.studies)(result);
}
function ballsCSV(data,group,primary,owner){
  const result=[['selection','group_owner','source','target_index','ball','x_rel_mm','y_rel_mm','z_rel_mm','radius_mm',
    'coverage_state','cells','core_mean_uGy_per_1e6','core_SE_uGy_per_1e6','RSE_fraction','vs_group_mean_fraction',
    'B_minus_A_uGy_per_1e6','complete_cores','total_cores','equal_core_mean_uGy_per_1e6','population_SD_uGy_per_1e6',
    'CV_fraction','min_uGy_per_1e6','max_uGy_per_1e6','core_union_to_midpoint_union_ratio',
    'target_complete_cores','Tukey_Q1_minus_1.5IQR','Tukey_Q3_plus_1.5IQR','screen_status']];
  for(const item of group.rows)[item.a,item.b].forEach((r,k)=>{
    if(!r)return;
    const s=group.summary[k];
    result.push([slots[primary],owner??'all',slots[k],r.owner,r.i+1,...(r.p||[null,null,null]),r.row.rmax_mm,
      r.row.state,r.row.cells,r.mean,r.stats?.se,r.stats?.rse,r.full&&s.mean>0?(r.mean-s.mean)/s.mean:null,
      item.delta,s.n,s.total,s.mean,s.sd,s.cv,s.low,s.high,s.regionRatio,r.bounds.n,r.bounds.low,r.bounds.high,
      !r.full?'not_fully_scored':r.flag==null?'n_below_8':r.flag>0?'high':r.flag<0?'low':'inside']);
  });
  return provenance(data.studies)(result);
}

const tabs=[['dvh','DVH','剂量体积直方图'],['line','画线剖面','穿十字线或自定线段'],
  ['pairs','近邻 PVDR','近邻球对峰谷剂量比'],['balls','逐球评价','逐球核心剂量与均匀性']];
function create(root,change){
  const top=node('div','eva-top'),nav=node('div','eva-tabs'),tools=node('div','eva-tools'),tail=node('div','eva-actions');
  const main=node('div','eva-main'),side=node('div','eva-side'),above=node('div','eva-details'),grid=node('div','eva-grid');
  const below=node('div','eva-note'),unitLabel=node('span','eva-unit',unit);
  let data,state,model=[],primary=0,owner=null,tab='',axis=0,percent=95,sqrt=false;
  let sort={},tableRows=new Map(),last=null,viewKey='',contentKey='',trace=null,selected=null;
  let pairList=[],ballGroup=null,drawButton,axisChoice,clearLine,roiChoice,sqrtButton;
  const chartView=chart(main,i=>{
    if(tab==='dvh'){percent=i;return;}
    locate(trace?.point?.(i));
  });
  function locate(p,extra={}){
    if(valid(p))change({p:Array.from(p),...extra});
  }
  function chooseTab(id){
    if(!state||id===tab)return;
    const patch={tab:id};
    if(id!=='line'&&state.drawing){patch.drawing=false;patch.line=[];}
    if(id==='pairs'&&model[primary]?.pairs.length){
      patch.pair=model[primary].pairs[state.pair]?.i??0;patch.ball=-1;
    }
    change(patch);
  }
  const tabButtons=tabs.map(([id,text,title])=>{
    const button=btn(text,title,()=>chooseTab(id));
    button.dataset.tab=id;nav.append(button);
    return button;
  });
  nav.setAttribute('role','group');nav.setAttribute('aria-label','剂量分析视图');
  const csv=btn('CSV','导出分析表 CSV',()=>exportTable(),'eva-export');
  csv.prepend(glyph('M8 2v8m-3-3 3 3 3-3M3 10v3h10v-3'));
  const grow=btn('','扩展分析面板',()=>change({large:!state?.large}),'eva-icon');
  const fold=btn('','折叠分析面板',()=>change({collapsed:true}),'eva-icon');
  fold.append(glyph('M3 6l5 5 5-5'));
  tail.append(unitLabel,csv,grow,fold);top.append(nav,tools,tail);
  side.append(above,grid,below);main.append(side);
  const hadClass=root.classList.contains?.('ev-analysis'),wasInert=!!root.inert;
  root.classList.add('ev-analysis');root.replaceChildren(top,main);
  function exportTable(){
    if(!data||csv.disabled)return;
    if(tab==='dvh')save('DVH',dvhCSV(data));
    if(tab==='line'&&trace?.n)save('line',lineCSV(data,trace));
    if(tab==='pairs')save('neighbours',pairsCSV(data,pairList,primary));
    if(tab==='balls')save('cores',ballsCSV(data,ballGroup,primary,owner));
  }
  function resetTable(){
    grid.replaceChildren();above.replaceChildren();below.replaceChildren();
    tableRows.clear();last=null;trace=selected=ballGroup=null;pairList=[];
    chartView.clear();contentKey='';
  }
  function refresh(){viewKey='';draw(data,state);}
  function setup(){
    resetTable();tools.replaceChildren();
    root.dataset.analysis=tab;
    tabButtons.forEach((b,i)=>b.setAttribute('aria-pressed',String(tabs[i][0]===tab)));
    if(tab==='dvh'){
      roiChoice=choose('主结构',data.presets.map(r=>[r.index,r.label]),state.roi,v=>change({roi:Number(v)}));
      sqrtButton=btn('√x','剂量轴切换为平方根刻度',()=>{sqrt=!sqrt;draw(data,state);});
      tools.append(roiChoice,sqrtButton);
    }else if(tab==='line'){
      axisChoice=choose('穿十字线的剖面轴',[[0,'X 轴'],[1,'Y 轴'],[2,'Z 轴'],[-1,'自定线段']],axis,v=>{
        if(v==='-1'){axisChoice.value=String(axis);change({line:[],drawing:true,pair:-1,ball:-1});return;}
        axis=Number(v);
        if(state.line?.length||state.drawing)change({line:[],drawing:false});
        else draw(data,state);
      });
      drawButton=btn('画线','在影像上选择剖面起点和终点',()=>change({line:[],drawing:!state.drawing,pair:-1,ball:-1}));
      clearLine=btn('清除','清除自定剖面并返回穿十字线的剖面',()=>change({line:[],drawing:false}));
      tools.append(axisChoice,drawButton,clearLine);
    }else{
      const group=choose('按靶区筛选',[['','所有靶区'],...model[primary].owners],owner??'',v=>{
        owner=v===''?null:Number(v);
        const rows=filtered(model[primary][tab==='balls'?'cores':'pairs'],owner);
        if(tab==='pairs'&&!rows.some(r=>r.i===state.pair))change({pair:rows[0]?.i??-1,ball:-1});
        else if(tab==='balls'&&!rows.some(r=>r.i===state.ball)&&state.ball>=0)change({ball:-1});
        else refresh();
      });
      tools.append(node('b','eva-origin eva-'+slots[primary],slots[primary]),group);
      if(tab==='pairs'){
        const raw=btn('剖面 CSV','导出选中球对的原始剖面采样点',()=>{
          if(selected)save('neighbour-samples',pairSamplesCSV(data,selected));
        });
        raw.disabled=true;tools.append(raw);
      }
    }
  }
  function pickRow(i){
    const row=tableRows.get(i);
    if(row===last)return;
    if(last)last.removeAttribute('aria-selected');
    if(row){
      row.setAttribute('aria-selected','true');
      const top=row.offsetTop,header=row.closest('table').tHead.offsetHeight;
      if(top<grid.scrollTop+header)grid.scrollTop=Math.max(0,top-header);
      else if(top+row.offsetHeight>grid.scrollTop+grid.clientHeight)
        grid.scrollTop=top+row.offsetHeight-grid.clientHeight;
    }
    last=row;
  }
  function listing(columns,rows,render,empty){
    const current=sort[tab]||{},chosen=current.key?columns.find(c=>c.key===current.key):null;
    const result=ordered(rows,chosen?.get,current.desc);
    const table=sheet(columns.map(({key,title,get,hint})=>{
      if(!get)return title;
      const active=current.key===key;
      return btn(title+(active?(current.desc?' ↓':' ↑'):''),hint||'按'+title+'排序',()=>{
        sort[tab]={key,desc:active?!current.desc:key!=='index'};
        contentKey='';draw(data,state);
      },'eva-sort');
    }));
    columns.forEach((c,i)=>{
      if(c.hint)table.head.children[i].title=c.hint;
      if(c===chosen)table.head.children[i].setAttribute('aria-sort',current.desc?'descending':'ascending');
    });
    tableRows.clear();last=null;
    for(const r of result){
      const {id,values,select,flag}=render(r),row=table.add(values);
      if(flag)row.dataset.flag=flag;
      row.onclick=select;
      tableRows.set(id,row);
    }
    grid.replaceChildren(result.length?table.table:node('div','eva-empty',empty));grid.scrollTop=0;
    return result;
  }
  function drawDVH(){
    const roi=data.presets.find(r=>r.index===Number(state.roi))||data.presets[0];
    const key='roi/'+roi?.index;
    if(contentKey!==key){
      resetTable();contentKey=key;csv.disabled=!roi;
      csv.title='导出全部结构的 DVH 和区域统计 CSV';
      if(!roi){grid.append(node('div','eva-empty','未记录结构'));return;}
      roiChoice.value=String(roi.index);
      const items=roi.items;trace=dvhTrace(items);
      const metric=[['mean','均值'],['d2','D2'],['d50','D50'],['d95','D95'],['d98','D98']];
      const primaryTable=sheet(['来源',...metric.map(([k,label],i)=>i?btn(label,'定位 '+label,()=>{
        percent=Number(k.slice(1));draw(data,state);
      },'eva-sort'):label)]);
      const details=sheet(['来源','覆盖','体积 mL','均值 SE','RSE'],'eva-secondary');
      items.forEach((r,i)=>{
        const badge=()=>node('b','eva-key eva-'+slots[i],slots[i]);
        primaryTable.add([badge(),...metric.map(([k])=>fmt(r.values?.[k]))]);
        const row=details.add([badge(),coverage(r),fmt(r.volume_ml),fmt(r.values?.se,3),pct(r.values?.rse)]);
        if(r.state!=='full')row.children[1].className='eva-warn';
      });
      if(items.length===2&&trace.full&&roi.delta)primaryTable.add(['B−A',...metric.map(([k])=>signed(roi.delta[k]))]);
      grid.append(primaryTable.table,details.table);
      if(!trace.full){
        const notes=items.map((r,i)=>slots[i]+' '+coverage(r));
        above.append(node('span','eva-warn',notes.join(' · ')+' · 仅已覆盖体积'));
      }
    }
    if(!trace)return;
    sqrtButton.setAttribute('aria-pressed',String(sqrt));
    sqrtButton.title=sqrt?'平方根剂量轴，点击切换到线性刻度':'线性剂量轴，点击切换到平方根刻度';
    chartView.set(trace,primary,percent,sqrt);
  }
  function drawLine(){
    const ends=lineEnds(data,state,axis),key=JSON.stringify([ends,state.line?.length,!!state.drawing]);
    if(key!==contentKey){
      resetTable();contentKey=key;trace=lineTrace(data,ends);
      const custom=!!state.line?.length||state.drawing;
      axisChoice.value=String(custom?-1:axis);
      fill(drawButton,state.drawing?'取消':'画线');
      drawButton.setAttribute('aria-pressed',String(!!state.drawing));
      drawButton.setAttribute('aria-label',state.drawing?'取消画线':'在影像上选择剖面起点和终点');
      clearLine.disabled=!custom;csv.disabled=!trace?.n;csv.title='导出剖面逐点剂量与 CT 相对坐标';
      if(!trace?.n){
        const text=trace?.note||(state.drawing?'请在影像上选择'+(state.line?.length?'终点':'起点'):'无法取得剖面');
        grid.append(node('div','eva-empty',text));return;
      }
      const {stats,n,step,mm}=trace;
      above.append(btn('起点','定位起点',()=>locate(trace.start)),btn('终点','定位终点',()=>locate(trace.end)),
        node('span','',fmt(mm)+' mm · 步长 '+fmt(step,3)+' mm'));
      const statsTable=sheet(['取样',...stats.map((_,i)=>slots[i])]);
      const row=(label,fn)=>statsTable.add([label,...stats.map(fn)]);
      row('覆盖点数',s=>s.count+' / '+(n+1));
      function jump(point,text){
        return point?btn(text,'定位至 '+fmt(point.i*step)+' mm',()=>locate(trace.point(point.i)),'eva-jump'):'—';
      }
      row('最高值',s=>jump(s.max,fmt(s.max?.dose,5)));
      row('最低值',s=>jump(s.min,fmt(s.min?.dose,5)));
      row('采样均值',s=>fmt(s.mean,5));
      row('最陡梯度 / mm',s=>jump(s.slope,signed(s.slope?.rate)));
      grid.append(statsTable.table);
      if(stats.some(s=>s.count<n+1))below.append(node('span','eva-warn','未覆盖处断线 · 仅统计已覆盖点'));
    }
    if(trace?.n)chartView.set(trace,primary,nearest(trace,state.p));
  }

  function pairPatch(entry){
    const {item}=entry,v=item.v;
    const p=rel(data,v?.valley?.lps_mm||v?.mid?.lps_mm);
    change({pair:item.i,ball:-1,showPairs:true,...(p?{p}:{})});
  }
  function drawPairs(){
    const both=model.length>1;
    if(contentKey!=='pairs'){
      resetTable();contentKey='pairs';
      const fields=[
        {key:'index',title:'球对',get:r=>r.item.i},
        {key:'length',title:'距 mm',get:r=>r.item.row.length_mm,hint:'球心距离 mm'},
        {key:'peak',title:'峰均值',get:r=>r.item.v?.peak_mean},
        {key:'valley',title:'谷值',get:r=>r.item.v?.valley?.dose}];
      model.forEach((_,k)=>fields.push({key:'pvdr'+k,title:(both?slots[k]+' ':'')+'PVDR ± SE',
        hint:'归档双峰均值 / 谷值，± 为固定峰谷点的标准误',get:r=>(k?r.b:r.a)?.v?.pvdr}));
      if(both)fields.push({key:'diff',title:'B−A',hint:'同位球对的 PVDR 差值',get:r=>r.delta});
      pairList=listing(fields,pairRows(model,primary,owner),r=>{
        const {item}=r,{row,v}=item;
        const title=model[primary].owners.get(item.owner)+' · 球 '+row.a+' 至 '+row.b;
        const pair=btn(row.a+'–'+row.b,title+(v?.valley?' · 定位谷值':v?.mid?' · 定位中点':''),null,'eva-jump');
        const ratio=q=>!q?'—':finite(q.v?.pvdr)?fmt(q.v.pvdr)+(finite(q.v.error?.pvdr)?' ± '+fmt(q.v.error.pvdr,3):''):
          reasons[q.v?.reason||q.row.state]||'—';
        return {id:item.i,values:[pair,fmt(row.length_mm),fmt(v?.peak_mean),fmt(v?.valley?.dose),ratio(r.a),
          ...(both?[ratio(r.b),signed(r.delta)]:[])],select:()=>pairPatch(r)};
      },'所选靶区无近邻球对');
      csv.disabled=!pairList.length;csv.title='导出当前筛选的近邻球对统计';
    }
    const active=pairList.find(r=>r.item.i===state.pair)||pairList[0];
    if(!active)return;
    if(selected!==active){
      selected=active;const {item,a,b}=selected,{v,row}=item;
      trace=pairTrace(data,selected,primary);
      tools.lastElementChild.disabled=!trace.n||trace.n<1;
      above.replaceChildren();below.replaceChildren();
      const label=node('strong','',row.a+'–'+row.b);
      label.title=model[primary].owners.get(item.owner);
      above.append(label);
      for(const [text,mark] of [['峰 1',v?.peak_a],['谷',v?.valley],['峰 2',v?.peak_b]]){
        const p=rel(data,mark?.lps_mm);
        const b=btn(text+' '+fmt(mark?.dose),'定位'+text+' · '+fmt(mark?.s_mm)+' mm',()=>locate(p,{pair:item.i,ball:-1,showPairs:true}));
        b.disabled=!p;above.append(b);
      }
      if(valid(trace.start)&&valid(trace.end))above.append(btn('转剖面','沿同一连线重新采样 A / B 剂量',()=>change({
        tab:'line',line:[trace.start.slice(),trace.end.slice()],drawing:false,pair:-1,ball:-1
      })));
      const messages=[];
      if(v?.reason||row.state!=='full')messages.push(reasons[v?.reason||row.state]||'无有效峰谷');
      if(v?.uncertainty)messages.push(reasons[v.uncertainty]||'SE 未记录');
      else if(finite(v?.pvdr)&&!finite(v.error?.pvdr))messages.push('SE 未记录');
      if(both&&(!a||!b))messages.push(slots[1-primary]+' 无同位球对');
      else if(both&&a.row.samples!==b.row.samples)messages.push('采样点不同 · 仅同位点作差');
      if(messages.length)below.append(node('span','eva-warn',messages.join(' · ')));
      else below.append(node('span','',fmt(row.step_mm)+' mm × '+row.samples+' 点 · 固定峰谷点 SE'));
      pickRow(item.i);
    }
    chartView.set(trace,primary,nearest(trace,state.p));
  }
  function drawBalls(){
    if(contentKey!=='balls'){
      resetTable();contentKey='balls';
      const both=model.length===2,source=model[primary],group=ballGroup=ballRows(model,primary,owner);
      const fields=[
        {key:'index',title:'球号',get:r=>r.core.i},
        {title:'靶区'},
        {key:'flag',title:'筛查',get:r=>r.core.flag==null?null:Math.abs(r.core.flag),hint:'同靶区完整核心均值 · Tukey 1.5 × IQR'},
        {key:'meanA',title:(both?'A ':'')+'核心均值',get:r=>r.a?.mean}];
      if(both)fields.push({key:'meanB',title:'B 核心均值',get:r=>r.b?.mean},
        {key:'diff',title:'B−A',get:r=>r.delta,hint:'同靶区、同球心和半径，两端均完整覆盖时的描述性差值'});
      fields.push({key:'dev',title:'偏离均值',get:r=>finite(r.deviation)?Math.abs(r.deviation):null,
        hint:'相对当前筛选内完整核心等权均值的偏离，按绝对幅度排序'},
        {key:'rse',title:'RSE',get:r=>r.core.stats?.rse,hint:'主结果核心均值相对标准误'},
        {key:'radius',title:'半径 mm',get:r=>r.core.row.rmax_mm},
        {title:'覆盖'},{key:'cells',title:'体素',get:r=>r.core.row.cells});
      const scientific='科研筛查 · 同靶区完整核心 n ≥ 8 · 低于 Q1−1.5×IQR 或高于 Q3+1.5×IQR';
      const boundText=c=>c.n<minCount?'完整核心 '+c.n+' / '+minCount+' · 样本不足':
        'n='+c.n+' · '+fmt(c.low,6)+' 至 '+fmt(c.high,6)+(c.iqr===0?' · IQR 为零':'');
      group.rows=listing(fields,group.rows,r=>{
        const {core:c}=r;
        const focus=btn(String(c.i+1),'定位球 '+(c.i+1),null,'eva-jump');
        focus.disabled=!valid(c.p);
        const label=node('span','eva-owner',source.owners.get(c.owner));label.title=label.textContent;
        const flag=node('span',c.flag?'eva-warn':'',!c.full?'未筛查':c.flag==null?'样本少':c.flag>0?'偏高':c.flag<0?'偏低':'范围内');
        flag.title=scientific+' · '+boundText(c.bounds);
        const value=q=>q?fmt(q.mean,5)+(q.row.state==='partial'?'¹':''):'—';
        const dev=finite(r.deviation)?(r.deviation>0?'+':'')+pct(r.deviation):'—';
        const link=both?(primary?r.a:r.b):null;
        const status=both?(!link?coverage(c.row)+' · 无同位球':[r.a,r.b].map(q=>coverage(q.row)).join(' / ')):coverage(c.row);
        return {id:c.i,flag:c.flag>0?'high':c.flag<0?'low':'',values:[focus,label,flag,value(r.a),
          ...(both?[value(r.b),signed(r.delta)]:[]),dev,pct(c.stats?.rse),fmt(c.row.rmax_mm),status,c.row.cells],
          select:()=>locate(c.p,{ball:c.i,pair:-1,showBalls:true})};
      },'所选靶区无核心取样记录');
      csv.disabled=!group.rows.length;csv.title='导出逐球核心剂量、均匀性与同靶区筛查结果';
      group.summary.forEach((s,i)=>{
        const line=node('span','eva-summary');
        line.title='各自完整核心的等权均值与总体标准差 · SD '+fmt(s.sd)+' · 区域核心 / 中点比 '+fmt(s.regionRatio);
        line.append(node('b','eva-key eva-'+slots[i],slots[i]),node('span','','完整 '+s.n+'/'+s.total),
          node('span','','均值 '+fmt(s.mean,5)),node('span','','CV '+pct(s.cv)),
          node('span','eva-range','范围 '+fmt(s.low)+' – '+fmt(s.high)));
        above.append(line);
      });
      const count=group.rows.filter(r=>r.core.flag).length;
      const limits=owner==null&&source.bounds.size!==1?null:source.bounds.get(owner??source.bounds.keys().next().value);
      const summary=limits?boundText(limits):'各靶区独立筛查';
      const note=node('span','',scientific+' · '+summary);
      note.title='四分位数按排序后的 (n−1)×p 线性插值。CV 为完整核心均值的总体标准差 / 算术均值。';
      const eligible=group.rows.some(r=>r.core.flag!=null);
      below.append(node('strong',count||!eligible?'eva-warn':'',eligible?'标记 '+count:'样本不足'),note);
      if(group.rows.some(r=>[r.a,r.b].some(c=>c?.row.state==='partial')))below.append(node('span','eva-warn','¹ 仅已覆盖部分'));
    }
    pickRow(state.ball);
  }
  let destroyed=false;
  function draw(next,settings){
    if(destroyed)return;
    root.inert=wasInert||!!settings?.collapsed;
    if(!next?.studies?.length||!settings){
      resetTable();tools.replaceChildren();model=[];viewKey='';data=state=null;tab='';
      roiChoice=axisChoice=drawButton=sqrtButton=clearLine=null;
      tabButtons.forEach(b=>b.setAttribute('aria-pressed','false'));
      csv.disabled=true;tabButtons.forEach(b=>b.disabled=true);
      grid.append(node('div','eva-empty','请选择已完成的剂量结果'));
      return;
    }
    const changed=data!==next||model.length!==next.studies.length||next.studies.some((s,k)=>s!==model[k]?.study);
    data=next;state=settings;
    const active=state.source==='B'&&data.studies.length>1?1:0;
    if(changed){
      model=data.studies.map(indexStudy);percent=95;axis=0;sort={};viewKey='';
      tabButtons.forEach(b=>b.disabled=false);
    }
    const id=tabs.some(t=>t[0]===state.tab)?state.tab:'dvh';
    if(changed||id!==tab||primary!==active)owner=null;
    tab=id;primary=active;
    if(owner!=null){
      const row=tab==='pairs'?model[primary].pairs[state.pair]:model[primary].cores.find(c=>c.i===state.ball);
      if(row&&row.owner!==owner)owner=null;
    }
    const key=JSON.stringify([tab,primary,owner]);
    if(key!==viewKey){viewKey=key;setup();}
    const title=state.large?'还原分析面板':'扩展分析面板';
    if(grow.title!==title||!grow.firstElementChild){
      grow.title=title;grow.setAttribute('aria-label',title);
      grow.replaceChildren(glyph(state.large?'M3 6h3V3m4 0v3h3M3 10h3v3m4 0v-3h3':'M6 3H3v3m10 0V3h-3M6 13H3v-3m10 0v3h-3'));
    }
    if(tab==='dvh')drawDVH();
    else if(tab==='line')drawLine();
    else if(tab==='pairs')drawPairs();
    else drawBalls();
  }
  function destroy(){
    destroyed=true;resetTable();chartView.destroy();root.replaceChildren();
    if(!hadClass)root.classList.remove('ev-analysis');
    root.inert=wasInert;delete root.dataset.analysis;model=[];state=data=null;
  }
  return {draw,destroy};
}
if(typeof window!=='undefined')window.LmcAnalysis={create,outliers};
if(typeof module!=='undefined'&&module.exports)module.exports={create,outliers,indexStudy,ballRows,pairRows,
  pairTrace,lineEnds,lineTrace,reading,nearest,dvhTrace,ordered,encode,dvhCSV,lineCSV,pairsCSV,pairSamplesCSV,ballsCSV};
})();
