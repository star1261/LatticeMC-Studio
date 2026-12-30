'use strict';
const el=k=>document.getElementById(k), set=(k,s)=>{el(k).textContent=s};
const data=JSON.parse(el('sourceData').textContent),embedded=JSON.parse(el('slices').textContent);
const cfg=data.config,arms=cfg.engine==='pair'?['gpu','cpu']:[cfg.engine],duo=arms.length===2,isCT=!!data.case,ct=data.case;
const calibration=ct?.calibration,mediaTable=calibration?.table;
const scenes={water:'均匀水箱',layers:'分层体模',case:'人体 CT'},spectra={'6mv':'常规 6 MV','6fff':'6 MV 无均整器','mono':'单能 6 MeV'};
const title={gpu:'GPU',cpu:'Geant4 · CPU',diff:'GPU − CPU',mat:'组织材料',blank:'独立剂量图',ct:'CT 灰度'};
const ord=['x','y','z'],dir={xy:2,xz:1,yz:0},AXES=['xy','xz','yz'];
const flip={xy:false,xz:true,yz:true};
const clean=v=>String(Number(Number(v).toFixed(6)));
const str=(v,d=4)=>Number.isFinite(v)?v.toFixed(d):'—',signed=(x,d=2)=>x==null?'—':(x>0?'+':'')+str(x,d),pct=(x,d=2)=>x==null?'—':signed(x,d)+'%';
const integer=n=>n.toLocaleString('zh-CN');
const fill=(k,s)=>{el(k).innerHTML=s};
const online=location.protocol==='http:'&&location.hostname==='127.0.0.1';
const meanRate=a=>isCT?data.devices[a].gtv.mean:data.summaries[0][a];
const activeName=isCT?'肿瘤':'核心组',unit='微戈瑞 / 百万入射光子',shortUnit='μGy / 百万光子';
const ramp=[[17,40,94],[32,96,178],[25,186,194],[133,220,123],[254,218,78],[251,121,36],[197,32,30]];
const diff=[[26,64,143],[52,135,195],[164,214,240],[241,242,238],[255,186,133],[232,91,25],[161,39,23]];
const material=[[14,31,48],[55,123,172],[83,182,167],[197,128,95],[247,222,157]];
const high=1.8*Math.max(...data.locations.filter(p=>p.kind===0).flatMap(p=>arms.map(a=>p[a].dose)),1e-9);
const side=.5*high;
// Fixed 300 mm / 1 mm cube for water, layers and schema-1 results without geometry.
function legacyGeometry(){
 const p=ct&&Number.isInteger(ct.grid_mm)&&[1,3,6].includes(ct.grid_mm)?ct.grid_mm:1,n=300/p;
 return {native:false,kind:'legacy-cube-300',legacyPitch:p,shape:[300,300,300],spacing:[1,1,1],
   half:[150,150,150],V:1,repeat:[p,p,p],materialSpacing:[p,p,p],matShape:[n,n,n]};
}
// Geometry source: measurement.case.geometry (schema 2) or legacy fallback.
const grid=(()=>{
 const raw=ct&&ct.geometry;
 if(raw&&Array.isArray(raw.shape)&&raw.shape.length===3){
   const shape=raw.shape.map(Number);
   const spacing=(Array.isArray(raw.spacing_mm)?raw.spacing_mm:[1,1,1]).map(Number);
   const half=(Array.isArray(raw.half_mm)?raw.half_mm:shape.map((n,i)=>n*spacing[i]/2)).map(Number);
   const V=Number.isFinite(raw.voxel_volume_mm3)?raw.voxel_volume_mm3:spacing[0]*spacing[1]*spacing[2];
   const m=raw.material||{},ms=(Array.isArray(m.spacing_mm)?m.spacing_mm:spacing).map(Number);
   const mshape=(Array.isArray(m.shape)?m.shape:shape).map(Number);
   const mr=(Array.isArray(m.repeat)?m.repeat:shape.map((n,i)=>Math.max(1,Math.round(n/mshape[i])))).map(Number);
   const legacy=raw.kind==='legacy-cube-300'||Number.isInteger(raw.legacy_pitch_mm)||
     (raw.kind===undefined&&shape[0]===300&&shape[1]===300&&shape[2]===300&&spacing.every(v=>v===1)&&mr.every(v=>v===1));
   return {native:!legacy,kind:raw.kind||(legacy?'legacy-cube-300':'ct-native'),legacyPitch:raw.legacy_pitch_mm??mr[0],
     shape,spacing,half,V,repeat:mr,materialSpacing:ms,matShape:mshape};
 }
 return legacyGeometry();
})();
const shape=grid.shape,spacing=grid.spacing,half=grid.half,V=grid.V,NATIVE=grid.native;
const geoDims={xy:[shape[0],shape[1]],xz:[shape[0],shape[2]],yz:[shape[1],shape[2]]};
// SECTIONS.dims is authoritative for the embedded frame layout; old reports omit it.
const dims=(()=>{
 const d=embedded.dims;
 if(d&&AXES.every(a=>Array.isArray(d[a])&&d[a].length===2&&d[a].every(n=>Number.isInteger(n)&&n>0)))return d;
 return geoDims;
})();
const mmOf=(a,i)=>-half[a]+(i+0.5)*spacing[a];
const idxOf=(a,mm)=>Math.min(shape[a]-1,Math.max(0,Math.floor((mm+half[a])/spacing[a])));
const axisIndex=a=>ord.indexOf(a);
const axisPoint=(point,axis,down=false)=>{
 const a=axisIndex(axis),i=idxOf(a,point[a]);
 return down&&axis==='z'?shape[a]-1-i:i;
};
const fmtSpacing=()=>spacing.map(clean).join(' × ');
const fmtSpan=()=>shape.map((n,i)=>clean(n*spacing[i])).join(' × ');
const hintText=()=>'点选图中位置，三图同步定位。方向键可逐格移动。'+(online?'可按层浏览全部 ':'本方向共 ')+
 shape[dir[state.axis]]+' 个位置。'+(online?'':'当前为离线报告，提供已选切面。可从本机工作台打开全部切片。');
const defaultAxis=isCT?'xy':'xz';
const state={axis:defaultAxis,at:0,row:Math.floor(dims[defaultAxis][1]/2),col:Math.floor(dims[defaultAxis][0]/2),
 position:embedded.initial,tab:0,pitch:NATIVE?1:+el('pitch').value};
const panelList=[],cache=new Map();
let raw=null,shown=null,drawStamp=0;
const selected=()=>data.locations[state.position];
const planeCoords=(col,row)=>{
 const a=state.axis,h=axisIndex(a[0]),v=axisIndex(a[1]),xyz=[0,0,0];
 xyz[dir[a]]=mmOf(dir[a],state.at);
 xyz[h]=mmOf(h,col);
 xyz[v]=mmOf(v,flip[a]?shape[v]-1-row:row);
 return xyz;
};
const matColor=i=>'rgb('+material[i].join(',')+')';
function message(x){
 if(x){el('failure').hidden=false;set('failure',String(x))}
 else el('failure').hidden=true
}
const sampling=data.statistics,cumulativeRun=data.long_run;
const noise=(v,d=2)=>v==null?'—':str(v*100,d)+'%';
const pointsSE=v=>v==null?'—':str(v,2)+' 个百分点';
function statsRows(){
 if(!sampling)return [];
 const result=sampling.gtv?[['肿瘤',sampling.gtv]]:[];
 return result.concat(sampling.regions.map((r,i)=>[data.summaries[i].label,r]),[['核心与中点之比',sampling.core_mid_ratio]]).filter(([,group])=>group);
}
function batchStats(){
 if(!sampling)return;
 el('statistics').hidden=false;
 const complete=arms.map(a=>data.devices[a].blocks);
 const label=duo?(sampling.paired?'逐包配对通过，共 '+integer(sampling.common_packets)+' 包':'停止位置不同，仅描述两端差异'):'本次仅计算一端';
 set('pairing',label);
 const sizes=arms.map((a,i)=>a.toUpperCase()+' '+complete[i]+' 批').join('，');
 set('batchNote','每 '+sampling.block_packets+' 个光子包分成一批。'+sizes+'。区域剂量用总沉积能量除以区域总质量。'+
    (Math.min(...complete)<6?'批次很少，标准误本身也不稳定。':'')+
    (cfg.adaptive?'本次启用了提前停止，误差估计供探索使用。':'')+
    (cumulativeRun?'分段只用于保存进度。下图按原始 50 包一批累计，所有批次都参与计算。':''));
 const heads=['范围',...arms.flatMap(a=>[a.toUpperCase()+' 均值','相对标准误']),...(duo?['相对差']:[]),...(sampling.paired?['相对差的标准误']:[])];
 const html=statsRows().map(([label,q],i)=>{
   el('trendKind').add(new Option(label,i));
   let s=['<button type="button" data-k="'+i+'">'+label+'</button>'];
   for(const a of arms)s.push(str(q[a].mean,6),noise(q[a].rse));
   if(duo)s.push(pct(q.difference?.pct));
   if(sampling.paired)s.push(pointsSE(q.difference?.pct_se));
   return row(s);
 });
 rows('blockTable',heads,html.join(''));
 set('uncertainty','均值单位为'+unit+(sampling.core_mid_ratio?
    '。最后一行是核心组均值除以中点组均值，无单位。近邻中点的取样球可能重叠，按取样次数计入，未作谷值搜索。':
    '。各靶区内均没有可配对的球，中点和核心与中点之比不可用。')+
    '相对标准误反映随机抽样的波动，越小越稳。'+(sampling.paired?'相对差按 GPU 相对 CPU 计算。其标准误利用同批次的两端读数和一阶近似计算，单位为百分点。':'')+
    '这里不包含影像、材料、物理模型及射束假设造成的系统误差。');
 el('cumulative').max=Math.max(...complete);
 el('cumulative').value=el('cumulative').max;
 el('cumulative').oninput=el('trendKind').onchange=trend;
 el('blockTable').onclick=e=>{
   const b=e.target.closest('[data-k]');if(!b)return;
   el('trendKind').value=b.dataset.k;trend();
 };
 window.addEventListener('resize',trend);
 trend();
}
function runningMean(seq){
 let sum=0;
 return seq.map((x,i)=>(sum+=x)/(i+1));
}
const storedTraces=new Map();
function trend(){
 if(!sampling)return;
 const pos=+el('trendKind').value;
 const [label,group]=statsRows()[pos],ratio=group===sampling.core_mid_ratio;
 [...el('blockTable').tBodies[0].rows].forEach((e,i)=>e.dataset.selected=String(i===pos));
 if(!storedTraces.has(pos)){
   const traces=arms.map(a=>{
     if(!ratio)return runningMean(group[a].blocks);
     const v=runningMean(sampling.regions[3][a].blocks);
     return runningMean(sampling.regions[0][a].blocks).map((x,i)=>v[i]>0?x/v[i]:null);
   });
   let mn=Infinity,mx=-Infinity;
   for(const ts of traces)for(const v of ts)if(Number.isFinite(v)){mn=Math.min(mn,v);mx=Math.max(mx,v)}
   storedTraces.set(pos,{traces,mn,mx});
 }
 const {traces,mn,mx}=storedTraces.get(pos);
 const p=el('trendChart'),c=p.getContext('2d');
 const w=Math.max(250,Math.floor(p.getBoundingClientRect().width)),h=195;
 const dpr=Math.min(2,window.devicePixelRatio||1);
 p.width=w*dpr;p.height=h*dpr;c.scale(dpr,dpr);
 const n=+el('cumulative').value,count=+el('cumulative').max;
 set('batchIndex',integer(n)+' / '+integer(count));
 const live=traces.map((v,i)=>arms[i].toUpperCase()+' '+(n<=v.length?str(v[n-1],6)+(ratio?'':' '+shortUnit):'已停止'));
 if(duo&&n<=Math.min(...traces.map(v=>v.length))&&traces[1][n-1]>0&&traces[0][n-1]!=null){
    live.push('相对差 '+pct(100*(traces[0][n-1]/traces[1][n-1]-1)));
 }
 const packetCount=n*sampling.block_packets,perPacket=data.devices[arms[0]].photons/data.devices[arms[0]].packets;
 set('batchValue',label+'　'+integer(packetCount)+' 包 · '+integer(packetCount*perPacket)+' 个光子　'+live.join('　'));
 c.font='12px "Microsoft YaHei UI", sans-serif';c.textAlign='right';c.fillStyle='#486271';
 if(!Number.isFinite(mn)){c.textAlign='left';c.fillText('中点读数为零，无法计算比值。',6,50);return}
 const pad=Math.max(.1*(mx-mn),mx*.0005,1e-9);
 const bottom=Math.max(0,mn-pad),top=mx+pad;
 const digits=Math.max(2,Math.min(9,Math.ceil(-Math.log10((top-bottom)/4))+1));
 const l=Math.min(107,Math.ceil(c.measureText(str(top,digits)).width)+14),r=w-26;
 const x=i=>l+(r-l)*i/(count-1),y=v=>22+140*(top-v)/(top-bottom);
 function line(a,b,f,g,color){
    c.strokeStyle=color;c.lineWidth=1;c.beginPath();c.moveTo(a,b);c.lineTo(f,g);c.stroke();
 }
 for(let i=0;i<=4;i++){
    const v=top-(top-bottom)*i/4,at=y(v);
    line(l,at,r,at,'#dbe6ea');c.fillText(str(v,digits),l-7,at+4);
 }
 c.textAlign='center';
 const stride=Math.max(1,Math.ceil((count-1)/Math.max(1,Math.floor((r-l)/60))));
 for(let i=0;i<count-1;i+=stride)if(x(count-1)-x(i)>42)c.fillText(i+1,x(i),182);
 c.fillText(count,x(count-1),182);
 line(x(n-1),15,x(n-1),164,'#657983');
 traces.forEach((v,i)=>{
    const ink=colorOf(arms[i]);c.strokeStyle=ink;c.fillStyle=ink;c.lineWidth=2.1;
    c.beginPath();let active=false;
    v.forEach((a,j)=>{
      if(!Number.isFinite(a)){active=false;return}
      if(active)c.lineTo(x(j),y(a));else c.moveTo(x(j),y(a));active=true;
    });
    c.stroke();
    if(Number.isFinite(v[n-1])){
      c.beginPath();c.arc(x(n-1),y(v[n-1]),4,0,Math.PI*2);c.fill();
    }
    const start=l+i*63;
    line(start,8,start+15,8,ink);c.fillText(arms[i].toUpperCase(),start+34,12);
 });
}
function intro(){
 const each=arms.map(x=>data.devices[x]);
 const total=each.map(r=>integer(r.photons));
 const amount=duo&&data.matched?'每端 '+total[0]+' 个入射光子':each.map((r,i)=>arms[i].toUpperCase()+' '+total[i]+' 个').join('，');
 const name=(['ctdemo','ctvncdemo'].includes(cfg.case_id)?'合成 CT 练习模型':scenes[cfg.phantom])+' · '+cfg.points.length+' 点晶格';
 set('scope',isCT&&!['ctdemo','ctvncdemo'].includes(cfg.case_id)?'局部三维剂量 · 本地病例':'三维剂量 · 合成体模');
 set('title',name+'剂量'+(duo?'对照':'分布'));
 document.title=name+' · 晶格放疗研究';
 const stopping=cfg.adaptive?(each.every(a=>a.met)?'统计目标已达成':'已算到上限，统计目标未全部达成'):'固定光子包数';
 const flight=data.devices.gpu?.flight;
 const flightName=!data.devices.gpu?'Geant4 CPU':flight?.mode==='woodcock'?'GPU Woodcock（实验）':'GPU 标准追踪';
 set('caption',flightName+'　/　'+spectra[cfg.spectrum]+'　/　24 个共面方向　/　'+amount+'　/　'+stopping);
 if(cumulativeRun){
   const run=cumulativeRun;
   el('accumulation').hidden=false;
   set('accumulation','累计 '+integer(run.segments)+' 段，共 '+integer(each[0].packets)+' 包'+
     (cfg.adaptive?'，上限 '+integer(cfg.packets)+' 包':'')+'。'+
     (duo?'两端合计取最大相对标准误，':'最大相对标准误，')+'分区 '+noise(run.region_rse)+'，局部 '+noise(run.worst_rse)+'。'+
     (cfg.adaptive?'每段结束后检查一次，分区 ≤ 1.25%、局部 ≤ 5%，连续两次达标才可提前结束。':''));
 }
 const metric=(key,value,note,hot=false)=>'<div'+(hot?' class="focus"':'')+'><span>'+key+'</span><strong>'+value+'</strong><small>'+note+'</small></div>';
 let cards="";
 if(flight?.mode==='woodcock'){
  cards+=metric('Woodcock 真实碰撞',integer(flight.real),'虚碰撞 '+integer(flight.nulls)+' · 离开 CT '+integer(flight.exits));
 }
 if(duo){
  cards+=metric(activeName+'均值相对差',pct(isCT?data.change_pct:data.summaries[0].difference),'GPU 相对 CPU，按质量加权',true);
 }else cards+=metric('计算引擎',arms[0].toUpperCase(),each[0].device,true);
 for(const arm of arms){
   const q=sampling&&(isCT?sampling.gtv:sampling.regions[0]);
   cards+=metric(arm.toUpperCase()+' · '+activeName+'均值',str(meanRate(arm),5),unit+(q?' · 相对标准误 '+noise(q[arm].rse):''));
 }
 if(!duo){
   const z=each[0].met;
   cards+=metric(cfg.adaptive?'联合统计目标':'实际计算包数',cfg.adaptive?(z?'达标':'到上限'):(integer(each[0].packets)+' 包'),integer(each[0].blocks)+' 批读数')
 }
 const extremes=Math.max(...data.summaries.map(v=>v.extreme??-1));
 cards+=duo&&extremes>=0?metric('最大局部相对差',str(extremes,2)+'%',data.locations.length+' 个取样位置中的最大绝对值'):
      metric('检查位置',data.locations.length+' 处',cfg.points.length+' 个核心，'+data.summaries[3].n+' 个中点');
 fill('metrics',cards);
 if(data.precision_review){
  el('precisionReview').hidden=false;
  const rows=data.precision_review.map(r=>{
    const p=document.createElement('p');
    if(!r.count){p.textContent=r.label+'　无靶区内部中点，未评估。';return p}
    p.textContent=r.label+'　'+arms.map(a=>{
      const x=r[a];
      return a.toUpperCase()+' '+x.passed+' / '+r.count+' 处达到目标，最大有效相对标准误 '+noise(x.worst)+(x.missing?'，未定 '+x.missing+' 处':'');
    }).join('　·　');
    return p;
  });
  el('precisionRows').replaceChildren(...rows);
 }
 const batches=each.map(a=>a.blocks);
 const pilot=Math.min(...batches)<6;
 const short=pilot?'小样本试跑，'+(new Set(batches).size===1?'每端只有 '+batches[0]+' 批':arms.map((a,i)=>a.toUpperCase()+' '+batches[i]+' 批').join('，'))+'。单个位置的波动较大，平均差异不能证明精度达标。':'';
 const unmet=cfg.adaptive&&each.some(a=>!a.met)?'至少一端达到包数上限，尚未满足全部统计目标。':'';
 const worst=duo?data.locations.reduce((k,p,i)=>p.difference!=null&&(k<0||Math.abs(p.difference)>Math.abs(data.locations[k].difference))?i:k,-1):-1;
 if(short||unmet||worst>=0){
   el('quality').hidden=false;
   set('statNote',short+unmet+(worst>=0?'最大相对差出现在'+data.locations[worst].label+'。':''));
   if(worst>=0){
     el('extreme').hidden=false;
     set('extreme','定位到'+data.locations[worst].label);
     el('extreme').onclick=()=>{focusOn(worst);el('visual').scrollIntoView({block:'start'})};
   }
 }
 set('maptitle',isCT?'剂量与 CT 叠加':'剂量分布');
 set('basis',isCT?(NATIVE?'原生 CT 网格 '+shape.join(' × ')+'　·　体素 '+fmtSpacing()+' 毫米（物理范围 '+fmtSpan()+' 毫米）':
   (grid.legacyPitch>1?'材料 '+grid.legacyPitch+' 毫米　·　计分 1 毫米　·　切片厚 1 毫米':'旧版 300 毫米立方　·　计分 1 毫米　·　材料 1 毫米')):
   '计分体素 1 × 1 × 1 毫米');
 set('hint',hintText());
 el('gtvLegend').hidden=!isCT;
 el('doseModeBox').hidden=!isCT;
 const choice=el('third');
 if(!duo)choice.querySelector('[value="diff"]').remove();
 if(!isCT)choice.querySelector('[value="ct"]').remove();
 if(!duo)choice.querySelector('[value="blank"]').remove();
 if(!duo){choice.value='mat';choice.closest('div').hidden=true}
 data.locations.forEach((p,i)=>el('site').add(new Option(p.label,i)));
 el('site').value=state.position;
 fill('keys',arms.map(a=>'<span style="color:'+colorOf(a)+'">'+a.toUpperCase()+'</span>').join(''));
 set('tableNote','读数单位为'+unit+'。相对标准误按每 50 包一批估计。只有少量批次时，误差估计本身也不稳定。核心半径为 5 毫米，内壳为 5～10 毫米，外壳为 10～12.5 毫米。中点为最近邻两端连线中点处半径 5 毫米的球，未搜索实际剂量最低点。');
}
function rows(k,headers,body){
 el(k).tHead.innerHTML='<tr>'+headers.map(x=>'<th scope="col">'+x+'</th>').join('')+'</tr>';
 el(k).tBodies[0].innerHTML=body;
}
function row(fields,attrs=''){
 return '<tr '+attrs+'>'+fields.map(x=>'<td>'+x+'</td>').join('')+'</tr>';
}
function positions(k){
 state.tab=k;
 const q=data.summaries[k];
 [...el('types').children].forEach((x,i)=>x.setAttribute('aria-pressed',i===k));
 const changes=duo?'　整体变化 '+pct(q.difference)+'　最大单处相对差绝对值 '+(q.extreme==null?'无法估计':str(q.extreme,2)+'%'):'';
 set('aggregate',!q.n?'没有同一靶区内的近邻球对，中点不可用。':q.n+' 个'+q.label+'的质量加权均值　'+arms.map(x=>x.toUpperCase()+' '+str(q[x],5)).join('　')+changes+(k===3?'。中点取样球可能重叠，汇总按取样次数计。':''));
 const headers=['选中定位','体积 (mL)',...(cfg.point_targets?['所属靶区']:[]),...(isCT?['靶区并集内比例']:[]),...arms.flatMap(a=>[a.toUpperCase()+' 剂量','相对标准误']),...(duo?['相对差']:[]),...(sampling?.paired?['差的标准误']:[])];
 const body=data.locations.map((p,i)=>{
  if(p.kind!==k)return '';
  let u=['<button type="button" data-i="'+i+'">'+p.label+'</button>',str(p.voxels*V/1000,3)];
  if(cfg.point_targets)u.push('靶区 '+(p.target_index+1));
  if(isCT)u.push(str(p.in_gtv*100,1)+'%');
  for(const a of arms)u.push(str(p[a].dose,6),p[a].rse==null?'—':str(p[a].rse*100,2)+'%');
  if(duo)u.push(pct(p.difference));
  if(sampling?.paired)u.push(pointsSE(p.contrast?.pct_se));
  return row(u,'data-selected="'+(i===state.position)+'"');
 }).join('');
 rows('sites',headers,body);
}
function structureReport(){
 if(!data.structures?.length)return;
 const rois=data.structures,selector=el('roiSelector'),mode=el('roiGrid');
 el('roiSection').hidden=false;
 for(const r of rois)selector.add(new Option(r.name,r.index));
 if(data.independent_grid)mode.add(new Option('独立计分','independent'));
 else mode.disabled=true;
 const table=(id,labels,lines)=>{
   const table=el(id),head=table.tHead,body=table.tBodies[0];
   head.replaceChildren();body.replaceChildren();
   const h=head.insertRow();
   for(const label of labels){
     const cell=document.createElement('th');cell.scope='col';cell.textContent=label;h.append(cell);
   }
   for(const line of lines){
     const tr=body.insertRow();
     for(const value of line)tr.insertCell().textContent=value;
   }
 };
 const sites=[];
 const estimate=x=>x?.mean!=null?str(x.mean,5)+' · '+noise(x.rse):'—';
 for(const t of sampling.targets){
   const r=rois[t.index],s=t.statistics;
   for(const a of arms)sites.push([r.name,t.points.join('、')||'无',t.midpoints,a.toUpperCase(),
      ...[0,1,2,3].map(k=>estimate(s?.regions[k]?.[a])),estimate(s?.core_mid_ratio?.[a])]);
 }
 table('roiSites',['靶区','球编号','中点数','计算端','核心','内壳','外壳','近邻中点','核心 / 中点'],sites);
 const chart=()=>{
   const item=rois[+selector.value],roi=item[mode.value],canvas=el('roiChart');
   const scored=roi.state!=='unscored';
   canvas.hidden=!scored;
   if(!scored){set('roiReadout',item.name+' 未计分，无法计算剂量体积直方图。');return}
   const w=Math.max(220,Math.floor(canvas.getBoundingClientRect().width)),h=230;
   const l=45,r=w-15,t=14,b=h-44,dpr=Math.min(2,window.devicePixelRatio||1);
   canvas.width=w*dpr;canvas.height=h*dpr;
   const c=canvas.getContext('2d');c.scale(dpr,dpr);
   c.font='12px "Microsoft YaHei UI", sans-serif';
   const peak=Math.max(...arms.map(a=>roi.arms[a].dvh[0]));
   const maximum=peak>0?peak*1.05:1;
   const x=v=>l+v/maximum*(r-l),y=v=>b-v/100*(b-t);
   c.textAlign='right';c.textBaseline='middle';c.fillStyle='#496778';
   for(let v=0;v<=100;v+=25){
     c.fillText(v+'%',l-7,y(v));c.strokeStyle='#d5e2e7';
     c.beginPath();c.moveTo(l,y(v));c.lineTo(r,y(v));c.stroke();
   }
   const n=w<440?3:6;
   for(let i=0;i<=n;i++){
     const v=i*maximum/n;
     c.textAlign=i===n?'right':i===0?'left':'center';
     c.fillText(String(+v.toPrecision(3)),x(v),b+13);
   }
   c.textAlign='center';c.fillText(shortUnit,(r+l)/2,h-9);
   arms.forEach((a,i)=>{
     const v=roi.arms[a].dvh;
     c.strokeStyle=i?'#ad4e13':'#007470';c.lineWidth=2.2;c.setLineDash(i?[6,4]:[]);
     c.beginPath();c.moveTo(l,y(100));
     for(let p=100;p>=0;p--){
       c.lineTo(x(v[p]),y(p));
       if(p)c.lineTo(x(v[p]),y(p-1));
     }
     c.lineTo(r,b);c.stroke();
   });
   set('roiReadout',(roi.state==='partial'?'局部统计 · ':'')+item.name+' · 已覆盖 '+str(roi.covered_ml,3)+
       ' / '+str(item.original_ml,3)+' mL · '+arms.map((a,i)=>(i?'橙色虚线 ':'绿色实线 ')+a.toUpperCase()+
       ' D95 '+str(roi.arms[a].d95,6)).join('，')+(peak?'':' · 所有已计分体素剂量均为零'));
 };
 const render=()=>{
   const lines=[];
   for(const r of rois){
     const row=r[mode.value],label=(r.role==='OAR'?'器官 ':'靶区 ')+r.name;
     const coverage=row.state==='full'?'100%':row.state==='unscored'?'未计分':str(row.fraction*100,3)+'% · 局部';
     for(const a of arms){
       const value=row.arms[a];
       lines.push([label,coverage,str(row.covered_ml,3),a.toUpperCase(),
         ...['mean','volume_mean','d2','d50','d95','d98'].map(k=>str(value?.[k],6))]);
     }
   }
   table('roiDose',['轮廓','计分覆盖率','覆盖 mL','计算端','质量加权均值','体积加权均值','D2','D50','D95','D98'],lines);
   const nested=rois.filter(r=>r.inner_slices?.length).map(r=>r.name);
   set('roiNote','剂量单位为'+unit+'。覆盖率以 CT 上勾画的 ROI 为分母，局部数据仅描述覆盖部分。各轮廓分别统计，重叠体积不可直接相加。'+
       (nested.length?nested.join('、')+' 的反向内圈按孔洞统计。':'')+
       (mode.value==='independent'?'按相交质量和体积加权，假设每个剂量体素内剂量均匀。':'')+
       'D95 表示至少 95% 的覆盖体积达到的最高剂量。曲线按 1% 体积步长采样。逐轮廓体素图没有逐批误差估计。');
   chart();
 };
 mode.onchange=render;selector.onchange=chart;
 window.addEventListener('resize',chart);render();
}
function independentGrid(){
 const report=data.independent_grid;
 if(!report)return;
 const grid=report.grid,frames=embedded.independent_grid,c=report.coverage;
 const bounds=grid.bounds_rel_mm,d=grid.spacing_mm;
 const count=grid.shape[0]*grid.shape[1]*grid.shape[2];
 const label=c.state==='full'?'GTV 全覆盖':c.state==='partial'?
   'GTV 仅覆盖 '+str(c.fraction*100,3)+'%，仅计入已覆盖部分':
   c.state==='empty'?'GTV 轮廓为空':'GTV 未计分';
 el('independent').hidden=false;
 set('independentSize',(grid.full?'全域':'局部')+' · '+grid.shape.join(' × ')+' 个体素 · 间距 '+
   d.join(' × ')+' mm · 质量 '+str(report.grams,5)+' g。上方三维切片与取样点仍使用全域原生 CT 网格。');
 set('independentCoverage',label+'。框外没有独立剂量读数。表中 0 表示已计分且本次没有沉积，未计分单独标出。');
 rows('independentTable',['计算端','框内沉积 (MeV)','框外沉积 (MeV)','覆盖区 GTV 均值 ('+shortUnit+')'],
   arms.map(a=>{
     const entry=report.arms[a];
     return row([title[a],str(entry.mev,6),str(entry.unscored_mev,6),
        entry.target_mean==null?(c.state==='empty'?'空轮廓':'未计分'):str(entry.target_mean,6)]);
   }).join(''));
 const sampled=grid.shape.some((n,i)=>n!==frames.indices[i].length);
 set('independentNote','同一次输运直接计分。GTV 均值按相交质量加权，假定每个剂量体素内剂量均匀。'+
   '色标在当前切面各端共用，单位为 '+shortUnit+'。'+
   (sampled?'预览每轴最多抽取 384 个原始读数，完整网格已单独存储。':'悬停切片可核对同一体素的各端读数。'));
 set('independentDetails',bounds.map(([lo,hi],i)=>ord[i].toUpperCase()+' ∈ ['+lo+', '+hi+') mm').join('，')+
   '，以 CT 中心为原点。末格按实际交叠体积计质量。\n首格标称中心 LPS 为 '+grid.first_center_mm.map(clean).join('，')+
   ' mm。覆盖的 GTV 质量为 '+str(report.target_grams,6)+' g。\n'+integer(count)+' 个体素按 X、Y、Z 排列，Z 变化最快。'+
   '根目录 dose-grid-mass.f64 以克计。各端目录内 dose-grid.json 记录几何，dose-grid-energy.f64 以 MeV 计，dose-grid.f32 以 '+shortUnit+' 计。');
 el('independentRamp').style.background='linear-gradient(90deg,'+ramp.map(v=>'rgb('+v+')').join(',')+')';
 function render(){
   const axis=el('independentAxis').value,u=axisIndex(axis[0]),v=axisIndex(axis[1]);
   const nx=frames.indices[u].length,ny=frames.indices[v].length;
   const lengths=bounds.map(([lo,hi])=>hi-lo);
   const scale=480/Math.max(lengths[u],lengths[v]);
   const w=Math.max(1,Math.round(scale*lengths[u])),h=Math.max(1,Math.round(scale*lengths[v]));
   const pixels={},panels=el('independentPlots');
   let max=0;
   panels.replaceChildren();
   for(const a of arms){
     const raw=atob(frames.planes[axis+'/'+a]);
     const bytes=Uint8Array.from(raw,x=>x.charCodeAt(0));
     const values=pixels[a]=new Float32Array(bytes.buffer);
     for(const n of values)max=Math.max(max,n);
   }
   // Map each screen pixel to the nearest stored index at its physical location.
   function along(k,size,axis,reverse){
     const full=grid.shape[axis],sample=frames.indices[axis].length;
     const cell=Math.min(full-1,Math.floor((k+.5)/size*lengths[axis]/d[axis]));
     const i=full===1?0:Math.round(cell*(sample-1)/(full-1));
     return reverse?sample-1-i:i;
   }
   const xs=Array.from({length:w},(_,i)=>along(i,w,u,false));
   const ys=Array.from({length:h},(_,i)=>along(flip[axis]?h-1-i:i,h,v,flip[axis]));
   function inspect(i,j){
     const cell=frames.center.slice();
     cell[u]=frames.indices[u][xs[i]];cell[v]=frames.indices[v][flip[axis]?ny-1-ys[j]:ys[j]];
     const k=ys[j]*nx+xs[i];
     const coords=cell.map((n,a)=>{
       const lo=bounds[a][0]+n*d[a];
       return clean((lo+Math.min(bounds[a][1],lo+d[a]))/2);
     });
     set('independentReadout','相对 CT 中心 ('+coords.join(', ')+') mm · '+
       arms.map(a=>title[a]+' '+str(pixels[a][k],6)).join(' · ')+' '+shortUnit);
   }
   set('independentMax',str(max,6));
   for(const a of arms){
     const canvas=document.createElement('canvas'),fig=document.createElement('figure');
     const caption=document.createElement('figcaption');
     caption.textContent=title[a]+' · '+axis.toUpperCase()+' · 第 '+(frames.center[dir[axis]]+1)+' 层';
     canvas.width=w;canvas.height=h;canvas.setAttribute('aria-label',caption.textContent);
     const ctx=canvas.getContext('2d'),img=ctx.createImageData(w,h);
     for(let j=0;j<h;j++)for(let i=0;i<w;i++){
       const dose=pixels[a][ys[j]*nx+xs[i]],rgb=doseMap[max?Math.round(dose/max*1023):0];
       const pos=4*(j*w+i);
       img.data.set(rgb,pos);img.data[pos+3]=255;
     }
     ctx.putImageData(img,0,0);
     canvas.addEventListener('pointermove',evt=>{
       const box=canvas.getBoundingClientRect();
       inspect(Math.min(w-1,Math.max(0,Math.floor((evt.clientX-box.left)*w/box.width))),
               Math.min(h-1,Math.max(0,Math.floor((evt.clientY-box.top)*h/box.height))));
     });
     fig.append(caption,canvas);panels.append(fig);
   }
   inspect(Math.floor(w/2),Math.floor(h/2));
 }
 el('independentAxis').addEventListener('change',render);render();
}
function provenance(){
 set('materialsHeading',isCT?'这一次怎样使用了人体影像':'体模与材料');
 const gpu=data.devices.gpu;
 set('transportBadge',gpu?gpu.device:'Geant4 参考计算');
 const overlayMl=isCT?(Number.isFinite(ct.overlay_ml)?ct.overlay_ml:(Number.isFinite(ct.overlay_voxels)?ct.overlay_voxels*V/1000:null)):null;
 const nativeText='沿用输入 CT 的原生网格 '+shape.join(' × ')+'，体素 '+fmtSpacing()+' 毫米（物理范围 '+fmtSpan()+' 毫米），未重采样到固定网格。';
 const legacyText=grid.legacyPitch>1?'重采样至旧版 300 毫米立方、1 毫米剂量网格，材料按 '+grid.legacyPitch+' 毫米分块。':'重采样至旧版 300 毫米立方、1 毫米剂量网格（精度实验）。';
 const msg=isCT?'从 '+(ct.model_shape||ct.ref_shape||shape).join(' × ')+' 的'+(ct.virtual?'虚拟平扫影像':'轴位 CT')+'读取体素。'+
 '配套结构集中的 '+(ct.contours??'—')+' 条闭合轮廓指向原图，并已核对空间坐标。'+
 (ct.reference_mask_checked?'按原分区的取整方法重建，肿瘤掩膜逐体素一致。':'')+
 (NATIVE?nativeText:legacyText)+
 '原靶区为 '+str(ct.gtv_ml,2)+' 毫升，'+(NATIVE?'在原生网格上为 ':'重采样至 1 毫米计分网格后为 ')+str(overlayMl,2)+' 毫升。输运读取了 '+integer(ct.ct_cells??0)+' 个材料体素。':
 '体模内的取样区域均由体素中心确定。每个端点独立保存三维能量读数，按所在材料的质量换算剂量。';
 set('description',msg);
 let headers=['材料','密度 (g/cm³)','体积 (mL)',...arms.map(a=>a.toUpperCase()+' 沉积 (MeV)')];
 if(gpu)headers.push('GPU 光子反应次数');
 const body=data.labels.map((s,k)=>{
  if(!data.material_voxels[k])return '';
  const custom=mediaTable?.filter(b=>b.tissue===k&&b.voxels).map(b=>b.density);
  const range=custom?.length?[...new Set([Math.min(...custom),Math.max(...custom)])].map(clean).join(' – '):String(data.density_g_cm3[k]);
  const vals=['<i style="background:'+matColor(k)+'"></i>'+s,range,str(data.material_voxels[k]*V/1000,3),
       ...arms.map(a=>str(data.devices[a].material_mev[k],3))];
  if(gpu)vals.push(integer(mediaTable?mediaTable.reduce((n,b,i)=>n+(b.tissue===k?gpu.interactions[i]:0),0):gpu.interactions[k]));
  return row(vals);
 }).join('');
 rows('materials',headers,body);
 const ms=grid.materialSpacing,iso=ms[0]===ms[1]&&ms[1]===ms[2];
 const materialBlock=NATIVE?'原生体素（'+ms.map(clean).join(' × ')+' 毫米）':(iso?clean(ms[0])+' 毫米立方体':ms.map(clean).join(' × ')+' 毫米体素');
 if(calibration){
  el('densityDetail').hidden=false;
  const n=mediaTable.filter(r=>r.voxels).length;
  set('classification','按原始 CT 强度分配组织成分，分界为 '+ct.cuts.join('、')+' HU。按本机导入的标定曲线逐体素插值，在各组织内按 '+calibration.curve.width_g_cm3+' g/cm³ 分档，使用各档平均密度。共 '+n+' 个在用材料编号。表内范围为实际使用的分档密度。组织成分仍为研究用近似。');
  set('densitySource','标定表 SHA-256 为 '+calibration.curve.source_sha256+'。平均绝对分档误差 '+clean(calibration.mean_abs_g_cm3)+' g/cm³，最大 '+clean(calibration.max_abs_g_cm3)+' g/cm³。编号 0 的反应次数包含 CT 外部空气。');
  const cols=['编号','组织','密度 (g/cm³)','体素数',...arms.map(a=>a.toUpperCase()+' 沉积 (MeV)')];
  if(gpu)cols.push('GPU 光子反应次数');
  rows('densityRows',cols,mediaTable.map((b,i)=>row([String(i),data.labels[b.tissue],String(b.density),integer(b.voxels),
    ...arms.map(a=>str(data.devices[a].medium_mev[i],5)),...(gpu?[integer(gpu.interactions[i])]:[])])).join(''));
 }else set('classification',isCT?'按 '+materialBlock+'的平均 CT 值分组，分界为 '+(ct.cuts||[]).join('、')+' '+(ct.unit||'HU')+'，依次赋予空气、低密度肺等效、水等效、软组织等效和皮质骨等效材料。以上为研究假设，没有经过扫描仪密度标定。材料名称只表示输运所用近似成分。':'水箱和分层模型为合成几何。各项体积依据 1 毫米计分网格计算。');
 const content=[];
 if(cumulativeRun){
   content.push('各段采用不同的随机种子。主机逐段累加双精度沉积能量，再按实际总入射光子数和材料质量计算剂量。'+
     '统计量使用所有 50 包批次。入射摘要覆盖全部已完成的光子包。');
 }
 if(duo)content.push(data.matched?'两端光子数、输入总能量和入射摘要一致。':'两端使用相同种子起算，按统计要求在不同包数停止。均按实际光子数归一化。');
 for(const a of arms){
  const r=data.devices[a];
  content.push(a.toUpperCase()+' 计算了 '+integer(r.packets)+' 包，共 '+r.blocks+' 批。入射摘要为 '+r.source_hash+'。'+
       (r.met===null?'本次固定输入量，未设置停止精度。':(r.met?'全部分区和局部球连续两次达到预设统计要求。':'已达到包数上限，尚未连续两次满足所有统计要求。'))+
       (a==='gpu'?'设备记录了 '+integer(r.steps)+' 步，'+integer(r.iterations)+' 次循环。':''));
 }
 content.push('每个取样体积使用内部总沉积能量除以总质量。显示的剂量按每百万入射光子归一化，不含治疗计划的机器跳数或处方换算。');
 if(gpu)content.push('GPU 使用 Celeritas 和部分移植的 Geant4 电磁算法。Geant4 提供物理数据及多线程 CPU 参考。初始化、数据整理和读回仍需 CPU。');
 if(gpu?.ct_navigation==='studio-rect-3')content.push('CT 导航使用外表面原坐标，并逐体素核对材料编号。');
 if(gpu?.ct_navigation==='studio-rect-1'){
   content.push('本次输运已加载 CT 专用导航，处理粒子同时穿过多个体素面的情况。外部空气按 Geant4 盒体的距离规则计算。'+(gpu.geometry_caution?'日志保留了原几何库的通用散射步长提示。':''));
 }else if(gpu?.geometry_caution)content.push('几何库发出了散射步长提示。边界距离计算可能影响带电粒子的步长和侧向位移，影响尚未定量。');
 if(gpu?.photoelectric)content.push('GPU 已按 EPICS2017 数据处理 '+integer(gpu.photoelectric.processed)+' 次光电反应。启动时用 Geant4 检查了 '+integer(gpu.photoelectric.xs_samples)+' 个元素截面样点和 '+integer(gpu.photoelectric.shell_samples)+' 个电子壳层样点。');
 if(gpu?.charged_boundary){
    const q=gpu.charged_boundary;
    content.push('显卡记录了 '+integer(q.calls)+' 次平均能损为正的带电粒子步。其中 '+integer(q.overshoot)+' 个边界步因抽样损失达到或超过动能而回用平均值，另有 '+integer(q.subcut)+' 个边界步在剩余动能不超过跟踪阈值时保留了动能。此处沿用 Celeritas 的边界规则，可能影响局部沉积，计数不能直接换算为剂量误差。');
 }
 if(gpu?.device_dose)content.push(cumulativeRun?
   'GPU 对各段分别计分和换算剂量。合并时使用每段回传的双精度原始能量。'+(cfg.save_grid?'已保留累计能量网格。':'最终报告不另存原始能量网格。'):
   'GPU 在显卡内完成肿瘤逐批计分和三维剂量换算。剂量图回传 '+integer(gpu.device_dose.dose_map_d2h/1000000)+' MB。'+(gpu.device_dose.energy_map_d2h?'另保留了双精度原始能量。':'本次使用精简模式，未回传完整双精度能量图。'));
 if(isCT)content.push('患者左、后、上方向分别为 X、Y、Z 正向。坐标为相对几何中心的毫米数。'+
   (NATIVE?'输运区域沿用输入 CT 的原生网格（物理范围 '+fmtSpan()+' 毫米，体素 '+fmtSpacing()+' 毫米），未裁成固定立方体；外部按空气模拟，不代表完整人体和真实设备照射。':
    '体模是裁取的 300 毫米立方体，外部按空气模拟，不代表完整人体和真实设备照射。'));
 content.push((cumulativeRun?'首段':'')+'光源种子 '+cfg.seed+'，输运种子 '+(cfg.seed+178708954)+'。程序版本 '+data.version+'。');
 el('checks').replaceChildren(...content.map(s=>{const p=document.createElement('p');p.textContent=s;return p}));
 set('notice',(isCT?'本报告含本机影像和相对晶格坐标，请留在授权环境内。':'')+'仅验证研究流程和读数。平均差异不能代表每个局部位置的误差，也不能证明模型等效。严禁用于患者治疗决策。');
}

function colorOf(a){return a==='gpu'?'#b4441a':'#285896'}
function ch(x){return Math.min(1,Math.max(0,x))}
function lut(stops){
 return Array.from({length:1024},(_,i)=>{
   const j=i*(stops.length-1)/1023,m=Math.min(stops.length-2,Math.floor(j));
   return stops[m].map((v,k)=>Math.round(v+(j-m)*(stops[m+1][k]-v)));
 });
}
const doseMap=lut(ramp),changeMap=lut(diff);
function niceStep(span){
 if(!(span>0)||!Number.isFinite(span))return 1;
 const p=Math.pow(10,Math.floor(Math.log10(span))),f=span/p;
 return p*(f<=1?1:f<=2?2:f<=2.5?2.5:f<=5?5:10);
}
function sizePanels(){
 const [W,H]=dims[state.axis];
 for(const p of panelList){
  p.screen.width=W;p.screen.height=H;p.screen.style.aspectRatio=W+' / '+H;
  p.overlay.width=W*3;p.overlay.height=H*3;
 }
}
function setupPanels(){
 for(let i=0;i<3;i++){
  const fig=document.createElement('figure');
  fig.innerHTML='<figcaption></figcaption><div class="screen"><canvas width="300" height="300" class="slice"></canvas>'+
    '<canvas width="900" height="900" class="overlay" tabindex="0"></canvas></div><div class="scale"></div><div class="ticks"></div>';
  el('panels').append(fig);
  const get=k=>fig.querySelector(k),top=get('.overlay');
  panelList.push({fig,screen:get('.slice'),overlay:top,name:get('figcaption'),scale:get('.scale'),ticks:get('.ticks')});
  top.addEventListener('pointerdown',point);
  top.addEventListener('pointermove',e=>{if(e.pointerType!=='touch')point(e)});
  top.addEventListener('keydown',e=>{
    const step={ArrowRight:[1,0],ArrowLeft:[-1,0],ArrowDown:[0,1],ArrowUp:[0,-1]}[e.key];
    if(!step||!shown)return;
    e.preventDefault();
    const [W,H]=dims[state.axis];
    state.col=Math.max(0,Math.min(W-1,state.col+step[0]));
    state.row=Math.max(0,Math.min(H-1,state.row+step[1]));
    readout();
  });
 }
}
function point(e){
 if(!shown)return;
 const b=e.currentTarget.getBoundingClientRect();
 const [W,H]=dims[state.axis];
 const i=Math.max(0,Math.min(W-1,Math.floor(W*(e.clientX-b.left)/b.width)));
 const j=Math.max(0,Math.min(H-1,Math.floor(H*(e.clientY-b.top)/b.height)));
 if(i!==state.col||j!==state.row){state.col=i;state.row=j;readout()}
}
async function frame(axis,at){
 const path=axis+'/'+at;
 if(cache.has(path))return cache.get(path);
 const [W,H]=dims[axis],P=W*H;
 let packed;
 if(Object.hasOwn(embedded.data,path)){
  const code=atob(embedded.data[path]);
  packed=new Uint8Array(code.length);
  for(let i=0;i<code.length;i++)packed[i]=code.charCodeAt(i);
 }else if(online){
  const res=await fetch('./plane/'+path,{headers:{'X-Lattice':'1'},cache:'no-store'});
  if(!res.ok)throw Error('请重新在本机工作台里打开这份记录。');
  packed=await res.arrayBuffer();
 }else throw Error('当前切片需要从本机工作台读取。');
 if(typeof DecompressionStream==='undefined')throw Error('请使用支持数据解压的新版 Edge 或 Chrome 打开报告。');
 const inflated=new Blob([packed]).stream().pipeThrough(new DecompressionStream('deflate'));
 const buf=await new Response(inflated).arrayBuffer();
 const stride=4+4*arms.length+(calibration?5:0);
 if(buf.byteLength!==stride*P)throw Error('切片的体素数量不符。');
 const q={ct:new Int16Array(buf,0,P),mat:new Uint8Array(buf,2*P,P),target:new Uint8Array(buf,3*P,P)};
 arms.forEach((a,i)=>q[a]=new Float32Array(buf,(4+i*4)*P,P));
 if(calibration){
   q.ct=new Float32Array(buf,(4+4*arms.length)*P,P);
   q.medium=new Uint8Array(buf,(8+4*arms.length)*P,P);
   if(q.medium.some((m,i)=>mediaTable[m]?.tissue!==q.mat[i]))throw Error('切片密度编号与组织不符。');
 }
 const cacheLimit=Math.max(2,Math.min(14,Math.floor(48*1024*1024/(P*stride))));
 if(cache.size>=cacheLimit)cache.delete(cache.keys().next().value);
 cache.set(path,q);
 return q;
}
function average(raw,pitch){
 const out={};
 const [W,H]=dims[state.axis],total=W*H;
 for(const a of arms){
  const v=raw[a];
  if(pitch===1){out[a]=v;continue}
  const target=out[a]=new Float32Array(total);
  for(let r=0;r<H;r+=pitch)for(let c=0;c<W;c+=pitch){
    let dose=0,weight=0;
    for(let j=r;j<Math.min(H,r+pitch);j++)for(let i=c;i<Math.min(W,c+pitch);i++){
      const k=j*W+i,mass=calibration?mediaTable[raw.medium[k]].density:data.density_g_cm3[raw.mat[k]];
      dose+=mass*v[k];weight+=mass;
    }
    const y=weight?dose/weight:0;
    for(let j=r;j<Math.min(H,r+pitch);j++)target.fill(y,j*W+c,j*W+Math.min(W,c+pitch));
  }
 }
 if(duo)out.diff=Float32Array.from(out.gpu,(x,i)=>x-out.cpu[i]);
 return out;
}
function paint(){
 if(!raw)return;
 const [W,H]=dims[state.axis],P=W*H;
 const view=isCT?el('doseMode').value:'ct',inspectZero=view==='zeros';
 const showSolid=view!=='ct';
 el('mix').disabled=showSolid;
 set('maptitle',!isCT?'剂量分布':inspectZero?'靶内零值核对':showSolid?'纯剂量图':'剂量与 CT 叠加');
 el('zeroInfo').hidden=!inspectZero;
 if(inspectZero){
   let total=0;
   const empty=arms.map(()=>0);
   for(let i=0;i<P;i++)if(raw.target[i]){
     total++;
     for(let j=0;j<arms.length;j++)if(raw[arms[j]][i]===0)empty[j]++;
   }
   set('zeroInfo',total?'粉色仅标记靶内原始零值。当前层靶区 '+integer(total)+' 格，'+
     arms.map((a,j)=>a.toUpperCase()+' 零值 '+integer(empty[j])+' 格').join('，')+'。':'本层没有靶区。');
 }
 shown=average(raw,state.pitch);
 const alpha=+el('mix').value/100;
 set('percent',Math.round(alpha*100)+'%');
 const other=el('third').value;
 const names=duo?['gpu','cpu',other]:isCT?[arms[0],'ct','mat']:[arms[0],'mat','blank'];
 panelList.forEach((p,j)=>{
   const kind=names[j],showDose=arms.includes(kind)||kind==='blank',bare=kind==='blank';
   const signal=bare?shown[arms[0]]:shown[kind];
   p.name.textContent=bare?arms[0].toUpperCase()+' 纯剂量图':title[kind];
   p.overlay.setAttribute('aria-label',title[kind]+'，可用方向键移动十字线');
   const small=document.createElement('small');
   small.textContent=kind==='ct'?(ct?.unit||''):kind==='mat'?'按材料编号':shortUnit;
   p.name.append(small);
   const ctx=p.screen.getContext('2d'),img=ctx.createImageData(W,H),a=img.data;
   for(let k=0;k<P;k++){
    const mat=raw.mat[k],gray=isCT?ch((raw.ct[k]+230)/530)*219+10:19;
    const i=k*4;
    let bg=(!isCT&&cfg.phantom==='layers')?material[mat]:[gray,gray,gray];
    let rgb=bg,scale=0;
    if(kind==='mat'){rgb=material[mat];scale=1}
    if(showDose||kind==='diff'){
      const z=signal[k];
      const v=showDose?ch(z/high):ch(.5+.5*z/side);
      rgb=(showDose?doseMap:changeMap)[Math.round(v*1023)];
      scale=bare?1:alpha*ch((showDose?v:Math.abs(2*v-1))*14);
      if(bare||showSolid){bg=[0,0,0];scale=1}
    }
    for(let m=0;m<3;m++)a[i+m]=bg[m]+scale*(rgb[m]-bg[m]);
    a[i+3]=255;
   }
   if(isCT&&el('outline').checked){
    for(let r=0;r<H;r++)for(let c=0;c<W;c++){
      const k=r*W+c;
      if(raw.target[k]&&((c===0||!raw.target[k-1])||(c===W-1||!raw.target[k+1])||
         (r===0||!raw.target[k-W])||(r===H-1||!raw.target[k+W]))){
        a[4*k]=66;a[4*k+1]=237;a[4*k+2]=211;
      }
    }
   }
   if(inspectZero&&showDose){
     for(let k=0;k<P;k++)if(raw.target[k]&&signal[k]===0){
       a[4*k]=255;a[4*k+1]=57;a[4*k+2]=198;
     }
   }
   ctx.putImageData(img,0,0);
   let palette=showDose?ramp:kind==='diff'?diff:kind==='mat'?material:[[10,10,10],[229,229,229]];
   const gradient=kind==='mat'?material.map((v,i)=>'rgb('+v+') '+20*i+'% '+(20*i+20)+'%').join(','):palette.map(c=>'rgb('+c+')').join(',');
   p.scale.style.background='linear-gradient(90deg,'+gradient+')';
   let ticks=kind==='ct'?['−230','35','300']:kind==='mat'?['空气','水','肺','软组织','骨']:
       showDose?['0',str(high/2,3),str(high,3)]:[signed(-side,3),'0',signed(side,3)];
   p.ticks.innerHTML=ticks.map(x=>'<span>'+x+'</span>').join('');
 });
 const step=state.pitch;
 set('legendNote',(NATIVE?'当前显示未经平滑的原始体素（'+fmtSpacing()+' 毫米）。':
   step>1?'为看清分布，图、剖面和下方读数把本层相邻 '+step+' × '+step+' 格按质量平均。可选择“原始 1 毫米”查看逐格剂量。':'当前显示未经平滑的 1 毫米原始剂量。')+
  '灰度、轮廓与材料均按当前体素定位。'+(duo?'两端使用同一剂量色标。':'')+'超过色标上限的值仍保留原始读数。'+
  (duo?'差值蓝色代表 GPU 较低，橙色代表较高。':'')+'空气质量很小，个别体素的剂量可能很高。');
 readout();
}
function marks(canvas){
 const [CW,CH]=dims[state.axis],g=canvas.getContext('2d'),u=canvas.width/CW;
 g.clearRect(0,0,canvas.width,canvas.height);
 const k0=ord.indexOf(state.axis[0]),k1=ord.indexOf(state.axis[1]);
 if(el('outline').checked){
  for(const p of data.locations){
   if(p.kind!==0&&p.kind!==3)continue;
   const z=p.center[dir[state.axis]]-mmOf(dir[state.axis],state.at);
   if(Math.abs(z)>=5)continue;
   const x=(p.center[k0]+half[k0])/spacing[k0]*u;
   const y=(flip[state.axis]?(half[k1]-p.center[k1]):(half[k1]+p.center[k1]))/spacing[k1]*u;
   const rad=Math.sqrt(25-z*z);
   g.setLineDash(p.kind===3?[5,4]:[]);
   g.beginPath();g.ellipse(x,y,Math.max(.01,rad/spacing[k0]*u),Math.max(.01,rad/spacing[k1]*u),0,0,2*Math.PI);
   g.strokeStyle='rgba(9,24,31,.96)';g.lineWidth=5;g.stroke();
   g.strokeStyle=p.kind===3?'#fafafa':'#ffc141';g.lineWidth=3;g.stroke();
  }
  g.setLineDash([]);
 }
 const x=(state.col+.5)*u,y=(state.row+.5)*u;
 g.beginPath();
 g.moveTo(0,y);g.lineTo(x-9,y);g.moveTo(x+9,y);g.lineTo(canvas.width,y);
 g.moveTo(x,0);g.lineTo(x,y-9);g.moveTo(x,y+9);g.lineTo(x,canvas.height);
 g.strokeStyle='rgba(10,25,30,.74)';g.lineWidth=4;g.stroke();
 g.strokeStyle='#fff';g.lineWidth=1.6;g.stroke();
}
function readout(){
 if(!shown)return;
 panelList.forEach(v=>marks(v.overlay));
 const [W]=dims[state.axis];
 const xyz=planeCoords(state.col,state.row);
 const i=state.row*W+state.col;
 const items=[['点位',xyz.map((v,k)=>ord[k].toUpperCase()+' '+clean(v)).join('　')+' mm'],
        ['材料',data.labels[raw.mat[i]]+(isCT?' · '+clean(raw.ct[i])+' '+(ct.unit||'HU')+(raw.target[i]?' · 靶内':' · 靶外'):'')]];
 if(calibration)items.push(['输运密度',clean(mediaTable[raw.medium[i]].density)+' g/cm³ · 编号 '+raw.medium[i]]);
 arms.forEach(a=>{
   const v=shown[a][i];
   items.push([a.toUpperCase(),v>0&&v<.000001?v.toExponential(3):str(v,6),a]);
 });
 if(duo)items.push(['差值',signed(shown.diff[i],6)]);
 fill('readout',items.map(([k,v,a])=>'<span data-id="'+(a||'pos')+'">'+k+'<b>'+v+'</b></span>').join(''));
 profile();
}
function profile(){
 if(!shown)return;
 const row=state.row,hAx=axisIndex(state.axis[0]),vAx=axisIndex(state.axis[1]);
 const [W]=dims[state.axis],start=row*W;
 const curves=arms.map(arm=>shown[arm].subarray(start,start+W));
 const highest=Math.max(...curves.flatMap(u=>Array.from(u)),high*.05);
 const ceiling=Math.min(highest*1.07,high*1.6);
 const clipped=highest>ceiling;
 const c=el('trace'),res=Math.min(2,window.devicePixelRatio||1);
 const w=Math.max(260,Math.floor(c.getBoundingClientRect().width)),h=w<540?220:245;
 c.width=Math.ceil(w*res);c.height=Math.ceil(h*res);
 const g=c.getContext('2d');g.scale(res,res);
 const L=w<540?45:64,R=w-20,T=18,B=h-32;
 const at=i=>L+i*(R-L)/W,lev=x=>B-(B-T)*ch(x/ceiling);
 function line(x0,y0,x1,y1,color='#d2dfe5',width=1){
  g.beginPath();g.moveTo(x0,y0);g.lineTo(x1,y1);g.strokeStyle=color;g.lineWidth=width;g.stroke()
 }
 g.font=(w<540?11:13)+'px Arial';
 g.fillStyle='#415e70';g.textAlign='right';g.textBaseline='middle';
 for(let j=0;j<=4;j++){
    const v=j*ceiling/4;line(L,lev(v),R,lev(v));g.fillText(str(v,3),L-5,lev(v))
 }
 g.textAlign='center';
 const lo=-half[hAx],hi=half[hAx],span=hi-lo;
 const step=niceStep(span/Math.max(2,Math.min(7,Math.floor((R-L)/70))));
 const first=Math.ceil(lo/step-1e-9)*step;
 for(let mm=first;mm<=hi+1e-9;mm+=step){
    if(Math.abs(mm)<step*1e-9)mm=0;
    const xj=at((mm-lo)/spacing[hAx]);line(xj,T,xj,B,'#e6ecee');g.fillText(clean(mm),xj,B+16)
 }
 if(isCT){
  g.fillStyle='rgba(13,146,135,.12)';
  for(let i=0;i<W;i++)if(raw.target[start+i])g.fillRect(at(i),T,at(i+1)-at(i),B-T)
 }
 curves.forEach((vs,k)=>{
  g.strokeStyle=colorOf(arms[k]);g.lineWidth=1.65;g.beginPath();
  for(let i=0;i<W;i++){const y=lev(vs[i]);if(!i)g.moveTo(at(i),y);else g.lineTo(at(i),y);g.lineTo(at(i+1),y)}
  g.stroke();
 });
 const x=at(state.col+.5);
 line(x,T,x,B,'#2b4c5f');
 curves.forEach((v,k)=>{
   g.beginPath();g.arc(x,lev(v[state.col]),3.7,0,Math.PI*2);
   g.fillStyle=colorOf(arms[k]);g.fill();g.lineWidth=1;g.strokeStyle='white';g.stroke()
 });
 const vIndex=flip[state.axis]?shape[vAx]-1-row:row;
 set('traceTitle','沿 '+state.axis[0].toUpperCase()+' 的剖面　'+state.axis[1].toUpperCase()+' = '+
  clean(mmOf(vAx,vIndex))+' mm'+(isCT?'　浅绿为靶区':'')+(clipped?'　部分读数高于图示范围':''));
}

const available=()=>online?Array.from({length:shape[dir[state.axis]]},(_,i)=>i):(embedded.indices?.[state.axis]||[]);
async function activate(at,explicit=false){
 const ticket=++drawStamp,axis=state.axis,choices=available();
 sizePanels();
 if(!choices.length){
   raw=shown=null;
   el('zeroInfo').hidden=true;set('zeroInfo','');el('panels').style.opacity='1';
   message('离线报告没有嵌入这一方向的切片，请从本机工作台打开全部切片。');
   set('coord','未嵌入该切面');
   el('readout').replaceChildren();
   for(const p of panelList)for(const c of [p.screen,p.overlay])c.getContext('2d').clearRect(0,0,c.width,c.height);
   return;
 }
 const k=choices.indexOf(at)>=0?at:choices.reduce((a,b)=>Math.abs(at-a)<=Math.abs(at-b)?a:b);
 const slider=el('layer');
 slider.max=choices.length-1;slider.value=choices.indexOf(k);
 el('prev').disabled=+slider.value===0;
 el('next').disabled=+slider.value===+slider.max;
 raw=shown=null;
 el('zeroInfo').hidden=true;
 set('zeroInfo','');
 el('readout').replaceChildren();
 el('panels').style.opacity='.55';
 set('coord','正在读切片…');
 message(null);
 try{
  const item=await frame(axis,k);
  if(ticket!==drawStamp)return;
  raw=item;state.at=k;
  set('coord',ord[dir[axis]].toUpperCase()+' = '+clean(mmOf(dir[axis],k))+' mm'+(k===at?'':' · 附近'));
  const hh=axisIndex(axis[0]),vv=axisIndex(axis[1]);
  set('direction',({xy:'横向 X 正向，向下 Y 正向',xz:'横向 X 正向，向上 Z 正向',yz:'横向 Y 正向，向上 Z 正向'})[axis]+
   '　·　'+ord[hh].toUpperCase()+' '+clean(-half[hh])+' 至 '+clean(half[hh])+' 毫米，'+
   ord[vv].toUpperCase()+' '+clean(-half[vv])+' 至 '+clean(half[vv])+' 毫米');
  if(k!==at&&explicit)message('此位置的精确切片未嵌入离线报告。当前为相近层，打开本机工作台可定位到该层。');
  el('panels').style.opacity='1';
  paint();
 }catch(err){if(ticket===drawStamp){message(err.message);set('coord','读取失败');for(const p of panelList)for(const c of [p.screen,p.overlay])c.getContext('2d').clearRect(0,0,c.width,c.height);el('readout').replaceChildren();el('trace').width=el('trace').width}}
}
function focusOn(i){
 if(!Number.isInteger(i)||!data.locations[i])throw Error('未知取样编号');
 state.position=i;el('site').value=i;
 const p=selected(),axis=state.axis;
 state.col=axisPoint(p.center,axis[0]);state.row=axisPoint(p.center,axis[1],true);
 positions(p.kind);
 return activate(idxOf(dir[axis],p.center[dir[axis]]),true);
}
function choosePlane(s){
 state.axis=s;
 for(const button of el('axes').children)button.setAttribute('aria-pressed',button.dataset.plane===s);
 set('hint',hintText());
 return focusOn(state.position);
}
function saveTable(slice){
 let table,name;
 if(slice){
  if(!shown)return;
  name='profile-'+state.axis+'-'+state.at+'-'+state.row+'.csv';
  table=[['x_mm','y_mm','z_mm','block_mm','voxel_mm','material','in_gtv','ct_value',...(calibration?['medium_id','density_g_cm3']:[]),
         ...arms.map(k=>k+'_uGy_per_million')]];
  const voxelMm=fmtSpacing().replace(/ × /g,'x');
  const [W]=dims[state.axis];
  for(let x=0;x<W;x++){
   const k=state.row*W+x;
   table.push([...planeCoords(x,state.row),NATIVE?1:state.pitch,voxelMm,data.labels[raw.mat[k]],
       isCT?raw.target[k]:'',isCT?raw.ct[k]:'',...(calibration?[raw.medium[k],mediaTable[raw.medium[k]].density]:[]),...arms.map(a=>shown[a][k])]);
  }
 }else{
  name='local-dose.csv';
  table=[['位置','点 A','点 B','X_mm','Y_mm','Z_mm','体素数','体积_mL','质量_g','靶内体积分数',
       ...arms.flatMap(k=>[k+'_uGy_per_million',k+'_rse']),...(duo?['GPU_minus_CPU_pct']:[]),...(sampling?.paired?['相对差标准误_百分点','GPU减CPU_剂量','剂量差标准误']:[])]];
  for(const p of data.locations)table.push([p.label,p.a,p.b,...p.center,p.voxels,p.voxels*V/1000,p.grams,p.in_gtv,
       ...arms.flatMap(a=>[p[a].dose,p[a].rse]),...(duo?[p.difference]:[]),...(sampling?.paired?[p.contrast?.pct_se,p.contrast?.delta,p.contrast?.se]:[])]);
 }
 const uri=URL.createObjectURL(new Blob(['\uFEFF'+table.map(r=>r.join(',')).join('\r\n')+'\r\n'],{type:'text/csv;charset=UTF-8'}));
 const dl=document.createElement('a');dl.download=name;dl.href=uri;document.body.append(dl);dl.click();dl.remove();
 setTimeout(()=>URL.revokeObjectURL(uri),3500)
}
function setupPitch(){
 const pitch=el('pitch');
 if(NATIVE){
  pitch.replaceChildren(new Option('原始体素（'+fmtSpacing()+' 毫米）','1'));
  pitch.value='1';pitch.disabled=true;state.pitch=1;
 }else{
  // Legacy 300 mm grids keep the historical 1 / 3 / 5 mm display choices.
  pitch.disabled=false;
 }
}
function main(){
 intro();provenance();independentGrid();structureReport();setupPanels();sizePanels();batchStats();setupPitch();
 for(const b of el('axes').children)b.onclick=()=>choosePlane(b.dataset.plane);
 for(const [i,b] of [...el('types').children].entries())b.onclick=()=>positions(i);
 el('site').onchange=()=>focusOn(+el('site').value);
 el('sites').onclick=event=>{
    const b=event.target.closest('[data-i]');
    if(b){focusOn(+b.dataset.i);el('visual').scrollIntoView({block:'start'})}
 };
 el('reset').onclick=()=>focusOn(state.position);
 el('save').onclick=()=>saveTable(false);el('lineCsv').onclick=()=>saveTable(true);
 el('next').onclick=el('prev').onclick=event=>{
    const delta=event.currentTarget.id==='next'?1:-1;
    const k=+el('layer').value+delta;
    if(k>=0&&k<=+el('layer').max)activate(available()[k]);
 };
 let task;
 el('layer').oninput=()=>{
    clearTimeout(task);
    const a=state.axis;
    task=setTimeout(()=>{if(state.axis===a)activate(available()[+el('layer').value])},40);
 };
 el('mix').oninput=el('outline').onchange=el('third').onchange=paint;
 let savedPitch=state.pitch;
 el('doseMode').onchange=()=>{
    const zero=el('doseMode').value==='zeros',pitch=el('pitch');
    if(zero&&!pitch.disabled)savedPitch=state.pitch;
    state.pitch=zero?1:(NATIVE?1:savedPitch);
    pitch.value=String(state.pitch);
    pitch.disabled=zero||NATIVE;
    paint();
 };
 el('pitch').onchange=()=>{state.pitch=NATIVE?1:+el('pitch').value;paint()};
 window.addEventListener('resize',profile);
 choosePlane(defaultAxis);
}
try{main()}catch(err){message(err.message);throw err}
