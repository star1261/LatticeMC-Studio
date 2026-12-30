'use strict';
// Compare the same point sets before any transport. This is a shape
// diagnostic and has no patient-dose objective or prescription.
(()=>{
const {catalog,apply}=BeamPaths;
function median(x){
  if(!x.length)return null;
  const a=x.slice().sort((a,b)=>a-b),m=a.length>>1;
  return a.length%2?a[m]:(a[m]+a[m-1])/2;
}
function paired(cfg,profiles){
  const list=profiles?.pairs||[],result=[[],[],[]];
  for(const p of list){
    const i=p.a-1,j=p.b-1,a=cfg.points[i],b=cfg.points[j];
    if(!a||!b)continue;
    const delta=a.map((v,d)=>Math.abs(v-b[d]));
    const axis=delta.findIndex(v=>v>1e-6);
    if(axis<0||delta.some((v,d)=>d!==axis&&v>1e-6))continue;
    result[axis].push({i,j,p,length:delta[axis],q:a.map((v,d)=>(v+b[d])/2)});
  }
  const lengths=result.flat().map(row=>row.length);
  const spacing=lengths.length?Math.min(...lengths):null;
  return {spacing,axes:result.map(group=>group.filter(r=>Math.abs(r.length-spacing)<1e-6))};
}
function sampleSet(cfg,review,ct,profiles,mask,point,depth=1){
  const centres=cfg.points,{spacing,axes}=paired(cfg,profiles);
  const groups={centres,axes,spacing,on:[],off:[],ring:[],layers:[],point:point.slice()};
  const shape=ct.shape,step=ct.spacing_mm,first=ct.first_center_rel_mm??
    ct.first_center_mm.map((v,d)=>v-ct.center_mm[d]);
  if(!mask||mask.length!==Math.ceil(shape.reduce((x,y)=>x*y)/8))return groups;
  const nearest=(v,d)=>Math.round((v-first[d])/step[d]);
  const mm=(k,d)=>first[d]+k*step[d];
  const iy=nearest(point[1],1),iz=nearest(point[2],2);
  const accept=(arr,x,y,z)=>{
    if(y<0||y>=shape[1]||z<0||z>=shape[2])return;
    const flat=(x*shape[1]+y)*shape[2]+z;
    if(mask[flat>>>3]&(1<<(flat&7)))return;
    arr.push([mm(x,0),mm(y,1),mm(z,2)]);
  };
  const ys=[...new Set(centres.map(p=>p[1]))].sort((a,b)=>a-b);
  const between=ys.slice(1).map((y,i)=>(y+ys[i])/2);
  const width=Math.max(...centres.map((_,i)=>review?.balls[i]?.beam_mm??10));
  const separated=ys.length>1&&ys.length<=16&&ys.slice(1).every((y,i)=>y-ys[i]>Math.max(2*step[1],width));
  const lo=Math.ceil((Math.max(...centres.map(p=>Math.abs(p[0])))+20)/10)*10,hi=lo+20;
  groups.strip=[lo,hi];
  groups.y=mm(iy,1);groups.z=mm(iz,2);
  const radius=Math.min(16,Math.max(0,Math.floor((depth-1)/2)));
  if(separated)for(let z=Math.max(0,iz-radius);z<=Math.min(iz+radius,shape[2]-1);z++)
    groups.layers.push({z,on:z===iz?groups.on:[],off:z===iz?groups.off:[]});
  // One fixed physical strip on XY and one annulus in XZ, independent of
  // the tested angles. Include both CT sides and reject native GTV bits.
  const ring=[];
  const xStart=Math.max(0,Math.floor((-hi-first[0])/step[0]));
  const xEnd=Math.min(shape[0]-1,Math.ceil((hi-first[0])/step[0]));
  const zStart=Math.max(0,iz-Math.ceil(hi/step[2])),zEnd=Math.min(shape[2]-1,iz+Math.ceil(hi/step[2]));
  const stride=Math.max(1,Math.ceil(Math.sqrt((xEnd-xStart+1)*(zEnd-zStart+1)/160000)));
  for(let x=xStart;x<=xEnd;x++){
    const abs=Math.abs(mm(x,0));
    if(separated&&abs>=lo&&abs<=hi){
      for(const layer of groups.layers){
        for(const y of ys)accept(layer.on,x,nearest(y,1),layer.z);
        for(const y of between)accept(layer.off,x,nearest(y,1),layer.z);
      }
    }
    if((x-xStart)%stride)continue;
    for(let z=zStart;z<=zEnd;z+=stride){
      const d2=abs**2+(mm(z,2)-groups.z)**2;
      if(d2>=lo**2&&d2<=hi**2)accept(ring,x,iy,z);
    }
  }
  const count=Math.min(2400,ring.length);
  groups.ring=Array.from({length:count},(_,i)=>ring[Math.floor((i+.5)*ring.length/count)]);
  return groups;
}
function strip(on,off){
  const a=median(on),b=median(off);
  return {on:a,off:b,delta:a!=null&&b!=null&&a+b>0?Math.abs(a-b)/(a+b):null,
    zeros:off.length?off.filter(x=>x===0).length/off.length:null};
}
function profileStats(set,arm){
  return set.axes.map(group=>{
    const values=group.map(r=>r.p.arms?.[arm]).filter(v=>Number.isFinite(v?.pvdr)&&
      Number.isFinite(v?.peak_mean)&&Number.isFinite(v.valley?.dose));
    return {n:values.length,peak:median(values.map(v=>v.peak_mean)),
      valley:median(values.map(v=>v.valley.dose)),ratio:median(values.map(v=>v.pvdr))};
  });
}
function compare(cfg,review,ct,set){
  const model=path=>new BeamCoverage({...cfg,plan:{beam:apply(cfg.plan?.beam||{},path)}},review,ct);
  const values=(m,arr)=>arr.map(q=>m.probe(q,true));
  const continuous=model(catalog.find(([id])=>id==='xz')[2]);
  const ref=values(continuous,set.ring),energy=ref.reduce((a,x)=>a+x*x,0);
  const evaluate=([id,title,path])=>{
    const m=model(path),centres=values(m,set.centres);
    const a=values(m,set.on),b=values(m,set.off);
    const axes=set.axes.map(rows=>median(rows.map(({q,i,j})=>{
      const ends=(centres[i]+centres[j])/2;
      return ends>0?m.probe(q,true)/ends:null;
    }).filter(Number.isFinite)));
    const same=['xz24','xz120','xz'].includes(id)||(!id&&['preset','arc'].includes(path.mode));
    const annulus=same?values(m,set.ring):[];
    const layers=set.layers.map(row=>{
      const on=row.on===set.on?a:values(m,row.on),off=row.off===set.off?b:values(m,row.off);
      return {z:row.z,n:on.length,m:off.length,empty:off.filter(x=>x===0).length,...strip(on,off)};
    });
    const contrasts=layers.map(l=>l.delta).filter(Number.isFinite);
    const gaps=layers.reduce((n,l)=>n+l.m,0);
    return {id,title,path,...strip(a,b),centre:median(centres),axes,
      layers,gaps,empty:gaps?layers.reduce((n,l)=>n+l.empty,0):null,
      valid:contrasts.length,median:median(contrasts),max:contrasts.length?Math.max(...contrasts):null,
      ripple:same&&energy>0?Math.sqrt(annulus.reduce((s,x,i)=>s+(x-ref[i])**2,0)/energy):null,
      partial:m.kind==='preview'};
  };
  return evaluate;
}
function csv(set,items){
  const names=['path','x_mm','y_mm','z_mm','strip_start_mm','strip_end_mm','n_band','n_gap','n_ring',
    'xz_relative_rms','band_median','gap_median','contrast','gap_zero_fraction','center_median',
    'pair_spacing_mm','x_mid_over_center','y_mid_over_center','z_mid_over_center','approximate',
    'layers','defined_contrasts','median_contrast','max_contrast','gap_samples','gap_uncovered',
    'layer_index_1based','layer_n_band','layer_n_gap','layer_band','layer_gap','layer_contrast','layer_uncovered'];
  return [names,...items.flatMap(r=>(r.layers.length?r.layers:[{}]).map(layer=>[r.id||'original',
    ...set.point,...(set.strip||[null,null]),set.on.length,set.off.length,set.ring.length,
    r.ripple,r.on,r.off,r.delta,r.zeros,r.centre,set.spacing,...r.axes,+r.partial,
    r.layers.length,r.valid,r.median,r.max,r.gaps,r.empty,layer.z==null?null:layer.z+1,
    layer.n,layer.m,layer.on,layer.off,layer.delta,layer.empty]))]
    .map(row=>row.map(x=>x??'').join(',')).join('\r\n')+'\r\n';
}
function mount(opts,callbacks){
  const {$,node,nf,record,review,profiles,primary,download}=opts;
  const {config:cfg,geometry:ct}=record;
  const select=$('beamPreset'),results=$('screenResults'),restore=$('beamRestore');
  const percent=v=>v==null?'—':nf(v*100,4)+'%';
  const group=node('optgroup');group.label='固定 XZ 平面';
  const other=node('optgroup');other.label='连续方位角 · 改变路径';
  catalog.forEach(([key,title],i)=>(i<3?group:other).append(new Option(title,key)));
  select.replaceChildren(new Option('原任务路径',''),group,other);
  let alternate=null,set=null,items=[],snapshot=null,observed=null;
  function highlight(){
    const base=items[0],test=items.find(r=>r.id===select.value),tag=$('screenSummary');
    tag.hidden=!select.value||!test?.gaps||!base?.gaps;
    if(tag.hidden)return;
    tag.textContent='固定取样 · '+set.layers.length+' 层　带间无直射 '+base.empty+' / '+base.gaps+
      ' → '+test.empty+' / '+test.gaps+'　对比度中位数 '+percent(base.median)+' → '+percent(test.median)+
      '（全部球心与方向）';
  }
  function switchPath(){
    const selected=catalog.find(([id])=>id===select.value);
    if(selected)alternate=selected[0];
    restore.disabled=alternate==null;
    restore.textContent=selected?'切回原路径':'切到候选路径';
    $('beamPreviewTag').dataset.test=String(!!selected);
    $('beamPreviewTag').textContent=selected?'仅预览 · 左图剂量不变':'科研圆束';
    for(const row of $('screenTable').querySelectorAll('tr[data-id]'))
      row.dataset.picked=String(row.dataset.id===select.value);
    callbacks.change(selected?.[2]||null);
    highlight();
  }
  select.onchange=switchPath;
  restore.onclick=()=>{select.value=select.value?'':alternate;switchPath();};
  function showStats(){
    if(!set)return;
    const arm=primary(),lines=profileStats(set,arm);
    const groupMean=kind=>record.locations.find(r=>r.role==='group'&&r.owner==null&&r.kind===kind)?.stats?.[arm]?.mean;
    const core=groupMean('core'),mid=groupMean('midpoint'),sample=observed?.[arm];
    const info=['原任务 · '+opts.engines[arm]];
    if(sample?.on!=null&&sample.off!=null)info.push('同点剂量中位数 '+nf(sample.on,5)+' / '+nf(sample.off,5)+' µGy / 10⁶');
    if(lines.some(x=>x.n))info.push('连线峰谷比中位数 '+lines.map((x,i)=>'XYZ'[i]+' '+nf(x.ratio)+'（'+x.n+' 对）').join('　'));
    if(core!=null&&mid>0)info.push('核心与中点均值比 '+nf(core/mid));
    $('screenReadout').textContent=info.join('　·　');
    $('axisDetails').hidden=!lines.some(x=>x.n);
    const sheet=node('table'),heading=sheet.createTHead().insertRow(),body=sheet.createTBody();
    for(const name of ['方向','有效球对','峰均值 · µGy / 10⁶','谷值 · µGy / 10⁶','连线峰谷比'])heading.append(node('th',name));
    lines.forEach((r,i)=>{
      const tr=body.insertRow();
      for(const text of ['XYZ'[i],r.n,nf(r.peak,6),nf(r.valley,6),nf(r.ratio,6)])tr.insertCell().textContent=text;
    });
    $('screenProfiles').replaceChildren(sheet);
  }
  function table(){
    const el=node('table'),header=el.createTHead().insertRow(),body=el.createTBody();
    const multi=set.layers.length>1;
    const headings=multi?['多层零覆盖','对比度中位','对比度最高','有效层']:['带间零覆盖'];
    for(const label of ['预览路径','平面内偏差',...headings,'带上','带间','对比度','球心','X 中点比','Y 中点比','Z 中点比'])
      header.append(node('th',label));
    for(const item of items){
      const tr=body.insertRow(),td=tr.insertCell(),pick=node('button',item.title+(item.partial?' *':''));
      tr.dataset.id=item.id;tr.dataset.picked=String(item.id===select.value);
      if(item.id==='xz24'||item.id==='xy')tr.dataset.group='true';
      pick.onclick=()=>{select.value=item.id;switchPath();$('beamTools').scrollIntoView({block:'start'});};
      td.append(pick);
      tr.insertCell().textContent=percent(item.ripple);
      if(multi){
        tr.insertCell().textContent=item.gaps?item.empty+' / '+item.gaps:'—';
        tr.insertCell().textContent=percent(item.median);
        tr.insertCell().textContent=percent(item.max);
        tr.insertCell().textContent=item.valid+' / '+set.layers.length;
      }else tr.insertCell().textContent=percent(item.zeros);
      for(const v of [item.on,item.off,item.delta,item.centre,...item.axes])
        tr.insertCell().textContent=percent(v);
    }
    $('screenTable').replaceChildren(el);
    const unit=set.strip?'|X| '+set.strip.join('–')+' mm':'';
    $('screenPoint').textContent='以 CT 中心为原点　'+set.point.map((x,i)=>'XYZ'[i]+' '+nf(x,6)).join('　')+
      ' mm'+(set.spacing==null?'':'　·　'+nf(set.spacing)+' mm 球对')+
      (multi?'　·　横断面第 '+(set.layers[0].z+1)+'–'+(set.layers.at(-1).z+1)+' 层':'');
    $('screenMethod').textContent=(set.strip?
      '按原 CT 体素中心取样并排除 GTV。横断面 '+unit+'，带上 '+set.on.length+' 点、带间 '+set.off.length+
      ' 点。冠状面外环以 X 为 0、Z 为取样层为圆心，半径 '+set.strip.join('–')+' mm，共 '+set.ring.length+
      ' 点。未按组织类型过滤。':'当前报告缺少完整 GTV 掩膜，仅比较球心与球对。')+
      (multi?' 多层零覆盖为带间没有直射的点数 / 总点数。只有带上和带间均有取样且两组中位数之和大于零的层才计入对比度统计。带上、带间和单层对比度取当前层。':'')+
      ' 取样集仅在再次点击同点筛选时更新。首行是原任务，下面两组分别对照角度密度与连续旋转路径。'+
      (items.some(r=>r.partial)?' 带 * 的角度范围使用离散近似。':'');
    showStats();highlight();
  }
  $('screenPaths').onclick=async()=>{
    const button=$('screenPaths');
    if(button.disabled)return;
    button.disabled=true;button.textContent='筛选中…';
    const position=callbacks.snapshot(),depth=Number($('screenDepth').value);
    try{
      const mask=await callbacks.mask();
      const points=sampleSet(cfg,review,ct,profiles,mask,position.point,depth);
      const run=compare(cfg,review,ct,points),list=[];
      const base=cfg.plan?.beam??{mode:'preset'};
      for(const spec of [['','原任务',base],...catalog]){
        await new Promise(resolve=>setTimeout(resolve,0));
        list.push(run(spec));
      }
      const dose=await callbacks.measured(points,position);
      snapshot=position;set=points;items=list;observed=dose;table();
      results.hidden=$('beamTools').hidden;results.open=true;
      if(!results.hidden&&!opts.frames.startCoverage)results.scrollIntoView({block:'nearest'});
    }catch(e){$('problem').textContent='路径筛选未完成。'+e.message;}
    finally{button.disabled=false;button.textContent='同点筛选';}
  };
  $('screenBack').onclick=()=>{if(snapshot)callbacks.back(snapshot);};
  $('screenCsv').onclick=()=>download(csv(set,items),'text/csv','beam-geometry.csv');
  return enabled=>{results.hidden=!enabled||!set;if(enabled)showStats();};
}
window.BeamScreen={median,sampleSet,strip,profileStats,compare,csv,mount};
})();
