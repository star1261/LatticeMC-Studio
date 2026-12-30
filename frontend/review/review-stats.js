'use strict';
const ReviewStats=(()=>{
  const $=id=>document.getElementById(id);
  const fmt=(x,n=5)=>!Number.isFinite(x)?'—':x!==0&&Math.abs(x)<10**(-n)?x.toExponential(2):Number(x.toFixed(n)).toString();
  const signed=x=>Number.isFinite(x)?(x>0?'+':'')+fmt(x):'—';
  const pct=v=>Number.isFinite(v)?fmt(v*100,2)+'%':'—';
  const names=['A','B'];
  const labels={full:'完整',partial:'部分',unscored:'未计分',no_centres:'无体素中心'};
  const quantities=[['mean','平均剂量'],['d2','D2'],['d50','D50'],['d95','D95'],['d98','D98']];
  const reason={
    compact:'精简模式未保留逐批体素，无法重算标准误。',
    missing_blocks:'部分体素未保存逐批数据，无法给出全区标准误。',
    partial:'只统计计分区内的部分，不推算完整区域的标准误。',
    no_centres:'区域内没有命中剂量体素中心，请调整半径、边长或取样位置。',
    unscored:'区域在计分范围外，没有剂量读数。'
  };

  function table(id,headers,values){
    const target=$(id);
    target.replaceChildren();
    const node=(label,tag)=>{const cell=document.createElement(tag);cell.textContent=label;return cell;};
    const head=target.createTHead().insertRow();
    for(const h of headers)head.append(node(h,'th'));
    const body=target.createTBody();
    for(const row of values){
      const tr=body.insertRow();
      for(const v of row)tr.append(node(v,'td'));
    }
  }
  function cover(row){
    return labels[row.state]+(row.state==='partial'&&row.coverage!=null?' '+pct(row.coverage):'');
  }

  function graph(items){
    const svg=$('dvh'),legend=$('legend'),tip=$('hover');
    svg.replaceChildren();legend.replaceChildren();tip.textContent='';
    svg.onpointermove=svg.onpointerleave=null;
    function add(tag,attrs,label){
      const el=document.createElementNS('http://www.w3.org/2000/svg',tag);
      for(const [key,v] of Object.entries(attrs))el.setAttribute(key,v);
      if(label!=null)el.textContent=label;
      svg.append(el);return el;
    }
    const curves=items.map(a=>a.values?.dvh),colors=['#61dcce','#ffc56c'];
    const x0=52,y0=18,w=452,h=176;
    if(!curves.some(Boolean)){
      add('text',{x:265,y:120,'text-anchor':'middle'},'未取得区域剂量读数');return;
    }
    const top=Math.max(0,...curves.filter(Boolean).map(d=>d[0]));
    const max=top>0?top*1.05:1;
    const sqrt=$('dvhScale').value==='sqrt';
    const px=x=>x0+w*(sqrt?Math.sqrt(x/max):x/max), py=y=>y0+h*(1-y/100);
    for(let j=0;j<=4;j++){
      const y=py(j*25);
      add('line',{x1:x0,x2:x0+w,y1:y,y2:y,stroke:'#314354'});
      add('text',{x:x0-10,y:y+4,'text-anchor':'end'},j*25+'%');
    }
    for(let j=0;j<=5;j++){
      const k=max*(j/5)**(sqrt?2:1);
      add('text',{x:px(k),y:y0+h+21,'text-anchor':'middle'},Number(k.toPrecision(3)).toString());
    }
    add('text',{x:x0+w/2,y:239,'text-anchor':'middle'},'剂量（µGy / 百万入射光子）'+(sqrt?' · 平方根轴':''));
    curves.forEach((curve,i)=>{
      const key=document.createElement('span');key.className=i?'b':'a';
      key.textContent=names[i]+' · '+cover(items[i]);legend.append(key);
      if(!curve)return;
      const path='M'+px(0)+' '+py(100)+' '+curve.map((v,k)=>'L'+px(v)+' '+py(k)).reverse().join(' ');
      add('path',{d:path,fill:'none',stroke:colors[i],'stroke-width':2.5,'stroke-dasharray':i?'6 3':'none'});
    });
    const line=add('line',{x1:x0,x2:x0+w,stroke:'#93abbd','stroke-dasharray':'2 4'});
    const points=curves.map((_,i)=>add('circle',{r:4,fill:colors[i],stroke:'#13222c'}));
    function mark(p){
      const text=['D'+p];
      line.setAttribute('y1',py(p));line.setAttribute('y2',py(p));
      curves.forEach((v,i)=>{
        if(!v){points[i].setAttribute('visibility','hidden');return;}
        points[i].setAttribute('cx',px(v[p]));points[i].setAttribute('cy',py(p));
        text.push(names[i]+' '+fmt(v[p]));
      });
      if(curves.every(Boolean)&&curves.length===2&&items.every(r=>r.state==='full')){
        text.push('B − A '+signed(curves[1][p]-curves[0][p]));
      }
      tip.textContent=text.join('　');
    }
    mark(95);
    svg.onpointermove=e=>{
      const matrix=svg.getScreenCTM();if(!matrix)return;
      const point=new DOMPoint(e.clientX,e.clientY).matrixTransform(matrix.inverse());
      mark(Math.max(0,Math.min(100,Math.round(100*(1-(point.y-y0)/h)))));
    };
    svg.onpointerleave=()=>mark(95);
  }

  function current(result){
    const {items,delta}=result, pair=items.length===2;
    const messages=[];
    for(let i=0;i<items.length;i++){
      const r=items[i];
      if(r.reason)messages.push(names[i]+' · '+(reason[r.reason]||'无法读取区域统计。'));
      else if(r.state==='partial')messages.push(names[i]+' · 均值、DVH 与标准误仅对应已覆盖部分。');
    }
    if(pair&&!delta)messages.push('需要两边完整覆盖才显示区域差值。');
    $('resultNote').textContent=messages.join('　');
    const data=[];
    function row(label,f,change){
      data.push([label,...items.map(f),...(pair?[signed(change)]:[])]);
    }
    row('覆盖',cover);
    row('体素数',d=>d.cells.toLocaleString('zh-CN'));
    row('取样体积 mL',d=>fmt(d.volume_ml,4));
    row('质量 g',d=>fmt(d.grams,4));
    for(const [key,label] of quantities)row(label,d=>fmt(d.values?.[key]),delta?.[key]);
    row('均值标准误',d=>fmt(d.values?.se,6));
    row('相对标准误',d=>pct(d.values?.rse));
    row('有效批数',d=>d.blocks??'—');
    table('measures',pair?['指标','A','B','B − A']:['指标','A'],data);
    $('dvhScale').onchange=()=>graph(items);
    graph(items);
    $('data').hidden=false;$('csv').disabled=$('json').disabled=false;
  }

  function summary(model){
    const rows=[];
    for(const region of model.presets){
      region.items.forEach((r,i)=>rows.push([region.label,names[i],cover(r),fmt(r.volume_ml,3),
          ...quantities.map(([k])=>fmt(r.values?.[k])),pct(r.values?.rse)]));
    }
    table('all',['区域','结果','覆盖','体积 mL',...quantities.map(q=>q[1]),'相对标准误'],rows);
    $('methods').replaceChildren();
    model.studies.forEach((s,i)=>{
      const p=document.createElement('p'),a=document.createElement('a');
      a.textContent=names[i]+' · '+s.plan+(s.revision?' v'+s.revision:'')+' ↗';
      a.href='results/'+s.id+'/report.html';a.target='_blank';a.rel='noopener';
      const arm=s.arm==='cpu'?'Geant4':s.flight==='grouped'?'GPU 综合加速 · 优化调度':s.flight==='hybrid'?'GPU 综合加速':s.flight==='woodcock'?'GPU Woodcock':s.flight==='walk'?'GPU 同材料加速':'GPU 标准';
      p.append(a,'　'+arm+' · '+s.spectrum+' · '+s.photons.toLocaleString('zh-CN')+' 个光子 · 种子 '+s.seed+
        ' · '+s.grid.spacing_mm.join(' × ')+' mm · '+s.grid.shape.join(' × ')+' 个体素 · 任务 '+s.id);
      $('methods').append(p);
    });
  }

  function csvCell(value){
    if(value==null)return '';
    let text=String(value);
    if(typeof value==='string'&&/^\s*[=+\-@]/.test(text))text="'"+text;
    return '"'+text.replaceAll('"','""')+'"';
  }
  function download(model,result,kind){
    const coordinates=result.region||{};
    const notes={units:'µGy / 10⁶ incident photons',frame:'LPS mm',selection:'dose cell centres for custom regions',
      delta:'B minus A for fully covered regions. Descriptive only.'};
    const all=result.region?[...model.presets,result]:model.presets;
    let payload;
    if(kind==='json'){
      payload=JSON.stringify({notes,...model,selected:result},null,2);
    }else{
      const rows=[['区域','结果','任务','计算端','方案','版本','光子数','覆盖','覆盖率','体素数','体积 mL','质量 g',
        '均值 µGy/百万光子','D2','D50','D95','D98','均值标准误','相对标准误','批数','原因','区域 LPS mm',
        ...Array.from({length:101},(_,j)=>'DVH_D'+j)]];
      for(const item of all)item.items.forEach((r,i)=>{
        const study=model.studies[i],v=r.values;
        rows.push([item.label,names[i],study.id,study.arm,study.plan,study.revision,study.photons,
          labels[r.state],r.coverage,r.cells,r.volume_ml,r.grams,...quantities.map(([k])=>v?.[k]),
          v?.se,v?.rse,r.blocks,reason[r.reason],item.region?JSON.stringify(coordinates):'',
          ...(v?.dvh||Array(101).fill(null))]);
      });
      payload='\ufeff'+rows.map(row=>row.map(csvCell).join(',')).join('\r\n');
    }
    const url=URL.createObjectURL(new Blob([payload],{type:kind==='csv'?'text/csv;charset=utf-8':'application/json'}));
    const link=document.createElement('a');
    link.href=url;link.download='review-'+model.studies[0].id+'.'+kind;link.click();
    setTimeout(()=>URL.revokeObjectURL(url),2500);
  }
  return {current,summary,download,fmt};
})();
