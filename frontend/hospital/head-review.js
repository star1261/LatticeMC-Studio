'use strict';
// Numeric, anonymous comparison packages only. No file path or beam instructions.
window.HeadReview=(()=>{
  const el=k=>document.getElementById('hr'+k);
  const panel=document.getElementById('headReview');
  const phases={open:'静态开野',small:'小野',dynamic:'动态叶片',water_ct:'等效水 CT',
    heterogeneous:'非均匀体模',fixed:'常规固定野',imrt:'调强野',vmat:'旋转调强',lattice:'晶格方案'};
  const metrics={pdd:'深度剂量',cross:'横向剖面',inline:'纵向剖面',output:'输出因子',
    slit:'动态狭缝',gy_mu:'参考点',dvh:'剂量体积',peak_valley:'峰谷比'};
  const groups={fit:'建模',independent:'独立',holdout:'留出'};
  const phasesState={consistent:'数据一致',missing:'缺记录',failed:'未通过',waiting:'待前项'};
  const states={ok:'限内',no_reference:'缺参考点',outside:'超限',incomplete:'未覆盖',uncertain:'不确定'};
  const node=(tag,s)=>{const a=document.createElement(tag);if(s!=null)a.textContent=s;return a;};
  const fmt=x=>Number.isFinite(x)?Number(x.toPrecision(4)).toString():'—';
  const period=p=>p==='course'?'全程':'单次';
  let report=null,serial=0,request;
  function download(value,name){
    const a=node('a'),u=URL.createObjectURL(new Blob([JSON.stringify(value,null,2)],{type:'application/json'}));
    a.href=u;a.download=name+'.json';a.click();setTimeout(()=>URL.revokeObjectURL(u),1500);
  }
  function clear(status){
    serial++;report=null;
    el('Content').hidden=true;el('Save').disabled=true;el('File').value='';
    for(const k of ['Stages','Model','Rows','Missing'])el(k).replaceChildren();
    el('Status').textContent=status;el('Status').className='';
  }
  function section(row){
    for(const button of el('Stages').children)button.setAttribute('aria-pressed',String(button.dataset.key===row.key));
    el('StageTitle').textContent=phases[row.key];
    const box=el('Rows'),items=report.results.filter(r=>r.stage===row.key);
    box.replaceChildren();
    if(items.length){
      const table=node('table'),head=table.createTHead().insertRow(),body=table.createTBody();
      for(const k of ['样本','项目','点数','最大偏差','预设限值','结果'])head.append(node('th',k));
      for(const r of items){
        const tr=body.insertRow(),unit=r.unit==='percent'?' pp':r.unit==='ratio'?'':' Gy/MU';
        const show=r.errors?fmt(r.errors.max_abs)+unit:'—';
        for(const value of [groups[r.subset],metrics[r.metric]+' · '+period(r.period),
          r.covered+'/'+r.total,show,fmt(r.limit)+unit,states[r.state]])tr.append(node('td',value));
        tr.dataset.state=r.state;
        if(r.errors)tr.title='均方根误差 '+fmt(r.errors.rms)+unit+' · 不确定度 '+fmt(r.uncertainty)+unit;
      }
      box.append(table);
    }
    const missing=el('Missing');
    missing.replaceChildren();
    if(row.missing.length){
      for(const kind of ['independent','holdout']){
        const subset=row.missing.filter(([k])=>k===kind);
        if(subset.length)missing.append(node('p',groups[kind]+'组尚缺 '+subset.map(([,m,p])=>metrics[m]+'（'+period(p)+'）').join('、')));
      }
    }
    if(row.state==='waiting')missing.append(node('p','此前阶段尚未满足，暂不判为通过。'));
    if(items.length)missing.append(node('p','pp 为百分点。误差限来自核验包。'));
  }
  function render(r){
    report=r;
    const m=r.model,s=m.source,example=r.origin==='synthetic';
    el('Status').className=example?'sample':'';
    el('Status').textContent=example?'合成示例 · 含故意超限的动态狭缝，不能作为实测依据':'本机核验 · 未独立核实资料来源';
    const summary=el('Model');
    const cells=[
      ['模型版本',m.alias+' / '+m.revision],
      ['射束',m.nominal_mv+' MV'+(m.mode==='fff'?' FFF':' · 均整')],
      ['源平面',(s.kind==='phase_space'?'相空间':'能谱')+' · '+s.plane_mm+' mm'],
      ['样本组 · 建模 / 独立 / 留出',Object.values(groups).map((_,i)=>r.groups[Object.keys(groups)[i]]).join(' / ')]
    ];
    for(const [name,v] of cells){
      const cell=node('div');cell.append(node('span',name),node('strong',v));summary.append(cell);
    }
    for(const row of r.stages){
      const btn=node('button');btn.type='button';btn.dataset.key=row.key;btn.dataset.state=row.state;
      btn.append(node('span',phases[row.key]),node('small',phasesState[row.state]));
      btn.onclick=()=>section(row);el('Stages').append(btn);
    }
    el('Content').hidden=false;el('Save').disabled=false;
    el('Limit').textContent=(s.counted==='incident'?'入射':'透射')+'光子计数 · 仅核对外部曲线和参考条件 · 未启用患者绝对剂量或设备约束。';
    section(r.stages.find(t=>t.state==='failed')||r.stages[0]);
  }
  async function read(file,template=false){
    clear('正在本机核对…');
    const job=serial;
    try{
      if(file&&(!file.size||file.size>800000))throw Error('请选择不超过 800 KB 的核验包。');
      const arg=file?{action:'review',contents:await file.text()}:{action:'example'};
      if(job!==serial||!panel.open)return;
      const resp=await request('beam-evidence',arg);
      if(job!==serial||!panel.open)return;
      if(template)download(resp.bundle,'LatticeMC-head-synthetic-template');
      render(resp.review);
    }catch(e){
      if(job!==serial||!panel.open)return;
      clear(e.message||'无法读取核验包。');el('Status').className='problem';
    }
  }
  function bind(handler){
    request=handler;
    document.getElementById('wlReview').onclick=()=>{
      clear('选择匿名 JSON 核验包。可先看合成示例，核验数据只用于本次查看。');
      panel.showModal();
    };
    panel.onclose=()=>clear('');
    el('Close').onclick=()=>panel.close();
    el('Choose').onclick=()=>el('File').click();
    el('File').onchange=()=>{const f=el('File').files[0];if(f)read(f);};
    el('Template').onclick=()=>read(null,true);
    el('Example').onclick=()=>read(null);
    el('Save').onclick=()=>{if(report)download(report,'LatticeMC-head-review-'+report.bundle_sha256.slice(0,12));};
  }
  return {bind};
})();
