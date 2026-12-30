'use strict';
// The viewer reads checked profiles only; all axes come from the verified source.
window.WaterProfiles=(()=>{
  const panel=document.getElementById('waterProfiles'),el=k=>document.getElementById('wp'+k);
  const names={depth:'中心轴深度剂量',u:'横向 U',v:'纵向 V',X:'X · 左右',Y:'Y · 前后',Z:'Z · 足头'};
  const fmt=x=>Number(x.toPrecision(5)).toString();
  const normal={max:'本轴最高点',axis:'该深度中心点',volume:'全水箱最高点'};
  let task=null,report=null,turn=0,request,download;
  function clear(message){
    turn++;report=null;
    el('Csv').disabled=el('Json').disabled=el('Axis').disabled=true;
    el('View').hidden=true;el('Status').className='';el('Status').textContent=message;
  }
  function open(row,arm){
    if(panel.open)return;
    task={id:row.id,arm,sha:row.results[arm].grid_sha256,fixed:!!row.delivery.fixed_frame};
    el('Origin').textContent=(arm==='gpu'?'GPU':'Geant4')+' · '+row.request.photons.toLocaleString('zh-CN')+' 个透射光子';
    el('Depth').value=100;el('DepthBox').hidden=true;
    el('Axis').replaceChildren(...(task.fixed?['depth','u','v']:['X','Y','Z']).map(k=>new Option(names[k],k)));
    panel.showModal();load();
  }
  async function load(){
    clear('正在核对原始水箱计分…');
    const epoch=turn;
    try{
      const depth=Number(el('Depth').value);
      if(!Number.isFinite(depth)||depth<=0||depth>=300)throw Error('请填写有效的剖面深度。');
      const r=await request('linac',{action:'profiles',id:task.id,arm:task.arm,depth_mm:depth});
      if(!panel.open||epoch!==turn)return;
      if(r.grid_sha256!==task.sha||r.arm!==task.arm||(r.mode==='beam')!==task.fixed)
        throw Error('所选记录已变更，请重新打开。');
      report=r;
      el('Csv').disabled=el('Json').disabled=el('Axis').disabled=false;
      el('View').hidden=false;choose();
    }catch(e){if(epoch===turn&&panel.open){clear(e.message);el('Status').className='problem';}}
  }
  function selected(){return report.lines.find(v=>v.name===el('Axis').value);}
  function choose(){
    if(!report)return;
    const a=selected(),slider=el('Sample');
    el('DepthBox').hidden=a.norm!=='axis';
    slider.max=a.x.length-1;
    slider.value=a.name==='depth'?a.transmitted.indexOf(Math.max(...a.transmitted)):Math.floor(a.x.length/2);
    const basis=report.mode==='beam'?'固定方向 · SSD '+fmt(report.ssd_mm)+' mm':'等中心三轴 · 无单一深度曲线';
    el('Status').textContent=basis+' · '+(a.percent?'归一到'+normal[a.norm]:'参考值为零，显示能量')+
      ' · '+report.pitch_mm+' mm 取样';
    draw();
  }
  const L=82,R=796,T=21,B=264;
  function draw(){
    if(!report)return;
    const line=selected(),values=line.percent||line.transmitted;
    const g=el('Plot').getContext('2d');
    const i=Number(el('Sample').value),x=j=>values.length===1?(L+R)/2:L+(R-L)*j/(values.length-1);
    const peak=Math.max(...values),max=peak>0?peak*1.08:1,y=v=>B-(B-T)*v/max;
    g.setTransform(2,0,0,2,0,0);g.clearRect(0,0,820,310);
    g.font='13px system-ui,sans-serif';g.textBaseline='middle';g.lineWidth=1;
    g.fillStyle='#4a6677';g.textAlign='left';g.fillText(line.percent?'%':'MeV / 10⁶',8,9);
    for(let k=0;k<=4;k++){
      const v=k*max/4;g.fillStyle='#46667a';g.strokeStyle='#e2ecf0';g.textAlign='right';
      g.fillText(Number(v.toPrecision(4)).toString(),L-8,y(v));
      g.beginPath();g.moveTo(L,y(v));g.lineTo(R,y(v));g.stroke();
      const j=Math.round(k*(values.length-1)/4);
      g.textAlign='center';g.fillText(fmt(line.x[j]),x(j),B+15);
    }
    g.textAlign='center';g.fillText((line.name==='depth'?'水面下深度':'距中心偏移')+' (mm)',(R+L)/2,301);
    g.beginPath();values.forEach((v,j)=>j?g.lineTo(x(j),y(v)):g.moveTo(x(j),y(v)));
    g.lineWidth=2;g.strokeStyle='#007d75';g.stroke();
    g.lineWidth=1;g.strokeStyle='#a55e1a';g.setLineDash([3,4]);g.beginPath();g.moveTo(x(i),T);g.lineTo(x(i),B);g.stroke();
    g.setLineDash([]);g.fillStyle='#ae570e';g.beginPath();g.arc(x(i),y(values[i]),4.5,0,2*Math.PI);g.fill();
    el('Point').textContent=fmt(line.x[i])+' mm  ·  '+(line.percent?fmt(values[i])+'%  ·  ':'')+
      fmt(line.transmitted[i])+' MeV / 10⁶ 透射光子';
  }
  function save(kind){
    if(!report)return;
    const name='water-'+task.id+'-'+task.arm+'-profiles';
    if(kind==='json')return download(JSON.stringify(report,null,2),name+'.json','application/json');
    const csv=['axis,position_mm,profile_depth_mm,MeV_per_million_transmitted,normalization,reference_MeV_per_million,percent,photons,engine,grid_sha256'];
    for(const l of report.lines)l.x.forEach((d,i)=>csv.push([l.name,d,l.norm==='axis'?report.depth_mm:'',
      l.transmitted[i],l.norm,l.reference,l.percent?l.percent[i]:'',report.photons,report.arm,report.grid_sha256].join(',')));
    download(csv.join('\r\n')+'\r\n',name+'.csv','text/csv');
  }
  function bind(req,file){
    request=req;download=file;
    el('Close').onclick=()=>panel.close();
    panel.onclose=()=>{clear('');task=null;};
    el('Depth').oninput=()=>clear('确认深度后更新曲线。');
    el('Depth').onchange=load;
    el('Depth').onkeydown=e=>{if(e.key==='Enter')el('Depth').blur();};
    el('Axis').onchange=choose;
    el('Sample').oninput=draw;
    el('Plot').onpointermove=e=>{
      if(!report)return;
      const rect=el('Plot').getBoundingClientRect(),t=((e.clientX-rect.left)*820/rect.width-L)/(R-L);
      el('Sample').value=Math.round(Math.min(1,Math.max(0,t))*Number(el('Sample').max));draw();
    };
    el('Json').onclick=()=>save('json');el('Csv').onclick=()=>save('csv');
  }
  return {open,bind};
})();
