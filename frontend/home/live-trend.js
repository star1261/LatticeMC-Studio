'use strict';

window.mountLiveTrend = function ({$, bind, visible, text, fmt, longConfig, totalMode, perPacket}) {
  function savedLabel(job){
    const live=job.live;
    if(totalMode(job.config))return '已保存 '+fmt.format(live?.photons||0)+' 个光子';
    return '已保存 '+fmt.format(live?.packets||0)+' 包 · '+(job.config.engine==='pair'?'每端 ':'')+
      fmt.format(live?.photons||0)+' 个光子';
  }
  function duration(seconds){
    if(!Number.isFinite(seconds)||seconds<0)return '';
    const minutes=Math.ceil(seconds/60),hours=Math.floor(minutes/60);
    if(seconds<60)return '不到 1 分钟';
    if(hours>=24)return Math.floor(hours/24)+' 天 '+hours%24+' 小时';
    return (hours?hours+' 小时 ':'')+(minutes%60?minutes%60+' 分钟':'');
  }
  const liveNumber=(v,d=6)=>Number.isFinite(v)?v.toFixed(d):'—';
  const livePercent=v=>Number.isFinite(v)?(v*100).toFixed(2)+'%':'—';
  let chartJob=null;
  function drawLive(){
    if(!chartJob||$('job').hidden||$('live').hidden||$('liveGraph').hidden)return;
    const canvas=$('liveCanvas'),ctx=canvas.getContext('2d');
    const {width:w,height:h}=canvas.getBoundingClientRect(),scale=window.devicePixelRatio||1;
    const k=$('liveMetric').value,percent=k.endsWith('_rse');
    const sequence=chartJob.live.trend;
    const samples=sequence.filter(s=>Number.isFinite(s[k]));
    const format=v=>percent?livePercent(v):liveNumber(v,k==='ratio'?4:6);
    const first=samples[0],last=samples.at(-1);
    const target=chartJob.live.decision?.limits?.[k];
    const marker=chartJob.config.adaptive&&percent&&Number.isFinite(target)?target:null;
    canvas.setAttribute('aria-label',!samples.length?'暂无可用读数':$('liveMetric').selectedOptions[0].textContent+'，'+
      fmt.format(first.packets)+' 包时为 '+format(first[k])+'，'+fmt.format(last.packets)+' 包时为 '+format(last[k])+
      (marker!==null?'，目标 '+format(marker):''));
    if(!w||!h)return;
    canvas.width=Math.round(w*scale);canvas.height=Math.round(h*scale);
    ctx.scale(scale,scale);
    ctx.font='12px "Microsoft YaHei UI", sans-serif';ctx.fillStyle='#526b7c';
    if(!samples.length){ctx.fillText('暂无可用读数',5,48);return;}
    const values=samples.map(s=>s[k]);
    if(marker!==null)values.push(marker);
    const hi=Math.max(...values),lo=Math.min(...values);
    const pad=Math.max(.1*(hi-lo),hi*.005,1e-7),max=hi+pad,min=Math.max(0,lo-pad);
    const left=Math.ceil(ctx.measureText(format(max)).width)+8,right=w-12,top=14,bottom=h-24;
    const start=sequence[0].packets,end=sequence.at(-1).packets;
    const x=s=>end===start?(left+right)/2:left+(s.packets-start)/(end-start)*(right-left);
    const y=v=>bottom-(v-min)/(max-min)*(bottom-top);
    function rule(value,style){
      ctx.beginPath();ctx.moveTo(left,y(value));ctx.lineTo(right,y(value));ctx.strokeStyle=style;ctx.stroke();
    }
    ctx.textAlign='right';
    for(const v of [min,(min+max)/2,max]){
      ctx.fillText(format(v),left-6,y(v)+4);
      rule(v,'#dce5eb');
    }
    const firstTick=fmt.format(start)+' 包',lastTick=fmt.format(end)+' 包';
    if(marker!==null){
      ctx.setLineDash([4,3]);rule(marker,'#a05706');ctx.setLineDash([]);
      ctx.fillStyle='#864800';ctx.textAlign='center';
      const targetLabel='目标 '+format(marker);
      const space=right-left-2*Math.max(ctx.measureText(firstTick).width,ctx.measureText(lastTick).width);
      if(end!==start&&space>ctx.measureText(targetLabel).width+12)ctx.fillText(targetLabel,(left+right)/2,h-3);
    }
    ctx.textAlign='left';ctx.fillStyle='#526b7c';
    if(end!==start)ctx.fillText(firstTick,left,h-3);
    ctx.textAlign=end===start?'center':'right';ctx.fillText(lastTick,end===start?(left+right)/2:right,h-3);
    ctx.lineWidth=1.7;ctx.strokeStyle='#007b70';ctx.fillStyle='#007b70';
    ctx.beginPath();let linked=false;
    for(const s of sequence){
      if(!Number.isFinite(s[k])){linked=false;continue;}
      if(linked)ctx.lineTo(x(s),y(s[k]));else ctx.moveTo(x(s),y(s[k]));
      linked=true;
    }
    ctx.stroke();
    for(const s of samples){
      if(samples.length>40&&s!==last&&s!==first)continue;
      ctx.beginPath();ctx.arc(x(s),y(s[k]),s===last?3.6:2.1,0,Math.PI*2);ctx.fill();
    }
  }
  function showLive(job,running){
    const isLong=longConfig(job.config),live=job.live;
    chartJob=isLong?job:null;
    visible('live',isLong&&(running||live||job.resumable));
    if($('live').hidden)return;
    text('saved',savedLabel(job));
    const eta=duration(live?.eta_s);
    text('eta',running?(job.progress>76?'正在保存报告':live?.pausing?'保存进度后暂停':
      eta?(job.config.adaptive?'算到上限还需约 ':'预计还需 ')+eta:'正在估算剩余时间'):'');
    const count=live?.segments||0;
    const continuous=totalMode(job.config);
    let segmentText='已完成 '+fmt.format(count)+(live?.total_segments&&job.state!=='complete'?' / '+fmt.format(live.total_segments):'')+' 段';
    if(continuous)segmentText='总计 '+fmt.format(job.config.packets*perPacket(job.config))+' 个光子';
    if(job.config.adaptive&&count&&Number.isInteger(live.decision?.streak)){
      const {streak,remaining,regional:r}=live.decision;
      if(r?.schema==='regional-v1'){
        segmentText+=' · 峰谷联合确认 '+r.streak+' / '+r.required;
        if(r.next)segmentText+=' · 第 '+fmt.format(r.next)+' 段复查';
        if(r.reason)segmentText+=' · '+r.reason;
      }else{
        segmentText+=' · 连续达标 '+streak+' / 2 次';
        if(Number.isInteger(remaining)&&remaining>0)segmentText+=' · 尚有 '+remaining+' 项未达标';
      }
    }
    text('savedInfo',segmentText+(running&&job.progress<=76?
      (live?.pausing?' · 请等到显示已暂停再关机':continuous?' · GPU 连续计算':' · 每段完成后刷新读数'):''));
    const sample=live?.trend?.at(-1);
    visible('liveStats',!!sample);
    visible('liveGraph',!!sample);
    const engine=job.config.engine;
    text('liveUnits',sample?(engine==='cpu'?'CPU':'GPU')+' 剂量单位为微戈瑞 / 百万光子。'+
        (engine==='pair'?'相对标准误取两端最大值。':'误差列为相对标准误。')+
        (job.config.adaptive?'连续达标次数按实际设置判断。各项目标相同时，虚线标出该目标。':''):'');
    if(!sample)return;
    text('liveCore',liveNumber(sample.core));text('liveMid',liveNumber(sample.mid));
    text('liveRatio',liveNumber(sample.ratio,4));
    text('liveRegion',livePercent(sample.region_rse));text('liveWorst',livePercent(sample.worst_rse));
    drawLive();
  }
  bind('liveMetric','change',drawLive);
  window.addEventListener('resize',drawLive);
  if('ResizeObserver' in window)new ResizeObserver(drawLive).observe($('liveCanvas'));
  return {showLive, savedLabel};
};
