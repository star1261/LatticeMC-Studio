'use strict';
(()=>{
const $=n=>document.getElementById('rt'+n);
const f=v=>Number.isFinite(v)?Number(v.toFixed(3)):'—';
const format=(v,unit)=>Number.isFinite(v)?f(v)+' '+unit:'—';
const pct=(v,dose)=>dose.peak>0?100*v/dose.peak:NaN;
const csvUnit=(dose,study)=>dose===study?'uGy_per_1e6':dose.unit==='Gy'?'Gy':'relative';
const cover=s=>s.original?100*s.covered/s.original:0;
const displayCover=s=>s.full?'100':Math.min(99.99,Math.floor(cover(s)*100)/100);
const points=(line,n,fn)=>{for(let i=0;i<n;i++)line.push(fn(i));return line;};
class Chart{
  constructor(session){
    this.session=session;
    this.line=false;this.id=0;
    this.cache=new Map();
    this.resize=new ResizeObserver(()=>this.draw());
    this.resize.observe($('Chart'));
    const names=session.view.regions.map((r,i)=>new Option(r.name,i));
    $('Region').replaceChildren(...names);
    session.on('DvhTab','click',()=>this.tab(false));
    session.on('LineTab','click',()=>this.tab(true));
    session.on('Region','change',()=>this.refresh());
    session.on('Direction','change',()=>this.refresh());
    session.on('Export','click',()=>this.save());
    this.tab(false);
  }
  close(){this.id++;this.resize.disconnect();this.cache.clear();}
  tab(line){
    this.line=line;
    $('DvhTab').setAttribute('aria-pressed',!line);
    $('LineTab').setAttribute('aria-pressed',line);
    $('Region').hidden=line;$('Direction').hidden=!line;
    this.refresh();
  }
  reset(){
    this.id++;this.plot=null;this.key='';
    $('Key').hidden=true;
    $('Metrics').textContent='';$('Coverage').textContent='';
    $('Export').disabled=true;
    this.draw();
  }
  async refresh(){
    this.reset();
    const s=this.session,dose=s.dose;
    if(!dose)return;
    if(this.line){this.profile();return;}
    const roi=Number($('Region').value);
    const key=[s.ref.bundle,s.ref.plan,s.ref.dose,roi].join('/');
    const id=this.id;
    $('Coverage').textContent='正在按原始结构统计…';
    try{
      const a=this.cache.get(key)||(await s.api('dvh',{...s.ref,roi})).stats;
      if(this.id!==id||s.closed)return;
      this.cache.set(key,a);
      let b;
      if(s.study){
        const tag=[s.studyRef.digest,s.studyRef.arm,roi].join('/');
        b=this.cache.get(tag)||(await s.api('study-dvh',{...s.studyRef,roi})).stats;
        if(this.id!==id||s.closed)return;
        this.cache.set(tag,b);
      }
      const stats=s.comparing?b:a;
      const coverage=cover(stats);
      $('Coverage').textContent=(stats.full?'完整覆盖':'仅已覆盖部分')+' · '+f(stats.sampled_ml)+' / '+f(stats.volume_ml)+' mL · '+
        (b?'医院 '+displayCover(a)+'% · 模拟 '+displayCover(b):displayCover(a))+'%';
      if(!stats.dvh){$('Metrics').textContent='所选区域未被剂量网格覆盖。';return;}
      const rows=stats.dvh.map((v,i)=>[stats.peak*i/(stats.dvh.length-1),v]);
      const u=csvUnit(dose,s.study);
      this.plot={rows,x:dose.unit,y:'%',maxY:100,header:['Dose_'+u,'Covered_volume_pct','Coverage_pct','Sampled_mL','Original_mL'],
        extra:[coverage,stats.sampled_ml,stats.volume_ml]};
      if(b&&a.full&&b.full&&a.peak>0&&b.peak>0){
        const series=a.dvh.map((v,i)=>[100*i/(a.dvh.length-1),v,b.dvh[i]]);
        this.plot={rows:series,x:'% max',y:'%',maxY:100,both:true,
          header:['Dose_pct_of_own_max','RTDOSE_volume_pct','Simulation_volume_pct']};
      }else if(b){
        $('Coverage').textContent+=' · 当前仅显示'+(s.comparing?'模拟':'医院')+'曲线';
      }
      $('Key').hidden=!this.plot.both;
      this.metrics({'均值':stats.mean,'最低':stats.min,'最高':stats.max,...(stats.dxx||{})},dose.unit);
      this.draw();
    }catch(e){if(id===this.id&&!s.closed)$('Coverage').textContent=e.message;}
  }
  metrics(obj,unit){
    $('Metrics').replaceChildren(...Object.entries(obj).map(([name,value])=>{
      const cell=document.createElement('div'),v=document.createElement('b');
      v.textContent=format(value,unit);cell.append(name,v);return cell;
    }));
    $('Export').disabled=false;
  }
  profile(){
    const {dose,view,hospital,study}=this.session;
    if(!this.line||!dose)return;
    const axis=Number($('Direction').value),g=view.g;
    const p=view.cross.map((v,j)=>v+g.center_mm[j]);
    const key=axis+'/'+p.join('/');
    if(this.key===key)return;
    this.key=key;
    const start=g.first_center_mm[axis],step=g.spacing_mm[axis],mark=p[axis];
    const rows=points([],g.shape[axis],i=>{
      p[axis]=start+i*step;
      return [p[axis],dose.sample(...p),...p];
    });
    const unit=dose.unit;
    this.plot={rows,x:'XYZ'[axis]+' mm',y:unit,maxY:dose.peak,mark,
      header:['LPS_axis_mm','Dose_'+csvUnit(dose,study),'X_mm','Y_mm','Z_mm']};
    const valid=rows.filter(r=>Number.isFinite(r[1])).map(r=>r[1]);
    $('Coverage').textContent='患者 LPS · '+(rows.length-valid.length?'断线处未覆盖':'全线覆盖');
    if(study&&hospital.peak>0){
      const both=rows.map(([u,_,x,y,z])=>{
        const a=hospital.sample(x,y,z),b=study.sample(x,y,z);
        return [u,pct(a,hospital),pct(b,study),x,y,z,a,b];
      });
      this.plot={rows:both,x:'XYZ'[axis]+' mm',y:'%',maxY:100,mark,both:true,
        header:['LPS_axis_mm','RTDOSE_pct','Simulation_pct','X_mm','Y_mm','Z_mm',
                'RTDOSE_'+(hospital.unit==='Gy'?'Gy':'relative'),'Simulation_uGy_per_1e6']};
      $('Coverage').textContent='患者 LPS · 断线处未覆盖';
    }else if(study){
      $('Coverage').textContent+=' · 医院剂量峰值为零，仅显示'+(dose===study?'模拟':'医院')+'曲线';
    }
    $('Key').hidden=!this.plot.both;
    this.metrics({'最低':valid.length?Math.min(...valid):NaN,'最高':valid.length?Math.max(...valid):NaN},unit);
    this.draw();
  }
  draw(){
    const el=$('Chart'),w=el.clientWidth,h=el.clientHeight;
    if(!w||!h)return;
    const ratio=Math.min(window.devicePixelRatio||1,2);
    el.width=w*ratio;el.height=h*ratio;
    const c=el.getContext('2d');c.scale(ratio,ratio);
    if(!this.plot)return;
    const {rows,x,y,maxY,mark}=this.plot;
    const left=44,top=16,width=w-left-13,height=h-top-24,first=rows[0][0],last=rows.at(-1)[0];
    const X=u=>left+width*(u-first)/(last-first||1),Y=v=>top+height*(1-v/(maxY||1));
    c.lineWidth=1;c.font='11px Consolas, sans-serif';c.textAlign='right';c.textBaseline='middle';
    for(let i=0;i<=4;i++){
      const v=maxY*i/4,z=top+height*(1-i/4);
      c.fillStyle='#a5bccb';c.fillText(Number(v.toPrecision(3)),left-6,z);
      c.fillStyle='#273e4c';c.fillRect(left,z,width,1);
    }
    c.fillStyle='#bbcedb';c.textAlign='left';c.fillText(y,5,9);
    c.fillText(f(first),left,h-10);c.textAlign='right';c.fillText(f(last),w-9,h-10);
    c.textAlign='center';c.fillText(x,left+width/2,h-10);
    for(const k of this.plot.both?[1,2]:[1]){
      c.beginPath();c.lineWidth=1.7;c.strokeStyle=k===2||(!this.plot.both&&this.session.comparing)?'#ffb55b':'#53e0cb';
      let seen=false;
      for(const row of rows){
        const u=row[0],v=row[k];
        if(!Number.isFinite(v)){seen=false;continue;}
        if(seen)c.lineTo(X(u),Y(v));else c.moveTo(X(u),Y(v));
        seen=true;
      }
      c.stroke();
    }
    if(Number.isFinite(mark)){c.fillStyle='#ffc066';c.fillRect(X(mark),top,1.2,height);}
  }
  save(){
    if(!this.plot)return;
    const {header,rows,extra=[]}=this.plot;
    const csv=[header.join(','),...rows.map(r=>r.concat(extra).map(v=>Number.isFinite(v)?v:'').join(','))].join('\r\n');
    const a=document.createElement('a');
    a.href=URL.createObjectURL(new Blob([csv],{type:'text/csv;charset=utf-8'}));
    a.download='RTDOSE-'+(this.line?'profile':'DVH')+'.csv';a.click();
    setTimeout(()=>URL.revokeObjectURL(a.href),1000);
  }
}
window.HospitalChart=Chart;
})();
