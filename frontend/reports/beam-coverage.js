'use strict';
// Geometry of the frozen research source (PointSet.hh, CounterSource.hh).
// A weight is the fraction of selected spot/direction pairs whose ideal
// parallel circular beam contains a point. No photon histories or doses enter.
(()=>{
const rad=Math.PI/180;
const round=x=>Number(x.toFixed(3));
const pretty=p=>p>0&&p<1e-5?(p*100).toExponential(2)+'%':round(p*100)+'%';
const sum=rows=>rows.reduce((v,r)=>v+r.w,0);
const {axes,discrete,expand,direction}=BeamPaths;
// Only non-analytic sweeps use deterministic angular quadrature. Give each
// arc its specified mass, sampling uniformly in azimuth and sin(elevation).
function quadrature(arcs){
  const out=[],budget=Math.max(1,Math.floor(480/arcs.length));
  for(const {basis,start,span,lo,hi,w,low:u,high:v} of arcs){
    const m=lo===hi?1:Math.max(1,Math.min(budget,Math.round(Math.sqrt(budget*(v-u)/Math.abs(span*rad)))));
    const n=Math.max(1,Math.floor(budget/m));
    for(let j=0;j<m;j++)for(let i=0;i<n;i++){
      const az=start+span*(i+.5)/n;
      out.push({d:direction(basis,az,u+(v-u)*(j+.5)/m),az,w:w/(m*n)});
    }
  }
  return out;
}
function bands(spots,index){
  const intervals=spots.map(s=>[s.p[index]-s.r,s.p[index]+s.r]).sort((a,b)=>a[0]-b[0]);
  const merged=[];
  for(const row of intervals){
    const last=merged.at(-1);
    if(last&&last[1]>=row[0]-1e-9)last[1]=Math.max(last[1],row[1]);
    else merged.push(row);
  }
  const gaps=merged.slice(1).map((r,i)=>round(r[0]-merged[i][1]));
  return {merged,gaps};
}
// Solid angle of the two opposite cones through a ball, or angular measure
// in a uniform plane. The stable form avoids cancellation far from a spot.
function fraction(spot,x,y,z,perp){
  const r2=spot.r**2,d2=x*x+y*y+z*z;
  if(d2<=r2)return 1;
  if(perp<0){const t=r2/d2;return t/(1+Math.sqrt(1-t));}
  const h2=perp===0?x*x:perp===1?y*y:z*z;
  return h2>=r2?0:2/Math.PI*Math.asin(Math.sqrt((r2-h2)/(d2-h2)));
}
// A full sphere's coverage depends only on squared radius. Precompute the
// lateral terms once per spot, then stream the rows without allocating any
// per-pixel vectors. Rationalised 1-sqrt(1-r²/d²) needs a single division.
function sphere(out,X,Y,level,a,b,c,spots,total){
  const squares=new Float64Array(X.length);
  for(const s of spots){
    const r2=s.r*s.r,weight=s.w/total,k2=(level-s.p[c])**2;
    for(let i=0;i<X.length;i++)squares[i]=(X[i]-s.p[a])**2;
    for(let j=0,n=0;j<Y.length;j++){
      const v=k2+(Y[j]-s.p[b])**2;
      for(let i=0;i<squares.length;i++){
        const d2=squares[i]+v;
        out[n++]+=d2<=r2?weight:weight*r2/(d2+Math.sqrt(d2*(d2-r2)));
      }
    }
  }
}
function bound(values,x,after=false){
  let a=0,b=values.length;
  while(a<b){
    const m=(a+b)>>>1;
    if(values[m]<x||(after&&values[m]===x))a=m+1;
    else b=m;
  }
  return a;
}
// On one image row the squared perpendicular distance to the beam is
// a quadratic. Add the whole covered interval with a difference array.
// A second integer counter keeps empty pixels exactly zero.
function cylinders(out,X,Y,level,a,b,c,spots,dirs,total){
  const w=X.length,h=Y.length,stride=w+1;
  const diff=new Float64Array(stride*h),hits=new Int32Array(stride*h);
  for(const spot of spots){
    const x0=spot.p[a],y0=spot.p[b],k=level-spot.p[c],r2=spot.r**2;
    for(const {d,w:weight} of dirs){
      const u=d[a],v=d[b],z=d[c],f=v*v+z*z,mass=spot.w*weight/total;
      let first=0,end=h;
      if(Math.abs(z)>1e-10){
        const y=y0+v*k/z,r=spot.r*Math.sqrt(f)/Math.abs(z);
        first=bound(Y,y-r-1e-8);end=bound(Y,y+r+1e-8,true);
      }else if(Math.abs(k)>spot.r+1e-8)continue;
      for(let j=first;j<end;j++){
        const dy=Y[j]-y0;
        let l=0,t=w;
        if(f<1e-22){
          if(dy*dy+k*k>r2+1e-9)continue;
        }else{
          const rem=r2-(v*k-z*dy)**2/f;
          if(rem< -1e-9)continue;
          const x=x0+u*(v*dy+z*k)/f,r=Math.sqrt(Math.max(0,rem)/f);
          l=bound(X,x-r-1e-9);t=bound(X,x+r+1e-9,true);
          if(l>=t)continue;
        }
        const i=j*stride;
        diff[i+l]+=mass;diff[i+t]-=mass;
        hits[i+l]++;hits[i+t]--;
      }
    }
  }
  for(let j=0;j<h;j++){
    let value=0,count=0;
    for(let i=0;i<w;i++){
      count+=hits[j*stride+i];value+=diff[j*stride+i];
      if(!count)value=0;
      out[j*w+i]=Math.max(0,value);
    }
  }
}
// Full tilted rings are zero outside the slab |normal · displacement|<=r.
// Clip each scanline first instead of visiting every voxel for every ring.
function tilted(out,X,Y,level,a,b,c,spots,parts,total){
  const width=X.length;
  for(const spot of spots){
    const dz=level-spot.p[c],r=spot.r,r2=r*r,x0=spot.p[a];
    for(const arc of parts){
      const n=arc.basis.n,dx=n[a],factor=spot.w*arc.w/total;
      for(let j=0;j<Y.length;j++){
        const dy=Y[j]-spot.p[b],h0=n[b]*dy+n[c]*dz,v=dy*dy+dz*dz;
        let lo=0,hi=width;
        if(Math.abs(dx)>1e-12){
          const mid=x0-h0/dx,reach=r/Math.abs(dx);
          lo=bound(X,mid-reach-1e-8);hi=bound(X,mid+reach+1e-8,true);
        }else if(Math.abs(h0)>r+1e-8)continue;
        for(let i=lo;i<hi;i++){
          const x=X[i]-x0,d2=x*x+v,h=dx*x+h0,h2=h*h;
          if(d2>r2&&h2>=r2)continue;
          out[j*width+i]+=factor*(d2<=r2?1:2/Math.PI*Math.asin(Math.sqrt(Math.min(1,(r2-h2)/(d2-h2)))));
        }
      }
    }
  }
}
class BeamCoverage{
  constructor(cfg,review,ct){
    this.ct=ct;
    const b=cfg.plan?.beam||{mode:'preset'};
    this.all=cfg.points.map((p,i)=>{
      const data=review?.balls[i];
      return {p,r:(data?.beam_mm??10)/2,w:data?.fluence??1};
    });
    this.sweep=b.mode==='sweep';
    this.beam=b;
    this.arcs=b.arcs;
    this.directions=this.sweep?[]:discrete(b);
    this.select(-1,-1);
  }
  select(index,angle){
    this.cache=null;
    this.filtered=index>=0||angle>=0;
    this.spots=index<0?this.all:[this.all[index]];
    let plane=null;
    this.kind='discrete';
    this.parts=[];
    if(this.sweep){
      const arcs=expand(this.beam).filter(r=>angle<0||r.i===angle);
      plane=arcs.every(r=>r.plane===arcs[0].plane&&r.lo===0&&r.hi===0&&!r.tilt[0])?arcs[0].plane:null;
      if(arcs.every(r=>Math.abs(r.span)===360&&r.lo===-90&&r.hi===90)){
        this.kind='sphere';this.title='全立体角 · 解析';
      }else if(plane&&arcs.every(r=>Math.abs(r.span)===360)){
        this.kind='plane';this.title=plane+' 全周 · 解析';
      }else if(arcs.every(r=>Math.abs(r.span)===360||r.lo===r.hi)){
        this.kind='arcs';this.parts=arcs;
        this.title=(plane?plane+' ':'')+arcs.length+' 个有效区间 · '+
          (arcs.some(r=>r.high!==r.low&&r.high-r.low<1e-7)?'窄带近似':'解析');
      }else{
        this.kind='preview';
        this.dirs=quadrature(arcs);
        this.title=(plane?plane+' ':'')+'连续弧 · '+this.dirs.length+' 向离散预览';
      }
      if(this.kind!=='preview')this.dirs=[];
    }else{
      this.dirs=angle<0?this.directions:[this.directions[angle]];
      plane=Object.keys(axes).find(name=>this.dirs.every(r=>Math.abs(r.d[axes[name][2]])<1e-12));
      if(this.dirs[0].az!=null)plane='XZ';
      this.title=(plane||'三维')+' · '+this.dirs.length+' 向';
    }
    this.perp=plane?axes[plane][2]:-1;
    this.planeName=plane;
    this.total=sum(this.spots)*(this.dirs.length?sum(this.dirs):this.parts.length?sum(this.parts):1);
    this.bands=plane?bands(this.spots,this.perp):null;
  }
  info(){
    const summary=[this.title,this.spots.length+' 球'];
    const radii=this.spots.map(s=>s.r);
    const mm=[...new Set([Math.min(...radii),Math.max(...radii)])].map(x=>round(x*2));
    summary.push('束径 '+mm.join('–')+' mm');
    if(this.bands){
      const {merged,gaps}=this.bands;
      summary.push('沿 '+'XYZ'[this.perp]+' 轴 '+merged.length+' 条带');
      if(gaps.length)summary.push('带间空隙 '+[...new Set([Math.min(...gaps),Math.max(...gaps)])].join('–')+' mm');
    }
    if(this.kind==='discrete'&&this.dirs.length===1){
      summary.push('传播 LPS ('+this.dirs[0].d.map(round).join(', ')+')');
    }
    return summary.join(' · ');
  }
  gapCells(cells){
    if(!this.bands)return [];
    const rows=this.bands.merged,targets=[];
    for(let i=1;i<rows.length;i++){
      const lo=rows[i-1][1],hi=rows[i][0],middle=(lo+hi)*.5;
      let nearest=null;
      for(const cell of cells)if(cell.mm>lo+1e-7&&cell.mm<hi-1e-7&&
          (!nearest||Math.abs(cell.mm-middle)<Math.abs(nearest.mm-middle)))nearest=cell;
      if(nearest)targets.push(nearest);
    }
    return targets;
  }
  probe(q,weightOnly=false){
    let value=0,hits=0;
    for(const spot of this.spots){
      const x=q[0]-spot.p[0],y=q[1]-spot.p[1],z=q[2]-spot.p[2];
      if(this.parts.length){
        for(const r of this.parts)value+=spot.w*r.w*BeamFraction.fraction(r,x,y,z,spot.r**2);
      }else if(!this.dirs.length)value+=spot.w*fraction(spot,x,y,z,this.perp);
      for(const {d,w} of this.dirs){
        const dist=(y*d[2]-z*d[1])**2+(z*d[0]-x*d[2])**2+(x*d[1]-y*d[0])**2;
        if(dist<=spot.r**2+1e-9){value+=spot.w*w;hits++;}
      }
    }
    const weight=value/this.total,paths=this.dirs.length*this.spots.length;
    if(weightOnly)return weight;
    const text=!value?(this.kind==='preview'?'预览未命中':this.filtered?'所选束未覆盖':'无直射覆盖'):
      (this.kind==='discrete'?hits+' / '+paths+' 束 · ':'')+
      (this.kind==='preview'?'预览权重 ':'权重 ')+pretty(weight);
    return {weight,hits,paths,text};
  }
  plane(c,level,scan){
    const saved=this.cache;
    if(saved?.c===c&&saved.level===level&&saved.scan===scan)return saved.values;
    const [a,b]=[[1,2],[0,2],[0,1]][c],g=this.ct;
    const line=d=>Float64Array.from(scan[d],k=>g.first_center_mm[d]-g.center_mm[d]+k*g.spacing_mm[d]);
    const X=line(a),Y=line(b),out=new Float32Array(X.length*Y.length);
    if(this.dirs.length)cylinders(out,X,Y,level,a,b,c,this.spots,this.dirs,this.total);
    else if(this.kind==='sphere')sphere(out,X,Y,level,a,b,c,this.spots,this.total);
    else if(this.parts.length&&this.parts.every(r=>!r.lo&&!r.hi&&Math.abs(r.span)===360))
      tilted(out,X,Y,level,a,b,c,this.spots,this.parts,this.total);
    else{
      const delta=[0,0,0];
      for(const s of this.spots){
        const mass=s.w/this.total;
        delta[c]=level-s.p[c];
        if(this.perp===c&&Math.abs(delta[c])>s.r)continue;
        for(let j=0,n=0;j<Y.length;j++){
          delta[b]=Y[j]-s.p[b];
          for(let i=0;i<X.length;i++){
            delta[a]=X[i]-s.p[a];
            if(this.parts.length){
              const x=delta[0],y=delta[1],z=delta[2],d2=x*x+y*y+z*z;
              let value=0;
              for(const r of this.parts)value+=r.w*BeamFraction.fraction(r,x,y,z,s.r*s.r,d2);
              out[n++]+=mass*value;
            }else out[n++]+=mass*fraction(s,delta[0],delta[1],delta[2],this.perp);
          }
        }
      }
    }
    this.cache={c,level,scan,values:out};
    return out;
  }
}
// Controls modify only the geometry layer. The MC field and its profile
// always include every source from the archived run.
function bindBeamCoverage(model,$,refresh,focus,gapCells,focusGap,preselect=-1){
  const spot=$('beamSpot'),angle=$('beamAngle'),play=$('beamPlay');
  const entries=model.sweep?model.arcs:model.directions;
  const direction=(r,i)=>{
    if(model.sweep){
      const tilt=model.beam.tilts?.[i]?.[0];
      return '弧 '+(i+1)+' · '+r[0]+' '+r[1]+'° → '+round(BeamPaths.wrap(r[1]+r[2]))+
        '° '+(r[2]>0?'正':'反')+round(Math.abs(r[2]))+'°'+(tilt?' · 倾 '+tilt+'°':'');
    }
    return (i+1)+' · '+(r.az==null?'('+r.d.map(round).join(', ')+')':round(r.az)+'°');
  };
  spot.replaceChildren(new Option('全部球心','-1'),...model.all.map((_,i)=>new Option('球 '+(i+1),i)));
  angle.replaceChildren(new Option(model.sweep?'全部连续弧':'全部方向','-1'),
    ...entries.map((r,i)=>new Option(direction(r,i),i)));
  const single=entries.length<2;
  angle.hidden=$('beamPrev').hidden=$('beamNext').hidden=single;
  play.hidden=model.sweep||single;
  let timer=null;
  let gaps=[],gapIndex=0;
  const describe=()=>{
    $('beamInfoLine').textContent=(model.candidate?'候选几何 · 未重算剂量　':'')+model.info();
    $('beamReset').disabled=spot.value==='-1'&&angle.value==='-1';
    gaps=model.bands?model.gapCells(gapCells(model.perp)):[];
    gapIndex=Math.floor(gaps.length/2);
    $('beamGap').hidden=!gaps.length;$('beamGap').textContent='查看间隙';
  };
  $('beamGap').onclick=()=>{
    stop();
    if(!gaps.length)return;
    focusGap(model.perp,gaps[gapIndex].k);
    if(gaps.length>1)$('beamGap').textContent='间隙 '+(gapIndex+1)+'/'+gaps.length+' · 下一个';
    gapIndex=(gapIndex+1)%gaps.length;
  };
  function stop(){clearInterval(timer);timer=null;play.textContent='回放';}
  function update(move=false){
    model.select(+spot.value,+angle.value);
    describe();
    if(move&&+spot.value>=0)focus(model.all[+spot.value].p);
    refresh();
  }
  function step(delta){
    const k=+angle.value;
    angle.value=k<0?(delta>0?0:entries.length-1):(k+delta+entries.length)%entries.length;
    update();
  }
  spot.onchange=()=>{stop();update(true)};
  angle.onchange=()=>{stop();update()};
  $('beamReset').onclick=()=>{stop();spot.value=angle.value='-1';update()};
  $('beamPrev').onclick=()=>{stop();step(-1)};
  $('beamNext').onclick=()=>{stop();step(1)};
  play.onclick=()=>{
    if(timer){stop();return;}
    if(+angle.value===entries.length-1)angle.value='-1';
    play.textContent='暂停';
    function tick(){step(1);if(+angle.value===entries.length-1)stop();}
    timer=setInterval(tick,320);tick();
  };
  if(preselect>=0&&preselect<model.all.length){
    spot.value=String(preselect);model.select(preselect,-1);
  }
  const hidden=()=>{if(document.hidden)stop();};
  document.addEventListener('visibilitychange',hidden);
  stop.dispose=()=>{stop();document.removeEventListener('visibilitychange',hidden);};
  describe();
  return stop;
}
window.BeamCoverage=BeamCoverage;
window.bindBeamCoverage=bindBeamCoverage;
})();
