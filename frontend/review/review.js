'use strict';
(()=>{
  const $=id=>document.getElementById(id), axes=ReviewView.axes, fmt=ReviewStats.fmt;
  const ids=['x','y','z'];
  let studies=[],options=[],model=null,picks=[],point=[],axis='xy',active='xy',zoom=1;
  let epoch=0,seq=0,measureId=0,loading=false,result=null,shape=null,customs=[];
  let frames=[],widgets=[],delay,requested=false;
  const savedRegions=new Map();
  const validId=/^\d{8}-\d{6}-[0-9a-f]{8}$/;
  const bookmark=/^(\d{8}-\d{6}-[0-9a-f]{8})(?:\/(gpu|cpu))?$/;
  function message(msg=''){
    $('error').hidden=!msg;$('error').textContent=msg;
  }
  function option(value,text){
    const item=document.createElement('option');
    item.value=value;item.textContent=text;return item;
  }
  async function api(op,args={}){
    const response=await fetch('api/review',{method:'POST',headers:{'Content-Type':'application/json','X-Lattice':'1'},
      body:JSON.stringify({op,...args})});
    if(!response.ok){
      const info=await response.json().catch(()=>({}));
      throw Error(info.error||'读取结果失败，请刷新记录。');
    }
    if(op==='plane')return ReviewView.unpack(response.body,args.picks.length);
    return response.json();
  }
  function name(study,arm){
    const grid=study.grid==='native'?'原生':study.grid.join('×')+' mm';
    return [study.name+(study.revision?' v'+study.revision:''),study.balls+' 球',
      arm==='cpu'?'CPU（Geant4）':'GPU',grid,'种子 '+study.seed,'#'+study.id.slice(-8)].join(' · ');
  }
  const selected=id=>$(id).value===''?null:options[Number($(id).value)]||null;
  function populateA(primary,peer){
    options=studies.filter(s=>s.case===$('case').value)
       .flatMap(s=>s.arms.map(arm=>({id:s.id,arm,label:name(s,arm),study:s})));
    $('a').replaceChildren(option('',options.length?'选择参考结果':'请先选择病例'),
      ...options.map((s,i)=>option(i,s.label)));
    $('a').disabled=!options.length;
    const index=options.findIndex(q=>q.id===primary?.id&&(!primary.arm||q.arm===primary.arm));
    $('a').value=index<0?'':String(index);
    populateB(peer);
  }
  function populateB(peer){
    const a=selected('a');
    $('b').replaceChildren(option('',a?'仅显示 A · 三视图':'请先选择 A'));
    if(a)for(const [i,q] of options.entries()){
      if(q===a)continue;
      $('b').append(option(i,q.label));
      if(q.id===peer?.id&&q.arm===peer.arm)$('b').value=String(i);
    }
    $('b').disabled=!a||options.length<2;
    $('swap').disabled=!selected('b');
    $('a').title=a?.label||'';
    $('b').title=selected('b')?.label||'';
  }
  // A catalogue is not a selection. Never convert an empty select value to
  // index zero, even when a case happens to have exactly one archived result.
  function showCatalog(note=''){
    ++epoch;++seq;++measureId;clearTimeout(delay);requested=false;
    model=null;picks=[];frames=[];widgets=[];result=null;
    $('workspace').hidden=true;$('swap').disabled=true;
    $('frames').replaceChildren();$('frames').classList.remove('loading');
    $('catalog').hidden=!studies.length;
    const rows=document.createDocumentFragment();
    for(const st of studies){
      if($('case').value&&$('case').value!==st.case)continue;
      for(const arm of st.arms){
        const row=document.createElement('button'),label=document.createElement('strong');
        row.type='button';row.dataset.id=st.id;row.dataset.arm=arm;row.title=st.id;
        label.textContent=st.case.toUpperCase();
        const info=document.createElement('span');info.textContent=name(st,arm);
        row.append(label,info);rows.append(row);
      }
    }
    $('catalogRows').replaceChildren(rows);
    $('status').textContent=note||(studies.length?'选择结果后加载剂量，可添加同病例对照。':'暂无可用记录。');
  }
  async function refresh(anchor){
    const previous=anchor===undefined?selected('a'):null;
    const peer=previous?selected('b'):null;
    const target=anchor&&bookmark.exec(anchor);
    const requestedId=target?target[1]:previous?.id;
    const requestedArm=target?target[2]:previous?.arm;
    const caseId=anchor===undefined?$('case').value:'';
    ++seq;++measureId;clearTimeout(delay);requested=false;
    const version=++epoch;
    message();$('status').textContent='正在读取已完成的独立网格任务…';
    $('workspace').hidden=$('catalog').hidden=true;
    for(const id of ['refresh','case','a','b','swap'])$(id).disabled=true;
    try{
      const response=await api('list');
      if(version!==epoch)return;
      studies=response.studies.filter(s=>validId.test(s.id)&&s.arms.length);
      $('empty').hidden=Boolean(studies.length);
      const primary=studies.find(s=>s.id===requestedId&&(!previous||s.case===previous.study.case)&&
        (!requestedArm||s.arms.includes(requestedArm)));
      const cases=[...new Set(studies.map(q=>q.case))];
      $('case').replaceChildren(option('','全部病例'),...cases.map(key=>option(key,key)));
      $('case').disabled=!studies.length;
      $('case').value=primary?.case||(cases.includes(caseId)?caseId:'');
      populateA(primary?{id:primary.id,arm:requestedArm}:null,peer);
      $('refresh').disabled=false;
      if(!primary){
        showCatalog(anchor||requestedId?'指定的参考结果已失效，请重新选择。':'');
        return;
      }
      if(peer&&!selected('b')){
        populateA();
        showCatalog('原对照结果已失效，请重新选择。');
        return;
      }
      await open(Boolean(previous));
    }catch(e){
      if(version!==epoch)return;
      $('refresh').disabled=false;
      $('status').textContent='未能刷新结果目录，请重试。';message(e.message);
    }
  }

  function setFocus(){
    $('focus').replaceChildren(option('','定位晶格球…'));
    model.studies.forEach((s,i)=>s.balls.forEach((b,j)=>{
      $('focus').append(option(i+'/'+j, (i?'B':'A')+' · '+b.index+' 号球 · '+b.center_mm.map(x=>fmt(x,1)).join(', ')));
    }));
  }
  async function open(preserve=false){
    const a=selected('a'),b=selected('b'),caseId=$('case').value;
    message();
    if(!a||a.study.case!==caseId||(b&&(a===b||b.study.case!==caseId))){showCatalog();return;}
    preserve=Boolean(preserve&&model?.studies[0].case===caseId);
    const mine=++epoch,old=preserve?point.slice():null;
    const addingPeer=Boolean(b&&model?.studies.length===1);
    const oldKey=model?$('roi').value:'';
    ++seq;++measureId;clearTimeout(delay);requested=false;
    $('status').textContent='正在核验任务凭据、剂量网格和分区统计…';
    $('workspace').hidden=$('catalog').hidden=true;
    $('swap').disabled=!b;$('b').title=b?.label||'';
    picks=[a,b].filter(Boolean).map(({id,arm})=>({id,arm}));
    model=null;frames=[];shape=null;customs=[];result=null;
    try{
      const data=await api('open',{picks});
      if(mine!==epoch)return;
      if(data.studies.length!==picks.length||data.studies.some((q,i)=>
        q.id!==picks[i].id||q.arm!==picks[i].arm||q.case!==caseId))
        throw Error('结果与选中的病例、编号或计算端不一致，请刷新记录。');
      model=data;
      const hash='#'+a.id+(a.study.arms[0]===a.arm?'':'/'+a.arm);
      if(location.hash!==hash)history.replaceState(history.state,'',hash);
      const pair=picks.length===2;
      const units=data.studies.map((s,i)=>(i?'B':'A')+' · '+s.grid.spacing_mm.join('×')+' mm · '+
        s.photons.toLocaleString('zh-CN')+' 光子');
      $('status').textContent=units.join('　')+'　'+(pair?
        (data.same_grid?'计分网格相同':'网格不同，按患者坐标对齐。中心或取样体积可能不同。'):'单方案三视图');
      const first=data.studies[0];
      point=old||first.balls[0]?.center_mm.slice()||first.grid.center_rel_mm.map((v,i)=>v+data.geometry.center_mm[i]);
      if(!old&&point.some((v,i)=>{
        const [lo,hi]=first.grid.bounds_rel_mm[i],p=v-data.geometry.center_mm[i];
        return p<lo||p>=hi;
      }))point=first.grid.center_rel_mm.map((v,i)=>v+data.geometry.center_mm[i]);
      $('workspace').hidden=false;
      $('diffLegend').hidden=!pair;
      $('source').value='0';
      const grid=$('stepGrid');
      grid.options[2].disabled=!pair;
      if(!preserve)grid.value='ct';
      if(!pair&&grid.value==='1')grid.value='0';
      $('roi').replaceChildren(...model.presets.map((r,i)=>option('p'+i,r.label)));
      if(model.presets.length>1)$('roi').value='p1';
      $('apply').disabled=false;
      if(!preserve){
        $('kind').value='sphere';
        $('shape').querySelectorAll('input').forEach(el=>{el.value=el.defaultValue;});
      }
      customs=(savedRegions.get(data.case_digest)||[]).map(d=>({...d}));
      customs.forEach((q,j)=>$('roi').append(option('c'+j,q.label)));
      if(old&&[...$('roi').options].some(q=>q.value===oldKey))$('roi').value=oldKey;
      setFocus();
      ReviewStats.summary(data);showRegion();
      if(!preserve){zoom=1;axis=pair?'xy':'mpr';active='xy';}
      if(!pair)axis='mpr';
      else if(addingPeer)axis='xy';
      mode(axis);
    }catch(e){if(mine===epoch){$('status').textContent='未能读取选中的结果。';message(e.message);}}
  }
  function opts(){
    const [ww,wc]=$('window').value.split(',').map(Number);
    const max=Math.max(1e-12,...model.studies.map(s=>s.max));
    return {ww,wc,opacity:+$('opacity').value/100,max,ceiling:max*+$('doseRange').value,diff:max*+$('diffRange').value,
      outline:$('outline').checked,spots:$('spots').checked,iso:$('iso').checked,active,shape};
  }
  function repaint(){
    if(!model)return;
    const options=opts();
    $('maxLabel').textContent=fmt(options.ceiling,4);
    $('negative').textContent='−'+fmt(options.diff,4);
    $('positive').textContent='+'+fmt(options.diff,4);
    $('isoNote').hidden=!options.iso;
    widgets.forEach((widget,i)=>{
      const frame=frames[axis==='mpr'?i:0];if(!frame||frame.meta.axis!==widget.axis)return;
      ReviewView.draw(widget,frame,axis==='mpr'?+$('source').value:i,model,options);
    });
  }

  function stack(){
    const k=axes[active][2],g=model.geometry,source=$('stepGrid').value;
    const grid=source==='ct'?g:model.studies[+source].grid;
    const [lo,hi]=grid.bounds_rel_mm[k],spacing=grid.spacing_mm[k],count=grid.shape[k];
    const normal=point[k]-g.center_mm[k];
    const index=normal<lo?-1:normal>=hi?count:Math.min(count-1,Math.floor((normal-lo)/spacing));
    return {k,count,index,at:j=>g.center_mm[k]+(lo+j*spacing+(j===count-1?hi:lo+(j+1)*spacing))/2};
  }
  function setAxis(next){
    active=next;
    const {k,count,index}=stack();
    $('slice').min=0;$('slice').max=count-1;
    $('slice').value=ReviewView.clamp(index,0,count-1);
    $('slice').setAttribute('aria-label',('XYZ'[k])+' 轴切层');
    const label=index>=0&&index<count?(index+1)+' / '+count:'所选网格外';
    $('pointNote').textContent='点击选点 · 滚轮切层 · 双击放大 · '+('XYZ'[k])+' 轴 '+label;
    for(const widget of widgets)widget.el.dataset.focus=String(widget.axis===active);
  }
  function step(n){
    if(!model)return;
    const {k,count,index,at}=stack();
    point[k]=at(ReviewView.clamp(n===0?+$('slice').value:index+n,0,count-1));
    $('focus').value='';setAxis(active);schedule(30);
  }
  function adjust(v){
    if(!model)return;
    zoom=ReviewView.clamp(v,1,12);schedule();
  }
  function panel(key){
    const el=document.createElement('div');el.className='frame';el.tabIndex=0;el.setAttribute('role','img');
    el.innerHTML='<canvas></canvas><span class="badge"><b></b><span></span></span><span class="orientation"></span><span class="dose"></span>';
    const item={el,axis:key,canvas:el.querySelector('canvas'),source:el.querySelector('b'),
      text:el.querySelector('.badge span'),label:el.querySelector('.orientation'),dose:el.querySelector('.dose')};
    el.addEventListener('wheel',e=>{
      if(!model)return;e.preventDefault();setAxis(key);
      if(e.ctrlKey)adjust(zoom*(e.deltaY<0?1.25:.8));else step(e.deltaY>0?1:-1);
    },{passive:false});
    el.addEventListener('click',e=>{
      if(!model||!item.coord)return;
      const r=item.canvas.getBoundingClientRect(),p=item.coord(e.clientX-r.left,e.clientY-r.top);
      if(!p)return;
      point=p;setAxis(key);$('focus').value='';schedule();
    });
    el.addEventListener('dblclick',()=>adjust(zoom>1?1:2));
    el.addEventListener('focus',()=>{if(model)setAxis(key);});
    el.addEventListener('keydown',e=>{
      if(e.key==='ArrowUp'||e.key==='ArrowDown'){e.preventDefault();setAxis(key);step(e.key==='ArrowUp'?1:-1);}
    });
    return item;
  }
  function mode(value){
    axis=value;
    const mpr=axis==='mpr';
    for(const el of $('orientation').querySelectorAll('button')){
      el.setAttribute('aria-pressed',String(el.dataset.axis===axis));
      el.disabled=picks.length===1&&el.dataset.axis!=='mpr';
    }
    $('source').hidden=!mpr||picks.length===1;
    widgets=(mpr?['xy','xz','yz']:[axis,axis,axis]).map(panel);
    $('frames').replaceChildren(...widgets.map(q=>q.el));
    frames=[];setAxis(mpr?active:axis);schedule();
  }
  function maskIndex(){
    const roi=$('roi').value;
    return !$('outline').checked?null:roi.startsWith('p')?model.presets[+roi.slice(1)].index:0;
  }
  function schedule(wait=0){
    if(!model)return;
    ++seq;
    $('reset').textContent=Math.round(zoom*100)+'%';
    $('minus').disabled=zoom===1;$('plus').disabled=zoom===12;
    $('frames').classList.add('loading');
    clearTimeout(delay);delay=setTimeout(()=>{requested=true;draw();},wait);
  }
  async function draw(){
    if(!model||loading||!requested)return;
    requested=false;loading=true;
    const token=seq;
    const params={picks,point_mm:point.slice(),view:$('view').value,zoom,roi:maskIndex()};
    try{
      const list=axis==='mpr'?['xy','xz','yz']:[axis];
      const loaded=[];
      for(const key of list){
        loaded.push(await api('plane',{...params,axis:key}));
        if(token!==seq)return;
      }
      frames=loaded;
      const f=frames[0].meta;
      $('position').textContent='LPS　'+f.point_mm.map(v=>v.toFixed(2)).join(' / ')+' mm　·　'+fmt(f.hu,1)+' HU';
      repaint();
    }catch(e){if(token===seq){message(e.message);frames=[];for(const w of widgets){w.canvas.width=1;w.dose.textContent='无法读取';w.coord=null;}}}
    finally{
      loading=false;if(token===seq)$('frames').classList.remove('loading');
      if(requested)draw();
    }
  }


  function loadForm(region){
    $('kind').value=region.kind;
    ids.forEach((id,i)=>{$(id).value=region.center_mm[i];});
    if(region.size_mm)ids.forEach((id,i)=>{$('d'+id).value=region.size_mm[i];});
    if(region.radius_mm!=null)$('radius').value=region.radius_mm;
    if(region.inner_mm!=null)$('inner').value=region.inner_mm;
    fields();
  }
  function fields(){
    $('innerBox').hidden=$('kind').value!=='shell';
    $('outerBox').hidden=$('kind').value==='box';
    $('sizeBox').hidden=$('kind').value!=='box';
  }
  function regionForm(){
    const kind=$('kind').value;
    const data={kind,center_mm:ids.map(id=>$(id).valueAsNumber)};
    if(kind==='box')data.size_mm=ids.map(id=>$('d'+id).valueAsNumber);
    else{
      data.radius_mm=$('radius').valueAsNumber;
      if(kind==='shell')data.inner_mm=$('inner').valueAsNumber;
    }
    return data;
  }
  function preview(){
    const q=regionForm();
    if(!q.center_mm.every(Number.isFinite))return null;
    if(q.kind==='box')return q.size_mm.every(x=>Number.isFinite(x)&&x>0)?q:null;
    if(!(q.radius_mm>0)||q.kind==='shell'&&!(q.inner_mm>0&&q.inner_mm<q.radius_mm))return null;
    return q;
  }
  function invalidate(){
    ++measureId;
    $('csv').disabled=$('json').disabled=true;
    result=null;shape=preview();$('apply').disabled=false;message();
    $('data').hidden=true;
    $('resultNote').textContent='区域已改变，请点击“重算区域”更新统计。';
    repaint();
  }
  function showRegion(){
    if(!model)return;
    ++measureId;message();$('apply').disabled=false;
    const key=$('roi').value,custom=key.startsWith('c')||key==='new';
    if(key!=='new')$('roi').querySelector('option[value="new"]')?.remove();
    $('shape').hidden=!custom;
    result=custom?customs[+key.slice(1)]:model.presets[+key.slice(1)];
    shape=result?.region||null;
    if(shape)loadForm(shape);
    if(result?.items)ReviewStats.current(result);
    else if(shape){invalidate();compute(false);}
    else invalidate();
    repaint();
  }
  function center(){
    ids.forEach((id,i)=>{$(id).value=Number(point[i].toFixed(6));});invalidate();
  }
  async function compute(locate=true){
    if(!model)return;
    const token=++measureId,region=preview();
    if(!region){
      $('resultNote').textContent='请填写中心和正数尺寸，球壳的内半径须小于外半径。';return;
    }
    $('apply').disabled=true;message();
    $('resultNote').textContent='正在核对计分范围和逐批数据…';
    try{
      const data=await api('region',{picks,region});
      if(token!==measureId)return;
      const existing=customs.findIndex(r=>JSON.stringify(r.region)===JSON.stringify(data.region));
      const j=existing===-1?customs.length:existing;
      data.label=['球形','球壳','长方体'][['sphere','shell','box'].indexOf(data.region.kind)]+' '+(j+1);
      customs[j]=data;
      savedRegions.set(model.case_digest,customs.map(q=>({region:q.region,label:q.label})));
      const key='c'+j;
      if(existing===-1)$('roi').append(option(key,data.label));
      $('roi').value=key;
      showRegion();
      if(locate&&region.center_mm.every((n,i)=>{
        const [lo,hi]=model.geometry.bounds_mm[i];return n>=lo&&n<hi;
      })){
        point=region.center_mm.slice();setAxis(active);$('focus').value='';
      }
      schedule();
    }catch(e){
      if(token===measureId){message(e.message);$('resultNote').textContent='本次区域重算未完成。';}
    }finally{if(token===measureId)$('apply').disabled=false;}
  }
  $('refresh').onclick=()=>refresh();
  function clearBookmark(){
    if(location.hash)history.replaceState(history.state,'',location.pathname+location.search);
  }
  $('case').onchange=()=>{clearBookmark();message();populateA();showCatalog();};
  $('catalogRows').onclick=e=>{
    const row=e.target.closest('button[data-id]');
    if(!row||$('catalog').hidden)return;
    const ref=studies.find(s=>s.id===row.dataset.id&&s.arms.includes(row.dataset.arm));
    if(!ref)return;
    $('case').value=ref.case;
    populateA({id:ref.id,arm:row.dataset.arm});
    open();
  };
  $('a').onchange=()=>{
    if(!selected('a'))clearBookmark();
    populateB(selected('b'));open(true);
  };
  $('b').onchange=()=>open(true);
  $('swap').onclick=()=>{
    const a=selected('a'),b=selected('b');
    if(!a||!b)return;
    populateA(b,a);open(true);
  };
  $('orientation').onclick=e=>{if(e.target.dataset.axis&&model)mode(e.target.dataset.axis);};
  $('stepGrid').onchange=()=>{if(model)setAxis(active);};
  $('back').onclick=()=>step(-1);$('forward').onclick=()=>step(1);$('slice').oninput=()=>step(0);
  $('minus').onclick=()=>adjust(zoom/1.5);$('plus').onclick=()=>adjust(zoom*1.5);$('reset').onclick=()=>adjust(1);
  $('focus').onchange=()=>{
    if(!$('focus').value||!model)return;
    const [i,j]=$('focus').value.split('/').map(Number);
    point=model.studies[i].balls[j].center_mm.slice();setAxis(active);schedule();
  };
  for(const id of ['opacity','window','doseRange','diffRange','iso','spots','source'])$(id).oninput=repaint;
  $('view').onchange=()=>schedule();
  $('outline').onchange=()=>schedule();
  $('roi').onchange=()=>{showRegion();schedule();};
  $('add').onclick=()=>{
    if(!preview())$('shape').querySelectorAll('input').forEach(el=>{el.value=el.defaultValue;});
    $('shape').hidden=false;fields();center();$('resultNote').textContent='按需调整区域尺寸，点击“重算区域”计算。';
    if(!$('roi').querySelector('option[value="new"]'))$('roi').append(option('new','新增区域…'));
    $('roi').value='new';schedule();$('kind').focus();
  };
  $('fromPoint').onclick=center;
  $('kind').onchange=()=>{fields();invalidate();};
  for(const el of $('shape').querySelectorAll('input'))el.oninput=invalidate;
  $('apply').onclick=()=>compute();
  for(const kind of ['csv','json'])$(kind).onclick=()=>{if(result&&model)ReviewStats.download(model,result,kind);};
  window.addEventListener('resize',()=>{if(model)requestAnimationFrame(repaint);});
  window.addEventListener('hashchange',()=>refresh(location.hash.slice(1)));
  refresh(location.hash.slice(1));
})();
