// Pointwise bootstrap spread. A missing or unstable ratio is never zero error.
function pvdrRelativeHalfWidth(a, segments) {
  const ci = a?.intervals, ratio = a?.pvdr;
  if (!Number.isInteger(segments) || segments<2 || a?.status!=="ok" || a.uncertainty ||
      !Number.isFinite(ratio) || ratio<=0 || !Number.isFinite(a.valley) || a.valley<=0 ||
      ci?.zero_valleys!==0 || !Number.isFinite(ci.valley?.[0]) || ci.valley[0]<=0 ||
      !Array.isArray(ci.pvdr) || ci.pvdr.length!==2) return null;
  const [lo,hi] = ci.pvdr;
  if (!Number.isFinite(lo) || !Number.isFinite(hi) || lo<=0 || hi<lo) return null;
  const width = Math.max(Math.abs(ratio-lo), Math.abs(hi-ratio))/ratio*100;
  return Number.isFinite(width) ? width : null;
}

function displayLattice(payload) {
  "use strict";
  const $ = name => document.getElementById(name);
  const {result: data, csv} = payload;
  if (data?.schema!=="lattice-analysis-1" || typeof csv!=="string") {
    throw Error("报告数据格式与当前版本不匹配。");
  }
  const arms = data.arms, main = arms[0], paired = arms.length === 2;
  const colors = {gpu:"#00746b", cpu:"#ac5909"};
  const engine = arm => arm === "gpu" ? "GPU" : "Geant4";
  const route = {
    hybrid:"综合加速", grouped:"综合加速 · 优化调度", standard:"标准追踪",
    walk:"同材料加速", woodcock:"Woodcock", geant4:"Geant4"
  };
  const reason = {
    outside:"超出计分范围", coarse:"网格不足以分辨球间谷", no_sample:"球间无独立样本",
    touching:"球面相接或重叠", zero_valley:"最低剂量为零", zero_resample:"部分抽样的谷值为零",
    no_blocks:"未保留逐批体素", adaptive:"自适应停止未估计区间", too_few_seeds:"独立种子段不足",
    missing_voxels:"逐批数据未覆盖整条连线",
    not_requested:"本次只读最终剂量", memory_limit:"该连线超过 64 MiB 重抽样矩阵预算，仅列出原始剂量"
  };
  const fmt = (x, n=2) => Number.isFinite(x) ? x.toFixed(n) : "—";
  const dose = x => fmt(x, 5);
  const percent = f => Number.isFinite(f) ? fmt(f*100, 1)+"%" : "—";
  const diff = v => Number.isFinite(v) ? (v>0 ? "+" : "")+fmt(v)+"%" : "—";
  const band = (a, n=2) => a ? fmt(a[0], n)+" – "+fmt(a[1], n) : "—";
  const target = id => id === 0 && owners.length===1 ? "默认靶区" : "靶区 "+id;
  const direction = d => d==="oblique" ? "斜向" : d+" 方向";
  const pairName = p => p.a+" – "+p.b;
  const el = (name, text, cls) => {
    const node = document.createElement(name);
    if (text != null) node.textContent = text;
    if (cls) node.className = cls;
    return node;
  };
  function svg(node, name, attrs, text) {
    const tag = document.createElementNS("http://www.w3.org/2000/svg", name);
    Object.entries(attrs).forEach(([key,value])=>tag.setAttribute(key, value));
    if (text != null) tag.textContent = text;
    node.appendChild(tag);
    return tag;
  }
  function makeTable(table, headings) {
    table.replaceChildren();
    const row = table.createTHead().insertRow();
    for (const t of headings) {
      const th = el("th",t); th.scope = "col"; row.append(th);
    }
    const body = table.createTBody();
    return (...values) => {
      const tr = body.insertRow();
      for (const v of values) {
        const td = tr.insertCell();
        if (v instanceof Node) td.append(v);
        else td.textContent = v;
      }
      return tr;
    };
  }
  function download(text, type, name) {
    const link = el("a"), url = URL.createObjectURL(new Blob([text], {type}));
    link.href = url; link.download = name;
    document.body.append(link); link.click(); link.remove();
    setTimeout(()=>URL.revokeObjectURL(url), 5000);
  }
  $("csv").onclick = ()=>download("\uFEFF"+csv, "text/csv;charset=utf-8", "pairs.csv");
  $("json").onclick = ()=>download(JSON.stringify(data,null,2)+"\n","application/json","lattice.json");
  const ramp = data.sources[main], bootstrap = data.resampling;
  const width = a=>pvdrRelativeHalfWidth(a, ramp.segments);
  const widthLabel = a=>{
    const pct = width(a);
    return pct==null ? "—" : pct>0 && pct<.005 ? "<0.01%" : fmt(pct)+"%";
  };
  $("widthSort").textContent = (paired?"GPU":"PVDR")+" 相对半宽从大到小";
  $("cpuWidthSort").hidden = $("cpuWidthSort").disabled = !paired;
  $("source").textContent = (main==="gpu" ? "GPU · " : "")+(route[ramp.flight] || "光子追踪")+
    (paired ? "　/　Geant4 配对参考" : "　/　单端分析");
  $("configuration").textContent = data.ball_count+" 颗球　·　"+data.pairs.length+" 个近邻球对　·　"+
    (paired?"每端 ":"")+ramp.photons.toLocaleString("en-US")+" 入射光子　·　"+
    data.spacing_mm.join(" × ")+" mm";
  const owners = [...new Set(data.cores.map(c=>c.owner))];
  for (const id of owners) $("target").add(new Option(target(id),String(id)));
  $("targetLabel").hidden = owners.length < 2;
  let owner, groups, pairs, current, limit;
  const subset = dir => pairs.filter(p=>p.direction===dir);
  function representative(group) {
    const rows = subset(group.direction);
    const centre = group.arms[main].pvdr?.median;
    const distance = p => p.arms[main].pvdr==null ? Infinity : Math.abs(p.arms[main].pvdr-centre);
    return rows.reduce((a,b)=>distance(b)<distance(a) ? b : a);
  }
  function drawProfile(node, p, w, h, compact) {
    if (!compact) node.replaceChildren();
    if (!p.samples) {
      if (!compact) node.append(el("p",reason[p.state] || "本球对无剂量曲线"));
      return;
    }
    const chart = svg(node,"svg",{viewBox:"0 0 "+w+" "+h,role:"img",
      "aria-label":pairName(p)+" 球对剂量，按球心距采样"});
    const left = compact?1:48, right = compact?w-1:w-14;
    const top = compact?3:18, bottom = compact?h-3:h-38;
    const x = s=>left+(right-left)*s/p.length_mm;
    const y = d=>bottom-(bottom-top)*d/limit;
    const line = (x1,y1,x2,y2,stroke,dash="")=>
      svg(chart,"line",{x1,y1,x2,y2,stroke,"stroke-dasharray":dash});
    const text = (px,py,value,anchor="middle")=>
      svg(chart,"text",{x:px,y:py,"text-anchor":anchor},value);
    if (!compact) {
      for (const [a,b] of [[0,p.radii_mm[0]],[p.length_mm-p.radii_mm[1],p.length_mm]]) {
        svg(chart,"rect",{x:x(Math.max(0,a)),width:x(Math.min(b,p.length_mm))-x(Math.max(0,a)),
          y:top,height:bottom-top,fill:"#edf3f6"});
      }
      for (let i=0;i<=4;i++) {
        const d = limit*i/4;
        line(left,y(d),right,y(d),"#d6e0e5");
        text(left-6,y(d)+4,d===0?"0":Number(d.toPrecision(3)),"end");
        text(x(p.length_mm*i/4),bottom+17,Number((p.length_mm*i/4).toFixed(2)));
      }
      line(x(p.length_mm*.5),top,x(p.length_mm*.5),bottom,"#9aadb7","4 4");
      text((left+right)/2,h-2,"距球 "+p.a+" 的距离（mm）");
    }
    for (const arm of arms) {
      const a = p.arms[arm], series = a.dose;
      const points = series.map((v,i)=>x(i*p.step_mm)+","+y(v)).join(" ");
      svg(chart,"polyline",{points,fill:"none",stroke:colors[arm],"stroke-width":compact?1.75:2.4,
        "stroke-linejoin":"round","stroke-dasharray":arm==="cpu"&&paired?(compact?"4 3":"7 4"):""});
      if (!compact && a.valley_index!=null) {
        const ci = a.intervals?.valley_histogram;
        if (ci && arm === main) {
          const bw = Math.min(14,(right-left)/p.samples*.8);
          ci.forEach((n,i)=>{
            const size=(bottom-top)*.26*n/bootstrap.draws;
            if (n) svg(chart,"rect",{x:x(i*p.step_mm)-bw/2,y:bottom-size,
              width:bw,height:size,fill:colors[arm],opacity:.19});
          });
        }
        svg(chart,"circle",{cx:x(a.valley_mm),cy:y(a.valley),r:arm===main?4.5:3.5,
          stroke:"white","stroke-width":1.2,fill:colors[arm]});
      }
    }
    if (compact) return;
    const cursor = line(left,top,left,bottom,"#637e8c","1 3");
    let at = p.arms[main].valley_index??Math.floor(p.samples*.5);
    function inspect(index) {
      at = Math.max(0,Math.min(p.samples-1,index));
      cursor.setAttribute("x1",x(at*p.step_mm)); cursor.setAttribute("x2",x(at*p.step_mm));
      $("readout").replaceChildren(el("span",fmt(at*p.step_mm)+" mm"));
      arms.forEach(k=>$("readout").append(el("b",engine(k)+"  "+dose(p.arms[k].dose[at]),k)));
    }
    chart.onpointermove = chart.onpointerdown = event=>{
      const bounds = chart.getBoundingClientRect();
      const px = w*(event.clientX-bounds.left)/bounds.width;
      inspect(Math.round((px-left)*(p.samples-1)/(right-left)));
    };
    node.onkeydown = event=>{
      if (["ArrowLeft","ArrowRight"].includes(event.key)) {
        event.preventDefault(); inspect(at+(event.key==="ArrowRight"?1:-1));
      }
    };
    inspect(at);
  }
  function directionCards() {
    const box = $("directions"); box.replaceChildren();
    groups.forEach(group=>{
      const row = group.arms[main], rep = representative(group);
      const button = el("button");
      button.setAttribute("aria-pressed",String(current.direction===group.direction));
      const header = el("div",null,"row");
      header.append(el("b",direction(group.direction)),el("span",group.count+" 球对"));
      const line = el("div",null,"row"), value = el("div");
      value.append(el("strong",fmt(row.pvdr?.median)),el("span",paired?"GPU 中位 PVDR":"中位 PVDR"));
      line.append(value); button.append(header,line);
      drawProfile(line,rep,146,50,true);
      if (paired) button.append(el("span","Geant4  "+fmt(group.arms.cpu.pvdr?.median),"reference"));
      button.onclick = ()=>choose(rep);
      button.title = "查看最接近该方向中位 PVDR 的球对";
      box.append(button);
    });
  }
  function detail() {
    const p = current, arm = p.arms[main];
    $("pairTitle").textContent = direction(p.direction)+"　球 "+p.a+" → 球 "+p.b;
    $("pairGeometry").textContent = "球心距 "+fmt(p.length_mm)+" mm　·　球半径 "+
      p.radii_mm.map(n=>Number(n.toFixed(3))).join(" / ")+" mm　·　"+
      (p.step_mm ? "采样间隔 "+fmt(p.step_mm)+" mm" : "超出范围");
    const set = subset(p.direction), i = set.indexOf(p);
    $("pairSelect").replaceChildren(...set.map((row,j)=>new Option("球 "+pairName(row),String(j))));
    $("pairSelect").value = String(i);
    $("pairSelect").onchange = e=>choose(set[Number(e.target.value)]);
    $("previous").disabled = i===0; $("next").disabled = i===set.length-1;
    $("previous").onclick = ()=>choose(set[i-1]); $("next").onclick = ()=>choose(set[i+1]);
    $("legend").replaceChildren(el("span","剂量（µGy / 10⁶ 入射光子）"));
    const legend = el("div",null,"legend");
    arms.forEach(k=>{
      const key = el("b",null,k); key.append(el("i",null,"linekey"),engine(k)); legend.append(key);
    });
    $("legend").append(legend);
    $("readout").replaceChildren(); $("curve").onkeydown = null;
    drawProfile($("curve"),p,Math.max(335,$("curve").clientWidth),$("curve").clientWidth<500?240:295,false);
    $("metrics").replaceChildren();
    const table = el("table"); $("metrics").append(table);
    const add = makeTable(table,["指标",...arms.map(engine)]);
    const metric = (label,format)=>add(label,...arms.map(k=>format(p.arms[k])));
    metric("连线 PVDR",a=>fmt(a.pvdr)).className = "emphasis";
    metric("95% 重抽样区间",a=>band(a.intervals?.pvdr));
    metric("95% 相对半宽",widthLabel);
    metric("双峰均值",a=>dose(a.peak_mean));
    metric("沿线谷值",a=>dose(a.valley));
    metric("几何中点",a=>dose(a.mid));
    metric("中点球均值",a=>dose(a.mid_sphere));
    metric("谷位偏移 / mm",a=>fmt(a.valley_offset_mm));
    metric("半高度谷宽 / mm",a=>fmt(a.dip_width_mm));
    metric("谷点重选率",a=>percent(a.intervals?.valley_repeat));
    const note = $("stability"); note.replaceChildren();
    if (p.difference) {
      const r = el("p");r.append(el("strong","配对 PVDR 相对差　"+diff(p.difference.pct)));
      if (p.difference.interval_pct) r.append("　95% 重抽样区间 "+band(p.difference.interval_pct)+" %");
      note.append(r);
    }
    if (arm.intervals) {
      const n = arm.intervals.valley_histogram[arm.valley_index];
      note.append(el("p","圆点标识最低采样点。淡色柱高表示 "+engine(main)+" 各点被选为最低点的相对频率。原谷点入选 "+
        n.toLocaleString("en-US")+" / "+bootstrap.draws.toLocaleString("en-US")+" 次。"));
    }
    arms.forEach(k=>{
      const a = p.arms[k];
      if (width(a)==null) note.append(el("p",engine(k)+"　"+
        (reason[a.uncertainty]||"缺少稳定的峰谷比区间")+"，无法估计相对半宽。"));
    });
    if (p.mid_state!=="full") note.append(el("p","中点球覆盖不完整，已省略中点球均值。"));
    if (ramp.segments<10 && arms.some(k=>width(p.arms[k])!=null)) {
      const warning = el("p");
      warning.append(el("strong","仅 "+ramp.segments+" 个独立种子段。区间只作探索，不能用于精度或设备验证。"));
      note.append(warning);
    }
  }
  function lineTable() {
    const view = $("all").checked ? [...pairs] : subset(current.direction);
    const by = $("sort").value;
    const val = p=>{
      const a = p.arms[main];
      if (by==="width" || by==="cpuWidth") {
        const pct = width(by==="width" ? a : p.arms.cpu);
        return pct==null ? Infinity : -pct;
      }
      if (by==="repeat") return a.intervals?.valley_repeat??Infinity;
      if (by==="offset") return a.valley_offset_mm==null?Infinity:-Math.abs(a.valley_offset_mm);
      if (by==="pvdr") return a.pvdr==null?Infinity:-a.pvdr;
      return p.a*1000+p.b;
    };
    view.sort((a,b)=>val(a)-val(b)||a.a-b.a||a.b-b.b);
    const heads = ["球对","方向",paired?"GPU PVDR":"PVDR","95% 相对半宽","谷值","中点球均值","偏移 / mm","重选率"];
    if (paired) heads.push("Geant4 PVDR","参考半宽","相对差");
    const add = makeTable($("pairs"),heads);
    if (by==="width" || by==="cpuWidth") {
      const th = $("pairs").tHead.rows[0].cells[by==="width"?3:9];
      th.setAttribute("aria-sort","descending");
      th.append(" ↓");
    }
    view.forEach(p=>{
      const a = p.arms[main], button = el("button",pairName(p));
      const values = [button,direction(p.direction),fmt(a.pvdr),widthLabel(a),dose(a.valley),dose(a.mid_sphere),
        fmt(a.valley_offset_mm),percent(a.intervals?.valley_repeat)];
      if (paired) values.push(fmt(p.arms.cpu.pvdr),widthLabel(p.arms.cpu),diff(p.difference?.pct));
      const tr = add(...values);
      tr.dataset.selected = String(p===current);
      tr.onclick = ()=>{
        choose(p);
        if ($("explorer").getBoundingClientRect().top < 0) $("explorer").scrollIntoView({block:"start"});
      };
    });
    $("tableNote").textContent = "点选球对查看剖面。相对半宽按 PVDR 95% 区间较长侧计算。"+
      (paired?"参考半宽对应 Geant4。":"")+"横线表示无法估计。"+
      (ramp.segments<10 && bootstrap.draws ? "仅 "+ramp.segments+" 个独立种子段，区间和半宽仅作探索。" : "");
  }
  function choose(p) {
    current = p; directionCards(); detail(); lineTable();
  }
  function summary() {
    const add = makeTable($("groups"),["方向","引擎","有效球对","中位 PVDR","95% 重抽样区间","中位谷值",
      "中点球中位剂量","重选率 < 50%"]);
    for (const g of groups) for (const k of arms) {
      const a = g.arms[k];
      add(direction(g.direction),engine(k),(a.pvdr?.count??0)+" / "+g.count,fmt(a.pvdr?.median),
        band(a.median_interval),dose(a.valley?.median),dose(a.mid_sphere?.median),
        a.assessed?a.below_half+" / "+a.assessed:"—");
    }
    $("ratios").replaceChildren();
    for (const r of data.direction_ratios.filter(r=>r.owner===owner)) {
      const scores = arms.filter(k=>r.arms[k]!=null).map(k=>engine(k)+"  "+fmt(r.arms[k])+" 倍");
      $("ratios").append(el("p","半径 "+r.radius_mm+" mm 中点球剂量中位数之比　"+r.ratio+"　"+scores.join("　")));
    }
    if (paired) for (const g of groups) if (g.difference) {
      const d = g.difference;
      $("ratios").append(el("p",direction(g.direction)+"中位 PVDR 相对差　"+diff(d.pct)+
        (d.interval_pct?"　95% 重抽样区间 "+band(d.interval_pct)+" %":"")));
    }
    const addV = makeTable($("volumes"),["范围","引擎","覆盖率","D10%","D90%","VDR"]);
    for (const k of arms) for (const v of data.volumes[k]) {
      if (v.role!=="target_union" && v.owner!==owner) continue;
      addV(v.role==="target_union"?"靶区并集":target(v.owner),engine(k),percent(v.coverage),dose(v.d10),
        dose(v.d90),fmt(v.vdr));
    }
    const addC = makeTable($("cores"),["引擎","完整核心","球间离散系数","最冷核心","最热核心"]);
    for (const r of data.cores.filter(c=>c.owner===owner)) {
      const cell = i=>i!=null?"球 "+i+" · "+dose(r.cores.find(c=>c.ball===i).mean):"—";
      addC(engine(r.arm),r.full+" / "+r.cores.length,diff(r.cv_pct).replace("+",""),
        cell(r.coolest),r.full>1 ? cell(r.hottest) : "—");
    }
  }
  function init() {
    owner = Number($("target").value);
    groups = data.directions.filter(d=>d.owner===owner);
    pairs = data.pairs.filter(p=>p.owner===owner);
    for (const name of ["explorer","summary","dataTable"]) $(name).hidden = !groups.length;
    $("empty").hidden = Boolean(groups.length);
    if (!groups.length) {
      $("empty").textContent = (data.ball_count === 1 ? "当前任务只有一颗晶格球。" :
        "该靶区没有同靶区近邻球对。")+"无法计算连线峰谷比。下方保留可用的核心和体积统计。";
    }
    $("directions").replaceChildren(); summary();
    if (!groups.length) { current = null; return; }
    let max = 0;
    for (const p of pairs) for (const a of arms) for (const n of p.arms[a].dose) max = Math.max(max,n);
    limit = max ? max*1.08 : 1;
    const ranked = [...groups].sort((a,b)=>(b.arms[main].pvdr?.median??-1)-(a.arms[main].pvdr?.median??-1));
    choose(representative(ranked[0]));
  }
  $("target").onchange = init;
  $("sort").onchange = $("all").onchange = ()=>{
    lineTable();
    $("pairs").parentElement.scrollTop = 0;
  };
  $("methods").textContent = ramp.segments+" 个独立种子段　·　"+ramp.blocks+" 个统计块　·　"+
    (bootstrap.draws ? bootstrap.draws+" 次重抽样　·　重抽样种子 "+bootstrap.seed : "没有可用的重抽样结果");
  if (ramp.segments<10) $("methods").append("。独立种子段很少，区间仅作探索。");
  if (bootstrap.varying_counts && bootstrap.draws) {
    $("methods").append("本任务段长不等，每轮按重抽样后的实际入射光子数重新归一。");
  }
  for (const arm of arms) {
    $("hashes").append(el("div",engine(arm)+"　校验清单 SHA-256　"+data.sources[arm].receipt_sha256));
  }
  document.querySelector("main").hidden = false;
  init();
  $("load").hidden = true;
  $("export").hidden = false;
  let timer;
  window.addEventListener("resize",()=>{
    clearTimeout(timer);timer=setTimeout(()=>{if(current)detail()},100);
  });
}
