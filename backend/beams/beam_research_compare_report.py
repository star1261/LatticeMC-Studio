"""Standalone HTML and native-sample dose images for the synthetic study."""
from base64 import b64encode
from html import escape
from io import BytesIO

import numpy as np
from PIL import Image

from settings import check

COLORS=("#041222","#19447c","#197fb6","#11afbd","#48c9a5","#badd80","#ffda66","#fd8b3d","#e73d2e")
RGB=np.array([list(bytes.fromhex(c[1:])) for c in COLORS])
PLANES=("轴位 XY","冠状位 XZ","矢状位 YZ")
LABELS=("A","B","C")


def colorize(plane,limit):
    """Same linear dose mapping for every seed and plane. No image filtering."""
    check(limit>0 and np.isfinite(plane).all() and plane.min()>=0 and plane.max()<=limit,
          "剂量切片超出统一色标。")
    steps=np.linspace(0,limit,len(RGB))
    pixels=np.stack([np.interp(plane,steps,channel) for channel in RGB.T],axis=-1)
    return np.rint(pixels).astype("u1")


def _image(plane,limit):
    buf=BytesIO()
    Image.fromarray(colorize(plane,limit)).save(buf,format="PNG")
    return b64encode(buf.getvalue()).decode("ascii")


def _fmt(x,d=5):
    return "—" if x is None else f"{x:.{d}f}"


def _span(stats,places):
    if stats["count"]<2:return "单次" if stats["count"] else "—"
    return _fmt(stats["low"],places)+" – "+_fmt(stats["high"],places)


def _name(i,arm):
    return f'<b class="tag t{i}">{LABELS[i]}</b>{escape(arm["name"])}'


def _gallery(data,frames):
    arms,limit=data["arms"],data["color_max"]
    choices=["合并剂量"]+["种子 "+str(n) for n in data["seeds"]]
    check(len(frames)==len(choices),"重复数与切片组不一致。")
    parts=['<section class="gallery"><div class="top"><h2>实算剂量分布</h2><div class="tools">']
    for i,title in enumerate(PLANES):
        parts.append(f'<button type="button" data-axis="{i}" aria-pressed="{str(i==0).lower()}">{title}</button>')
    parts.append('<select aria-label="剂量图种子" id="seed">'+''.join(
        f'<option value="{j}">{t}</option>' for j,t in enumerate(choices))+'</select></div></div>')
    for j,layers in enumerate(frames):
        for k,p in enumerate(data["planes"]):
            hidden="" if j==k==0 else " hidden"
            letter="XYZ"[p["axis"]]
            parts.append(f'<div class="board" data-view="{j}-{k}"{hidden}><p class="meta">'
                         f'{letter} = {p["relative_mm"]:+.2f} mm　·　第 {p["index"]+1} / {p["count"]} 层'
                         f'　·　相对 CT 中心　·　{choices[j]}</p><div class="plots">')
            for i,(arm,stack) in enumerate(zip(arms,layers,strict=True)):
                plane=stack[k]
                h,w=plane.shape
                raw=b64encode(plane.astype("<f8" if j==0 else "<f4",copy=False).tobytes()).decode("ascii")
                detail=arm["pooled"] if j==0 else arm["runs"][j-1]
                metric=detail["metrics"]
                aspect=p["width_mm"]/p["height_mm"]
                parts.append(f'<article><h3>{_name(i,arm)}</h3><div tabindex="0" class="map" '
                             f'aria-label="{PLANES[k]}，方向键移动取样点" style="aspect-ratio:{aspect}" '
                             f'data-w="{w}" data-h="{h}" data-size="{8 if j==0 else 4}" data-raw="{raw}">'
                             f'<img alt="{escape(arm["name"])} {PLANES[k]} 原生剂量" src="data:image/png;base64,{_image(plane,limit)}">'
                             f'<span class="scale" style="width:{5000/p["width_mm"]:.3f}%">50 mm</span></div>'
                             f'<div class="readout">核心 {_fmt(metric["core"],4)}　中点 {_fmt(metric["midpoint"],4)}</div>'
                             '<output>移入图内，联动读数</output></article>')
            parts.append('</div></div>')
    parts.append('<div class="legend"><div><div class="gradient" style="background:linear-gradient(90deg,'+
                 ','.join(COLORS)+')"></div><div class="ticks">'+''.join(
                     '<span>'+_fmt(limit*v/4,4)+'</span>' for v in range(5))+
                 '</div></div><b>µGy / 10⁶ 入射光子</b></div>'
                 '<p class="meta">所有切片和种子共用线性色标，覆盖全域最高值。按物理尺寸显示原生体素，未作平滑或单图归一化。切换种子仅影响本区。</p></section>')
    return ''.join(parts)


def _table(head,rows):
    return ('<div class="table"><table><thead><tr>'+''.join(f'<th>{v}</th>' for v in head)+
            '</tr></thead><tbody>'+''.join('<tr>'+''.join(f'<td>{v}</td>' for v in row)+'</tr>'
                                           for row in rows)+'</tbody></table></div>')


def _metrics(arms):
    head=["统计量"]+[_name(i,arm) for i,arm in enumerate(arms)]
    rows=[]
    for key,title,places in (("core","核心球均值",5),("midpoint","中点球均值",5),
                             ("core_mid_ratio","核心 / 中点",3),("midpoint_gap","中点方向差",5),
                             ("gtv","GTV 均值",5),("gtv_d95","GTV D95",5),("gtv_d2","GTV D2",5),
                             ("outside","靶外非空气均值",6),("outside_d2","靶外非空气 D2",5)):
        row=[title]
        for arm in arms:
            stat=arm["ranges"][key]
            row.append('<strong>'+_fmt(arm["pooled"]["metrics"][key],places)+'</strong>'+
                       '<small>'+_span(stat["value"],places)+'</small>')
        rows.append(row)
    return _table(head,rows)


def _by_axis(arms):
    rows=[]
    high=max(r["midpoint"]["median"] for a in arms for r in a["pooled"]["directions"].values())
    for axis in "XYZ":
        for i,arm in enumerate(arms):
            g=arm["pooled"]["directions"][axis]
            mid=g["midpoint"]["median"]
            pvdr=g["pvdr"]
            bar=f'<i class="bar t{i}" style="width:{100*mid/(high or 1):.2f}%"></i>'
            rows.append([axis+' · '+LABELS[i],str(g["count"]),
                         '<div class="barbox">'+bar+'</div>'+_fmt(mid),
                         _fmt(g["fixed_ratio"]["median"],3),_fmt(g["line_peak"]["median"]),
                         _fmt(g["line_valley"]["median"]),
                         '<strong>'+_fmt(pvdr["median"],3)+'</strong><small>'+
                         _fmt(pvdr["q25"],3)+' – '+_fmt(pvdr["q75"],3)+'</small>',
                         _span(arm["ranges"]["pvdr_"+axis]["value"],3)])
    return _table(["方向 · 方案","球对","固定中点","两端核 / 中点","线峰","线谷","线 PVDR","种子范围"],rows)


def _details(arms):
    runs=[]
    geometry=[]
    for i,arm in enumerate(arms):
        for r in arm["runs"]:
            v=r["metrics"]
            runs.append([LABELS[i],str(r["seed"]),_fmt(v["core"]),_fmt(v["midpoint"]),
                         _fmt(v["midpoint_gap"]),_fmt(v["gtv"]),_fmt(v["outside"],6),
                         ' / '.join(_fmt(v["pvdr_"+a],3) for a in "XYZ")])
        predicted=arm["geometry_prediction"][0]["directions"]
        values=[]
        for axis in "XYZ":
            pairs=[p for p in arm["pooled"]["pairs"] if p["direction"]==axis and p["pair_core"]>0]
            values.append(_fmt(float(np.median([p["midpoint"]/p["pair_core"] for p in pairs])) if pairs else None,3))
        geometry.append([_name(i,arm),' / '.join(_fmt(predicted[a]["mid_over_core"],3) for a in "XYZ"),
                         ' / '.join(values)])
    pairs=[]
    for group in zip(*(a["pooled"]["pairs"] for a in arms),strict=True):
        first=group[0]
        pairs.append([f'{first["a"]} – {first["b"]}',first["direction"]]+
                     [_fmt(p["midpoint"]) for p in group]+[_fmt(p["pvdr"],3) for p in group])
    return ('<details><summary>逐种子实算值</summary>'+
            _table(["方案","种子","核心","固定中点","中点方向差","GTV","靶外非空气","线 PVDR · X / Y / Z"],runs)+
            '</details><details><summary>逐个近邻球对 · 合并剂量</summary>'+
            _table(["球号","方向","中点 A","中点 B","中点 C","PVDR A","PVDR B","PVDR C"],pairs)+
            '</details><details><summary>与几何筛选对照</summary>'
            '<p>此处用中点除以两端核心均值，分别比较 X / Y / Z 的中位数。几何列只算圆束直射，实算列使用质量加权区域剂量。几何值为零时仍可能产生散射剂量。</p>'+
            _table(["方案","几何直射比","实算剂量比"],geometry)+'</details>')


def render(data,frames):
    arms=data["arms"]
    n=len(data["seeds"])
    req=data["protocol"]["request"]
    check(req["spectrum"]=="6mv","此页面专用于 6 MV 合成基准。")
    balls=len(req["points"])
    grid=data["protocol"]["grid"]
    dims=' × '.join(str(v) for v in grid["shape"])
    pitch=' × '.join(f"{v:g}" for v in grid["spacing_mm"])
    metrics=[a["pooled"]["metrics"] for a in arms]
    def change(i,key):
        ref=metrics[0][key]
        return f'{100*(metrics[i][key]/ref-1):+.1f}%' if ref else "—"
    volume=arms[0]["pooled"]["volumes"]
    return f"""<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src data:; style-src 'unsafe-inline'; script-src 'unsafe-inline'">
<title>晶格射束方向对照 · LatticeMC</title><style>{CSS}</style></head>
<body><main><header><div class="top"><b class="brand">LatticeMC　/　科研对照</b><span class="flag">合成 CT · 探索性短测</span></div>
<h1>晶格射束方向与峰谷分布</h1>
<p>{balls} 个晶格球　·　6 MV　·　GPU 优化调度　·　{n} 组种子　·　每个方案 {data["photons_per_path"]:,} 个入射光子</p></header>
{_gallery(data,frames)}
<section><h2>固定位置比较</h2>
<div class="callouts"><div><b>三正交弧相对 24 向</b><p>核心均值 {change(1,"core")}，中点方向差 {change(1,"midpoint_gap")}。</p></div>
<div><b>30 条斜弧相对 24 向</b><p>核心均值 {change(2,"core")}，中点方向差 {change(2,"midpoint_gap")}。</p></div></div>
<p>主值由等样本量的三维剂量逐体素平均后计算。下方小字为逐种子最小值到最大值。剂量单位为 µGy / 10⁶ 入射光子，比值无量纲。</p>
{_metrics(arms)}
<p>核心球与固定中点球半径均为 5 mm，分组均值按各自并集去重、按质量加权。中点方向差为 X、Y、Z 三个中点剂量中位数的最大值减最小值。</p></section>
<section><h2>同靶区近邻的方向差</h2>
<p>各方向按球对取中位数。固定中点为两球几何中点周围的球区均值。线上峰谷则沿两球心连线重新寻找。线 PVDR 下方是球对第 25 至 75 百分位，末列是各次种子中位数范围。</p>
{_by_axis(arms)}
<p>线峰取两球内各自最高采样值的平均，线谷取两球面之间的最低采样值。每条连线先计算双峰平均值与谷值的比，再汇总。较高的比值可能伴随核心剂量下降。</p></section>
<section><h2>原始读数与方法</h2>{_details(arms)}
<details open><summary>输入与研究边界</summary>
<p>网格 {dims}，间距 {pitch} mm。GTV 体积 {volume["gtv"]["volume_ml"]:.2f} mL，靶外非空气材料 {volume["outside"]["volume_ml"]:.2f} mL。靶外统计排除 GTV 和空气材料，不对应具体器官。D95 和 D2 按覆盖体积计算。</p>
<p>起始种子 {", ".join(map(str,data["seeds"]))}。每种子每方案 {data["protocol"]["photons"]:,} 个入射光子，同组共享种子、球位、束径、能谱和网格。射束方向会改变实际轨迹。合并剂量重新寻找峰谷，结果可落在各次比值范围之外。</p>
<p>分布图未经滤波或插值，只有线上取样使用三线性插值。种子范围只描述本次重复波动，不是置信区间。近邻球对会共享球核，不能当作独立重复。无效比值以“—”表示。完整逐球数据和校验摘要保存在同目录的 comparison.json。</p></details>
</section><footer>仅供科研 · 合成圆束几何未作机器标定，不能换算为处方剂量或用于临床判断。</footer></main>
<script>{JS}</script></body></html>"""


CSS="""
*{box-sizing:border-box}body{margin:0;background:#edf2f5;color:#173344;font:15px/1.6 system-ui,"Microsoft YaHei",sans-serif;font-variant-numeric:tabular-nums}
main{width:min(1320px,95%);margin:26px auto 48px}.top,.tools,.ticks,.legend{display:flex;align-items:center;gap:12px;flex-wrap:wrap}
.top,.ticks{justify-content:space-between}.brand{color:#087e76;letter-spacing:.05em}.flag{font-size:13px;border:1px solid #b8d0d3;padding:3px 12px;border-radius:20px}
h1,h2,h3,p{margin:0}h1{font-size:clamp(26px,3vw,38px);margin:12px 0 4px;letter-spacing:.01em}h2{font-size:21px}h3{font-size:16px;margin-bottom:11px}p,footer{color:#4c6574}
section{padding:24px 27px;border-radius:16px;border:1px solid #d8e3e8;background:white;margin:20px 0}section p{margin:10px 0;font-size:14px}
.gallery{background:#0d2233;color:#f0fbff;border:0}.gallery .meta{color:#b2cbd9;font-size:13px}.tools{gap:6px}
button,select{font:inherit;font-size:14px;padding:6px 12px;border:1px solid #426074;border-radius:7px;color:#dceef9;background:#163649;cursor:pointer}
button[aria-pressed=true]{background:#7ce0d1;color:#0b3740;border-color:transparent;font-weight:650}select{margin-left:5px}
.plots,.callouts{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:14px}.plots{margin-top:17px}
article{border:1px solid #2f485c;background:#102a3d;padding:14px;border-radius:11px;min-width:0}
.map{position:relative;overflow:hidden;cursor:crosshair;outline-color:#8addd6}.map img{width:100%;height:100%;display:block;image-rendering:pixelated}
.map.focus:before,.map.focus:after{position:absolute;content:"";background:#ffffffa8;pointer-events:none}
.map.focus:before{left:var(--x);height:100%;width:1px}.map.focus:after{top:var(--y);left:0;width:100%;height:1px}
.scale{position:absolute;bottom:5%;left:5%;text-align:center;border-bottom:2px solid #d5f3ff;font-size:11px;color:white;text-shadow:0 1px 2px black}
.readout,output{display:block;text-align:center;font-size:14px;margin-top:9px}output{font-size:13px;color:#9edbd4;margin:3px 0 0;min-height:21px}
.legend{margin:18px 0 0;justify-content:center;gap:24px}.legend>div{width:min(580px,75%)}.gradient{height:11px;border-radius:4px;border:1px solid #516778}
.ticks{font-size:12px;color:#b2cbd9}.legend b{font-size:13px}.gallery p:last-child{text-align:center;margin-bottom:0}
.callouts{grid-template-columns:1fr 1fr;margin:14px 0}.callouts div{border-left:3px solid #0a9187;background:#eff9f7;padding:13px 17px}
.callouts div+div{background:#fff6ee;border-color:#d58745}.callouts p{margin:4px 0 0}.tag{display:inline-block;color:white;width:24px;height:24px;border-radius:6px;text-align:center;line-height:24px;margin-right:9px}
.t0{background:#587895}.t1{background:#077c74}.t2{background:#b16426}.table{overflow:auto;margin:14px 0;border:1px solid #d5e0e5;border-radius:10px}
table{border-collapse:collapse;width:100%;white-space:nowrap;text-align:right;font-size:14px}
td,th{padding:11px 15px}th{background:#eaf1f5;color:#304e60;font-weight:620}tr+tr td{border-top:1px solid #e3ebf0}
td:first-child,th:first-child{text-align:left;font-weight:600}tr:hover td{background:#f3faf9}small{display:block;color:#577180;font-size:12px}
.barbox{display:inline-block;width:100px;margin-right:10px;text-align:left}.bar{display:inline-block;height:8px;border-radius:3px}
details{border-top:1px solid #e3ebf0;margin-top:13px;padding-top:11px}summary{font-weight:650;cursor:pointer}footer{text-align:center;font-size:13px}
@media(max-width:850px){.plots,.callouts{grid-template-columns:1fr}article{width:min(100%,520px);margin:auto}section{padding:16px 13px}.legend>div{width:100%}.ticks{gap:3px}}
@media print{body{background:white}section{break-inside:avoid}.tools,output{display:none}.gallery{print-color-adjust:exact}.plots{grid-template-columns:repeat(3,1fr)}}
"""


JS="""
'use strict';
let axis=0;
const seed=document.querySelector('#seed'),tabs=[...document.querySelectorAll('[data-axis]')];
function select(){
  tabs.forEach((t,i)=>t.setAttribute('aria-pressed',String(i===axis)));
  for(const b of document.querySelectorAll('.board'))b.hidden=b.dataset.view!==seed.value+'-'+axis;
}
tabs.forEach((t,i)=>t.onclick=()=>{axis=i;select()});seed.onchange=select;
for(const b of document.querySelectorAll('.board')){
  const maps=[...b.querySelectorAll('.map')],w=+maps[0].dataset.w,h=+maps[0].dataset.h;
  let x=w>>1,y=h>>1;
  function display(i,j){
    x=Math.min(w-1,Math.max(0,i));y=Math.min(h-1,Math.max(0,j));
    for(const m of maps){
      const size=+m.dataset.size;
      if(!m.field)m.field=new DataView(Uint8Array.from(atob(m.dataset.raw),c=>c.charCodeAt(0)).buffer);
      const pos=(w*y+x)*size;
      const dose=size===4?m.field.getFloat32(pos,true):m.field.getFloat64(pos,true);
      m.style.setProperty('--x',(x+.5)/w*100+'%');m.style.setProperty('--y',(y+.5)/h*100+'%');
      m.classList.add('focus');m.parentElement.querySelector('output').textContent='列 '+(x+1)+' · 行 '+(y+1)+'　'+dose.toPrecision(6);
    }
  }
  function clear(){
    for(const m of maps){m.classList.remove('focus');m.parentElement.querySelector('output').textContent='移入图内，联动读数'}
  }
  for(const m of maps){
    m.onpointermove=m.onpointerdown=e=>{
      const r=m.getBoundingClientRect();display(Math.floor((e.clientX-r.left)*w/r.width),Math.floor((e.clientY-r.top)*h/r.height));
    };
    m.onpointerleave=m.onblur=clear;m.onfocus=()=>display(x,y);
    m.onkeydown=e=>{
      const d={ArrowRight:[1,0],ArrowLeft:[-1,0],ArrowUp:[0,-1],ArrowDown:[0,1]}[e.key];
      if(d){e.preventDefault();display(x+d[0],y+d[1])}
    };
  }
}
"""
