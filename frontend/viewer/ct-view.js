'use strict';
(async () => {
const $ = id => document.getElementById(id);
const clamp = (v, lo, hi) => Math.max(lo, Math.min(v, hi));
const product = dims => dims.reduce((n, v) => n * v, 1);
const fmt = (n, d=2) => String(+n.toFixed(d));
const say = (node, s) => { if (node.textContent !== s) node.textContent = s; };
const info = JSON.parse($('volume').textContent);
const {shape, spacing, first, levels, rois, points} = info;
const [nx, ny] = shape;
const index = (x, y, z) => x + nx * (y + ny*z);
const axisMm = (a, k) => a === 2 && levels ? levels[k] : first[a] + k*spacing[a];
const axes = [
  {name:'轴位', u:0, v:1, n:2, sign:1, letters:'APRL', color:'#62dfd0'},
  {name:'冠状位', u:0, v:2, n:1, sign:-1, letters:'SIRL', color:'#eab965'},
  {name:'矢状位', u:1, v:2, n:0, sign:-1, letters:'SIAP', color:'#9aafff'}
];
const palette = ['#58f3b1','#ffab43','#5acaff','#ff7699','#d39aff','#f5e574','#bbf363'];
const cross = info.focus.slice();
const legacy = info.source === 'legacy';
const raw = info.source === 'dicom';
const type = info.dtype === '<i2' ? Int16Array : Float32Array;
const buffers = [new type(product(shape)), ...rois.map(r => new Uint8Array(product(r.size)))];
const pixels = buffers[0];

async function unpack() {
  const blocks = [...document.querySelectorAll('[data-part]')];
  const offsets = buffers.map(() => 0);
  const progress = $('loading').querySelector('progress');
  if (!window.DecompressionStream || !window.crypto?.subtle) throw Error('请用新版 Chrome 或 Edge 打开本机文件。');
  for (const [k, node] of blocks.entries()) {
    const i = +node.dataset.part;
    const bytes = new Uint8Array(buffers[i].buffer);
    const text = node.textContent;
    let data;
    if (Uint8Array.fromBase64) data = Uint8Array.fromBase64(text);
    else {
      const decoded = atob(text);
      data = new Uint8Array(decoded.length);
      for (let j=0; j<data.length; j++) data[j] = decoded.charCodeAt(j);
    }
    node.textContent = '';
    node.remove();
    const reader = new Blob([data]).stream().pipeThrough(new DecompressionStream('deflate')).getReader();
    for (;;) {
      const {done, value} = await reader.read();
      if (done) break;
      bytes.set(value, offsets[i]);
      offsets[i] += value.length;
    }
    progress.value = .92 * (k + 1) / blocks.length;
  }
  for (const [i, data] of buffers.entries()) {
    const digest = await crypto.subtle.digest('SHA-256', data);
    const hex = Array.from(new Uint8Array(digest), b => b.toString(16).padStart(2, '0')).join('');
    if (data.byteLength !== offsets[i] || hex !== info.hashes[i]) throw Error('影像或结构校验失败，请重新生成视图。');
  }
  progress.value = 1;
}

$('source').textContent = raw ? '原始 DICOM' : legacy ? '历史网格' : '原生网格';
$('shape').textContent = shape.join(' × ');
$('spacing').textContent = spacing.map(x => fmt(x, 5)).join(' × ') + ' mm';
$('frame').textContent = legacy ? '相对坐标' : 'LPS';
$('unit').textContent = info.unit || '重标度值 · 单位未标';
$('geometryNote').textContent = $('source').textContent + ' · ' + $('shape').textContent + ' · ' + $('spacing').textContent +
  (legacy ? '。坐标以保存网格的中心为原点。' : '。坐标为患者 LPS，单位为毫米。');
$('maskNote').textContent = rois.length ?
  (raw ? '轴位保留 RTSTRUCT 原始轮廓。' : '轴位显示已保存的掩膜边界。') +
  '冠状位和矢状位的平滑轮廓是层间插值，仅供浏览。按 S 对照体素边界。两种显示均不改动原始 ROI、体积或剂量。'
  : '本序列未载入轮廓。';
if (info.revision) $('source').textContent += ' · 方案 v'+info.revision;
await unpack();

let ww, wl, revision = 0, active = 0, single = false, tool = 'locate';
let frame = 0, idle = 0, gesture = null;
const lut = new Uint32Array(65536);
const little = new Uint8Array(new Uint32Array([1]).buffer)[0] === 1;
const gray = level => little ? (0xff000000 | level*0x010101) : (level*0x01010100 | 255);

function windowing(w, l, update=true) {
  ww = clamp(Math.round(w), 1, 100000);
  wl = clamp(Math.round(l), -50000, 50000);
  if (update) { $('ww').value = ww; $('wl').value = wl; }
  for (const b of $('presets').children)
    b.setAttribute('aria-pressed', +b.dataset.ww === ww && +b.dataset.wl === wl);
  if (type === Int16Array) {
    const lo = wl - ww/2;
    lut.fill(gray(0));
    lut.fill(gray(255), clamp(Math.ceil(lo + ww - 1) + 32768, 0, 65536));
    for (let v=Math.max(-32768, Math.ceil(lo)); v<Math.min(32768, lo+ww-1); v++)
      lut[v + 32768] = gray(clamp(Math.round((v-lo)*255/(ww-1)), 0, 255));
  }
  revision++;
  schedule();
}

// Mask strides are XYZ. All paths are in millimetres from the first voxel's outer edge.
// The axial path is independent of the display mode. Voxel mode is an exact mask comparison.
function outline(a, k, r, data) {
  const {u,v,n} = a;
  const z = k - r.start[n];
  if (z < 0 || z >= r.size[n]) return null;
  const path = new Path2D();
  const sx = spacing[u], sy = spacing[v];
  if (n === 2 && r.polygons) {
    for (const poly of r.polygons[k] || []) {
      path.moveTo((poly[0][0]+.5)*sx, (poly[0][1]+.5)*sy);
      for (let j=1; j<poly.length; j++) path.lineTo((poly[j][0]+.5)*sx, (poly[j][1]+.5)*sy);
      path.closePath();
    }
    return path;
  }
  const stride = [1, r.size[0], r.size[0]*r.size[1]];
  const du = stride[u], dv = stride[v], w = r.size[u], h = r.size[v];
  for (let j=0; j<h; j++) {
    let offset = z*stride[n] + j*dv;
    const y = (j + r.start[v])*sy;
    for (let i=0; i<w; i++,offset+=du) {
      if (!data[offset]) continue;
      const x = (i + r.start[u])*sx;
      if (!i || !data[offset-du])   { path.moveTo(x,y); path.lineTo(x,y+sy); }
      if (i+1===w || !data[offset+du]) { path.moveTo(x+sx,y); path.lineTo(x+sx,y+sy); }
      if (!j || !data[offset-dv])   { path.moveTo(x,y); path.lineTo(x+sx,y); }
      if (j+1===h || !data[offset+dv]) { path.moveTo(x,y+sy); path.lineTo(x+sx,y+sy); }
    }
  }
  return path;
}

// Each plane owns a small LRU. Only a change of slice or window rebuilds its raster.
function slice(p, k) {
  if (p.revision !== revision) { p.cache.clear(); p.revision = revision; }
  let slot = p.cache.get(k);
  if (slot) { p.cache.delete(k); p.cache.set(k, slot); return slot; }
  const {u,v,n} = p.axis, w = shape[u], h = shape[v];
  if (p.cache.size >= p.capacity) {
    const oldest = p.cache.keys().next().value;
    slot = p.cache.get(oldest);
    p.cache.delete(oldest);
  } else {
    const surface = document.createElement('canvas');
    surface.width = w; surface.height = h;
    slot = {surface, ctx:surface.getContext('2d', {alpha:false})};
  }
  const dest = p.dest;
  const strides = [1, nx, nx*ny], du = strides[u], dv = strides[v];
  const base = k * strides[n], low = wl - ww/2;
  for (let j=0, t=0; j<h; j++) {
    let src = base + j*dv;
    if (type === Int16Array) {
      for (let i=0; i<w; i++,src+=du) dest[t++] = lut[pixels[src] + 32768];
    } else {
      for (let i=0; i<w; i++,src+=du) {
        const v = pixels[src]-low;
        dest[t++] = gray(ww === 1 ? (v>0 ? 255 : 0) : clamp(Math.round(v*255/(ww-1)),0,255));
      }
    }
  }
  slot.ctx.putImageData(p.image, 0, 0);
  slot.paths = new Map();
  p.cache.set(k, slot);
  return slot;
}

let overlay = 0, smooth = true;
const checks = [];
function draw(p) {
  if (p.node.hidden) return;
  const {u,v,n,sign} = p.axis, k = cross[n], canvas = p.canvas;
  const w = canvas.clientWidth, h = canvas.clientHeight;
  if (!w || !h) return;
  const ratio = Math.min(devicePixelRatio || 1, 3);
  const width = Math.round(w*ratio), height = Math.round(h*ratio);
  if (canvas.width !== width || canvas.height !== height) {
    canvas.width = width; canvas.height = height; p.last = null;
  }
  const a = shape[u]*spacing[u], b = shape[v]*spacing[v];
  const scale = Math.min((w-8)/a, (h-8)/b) * p.zoom;
  const left = w/2 + p.dx - a*scale/2, top = h/2 + p.dy - sign*b*scale/2;
  p.map = {left, top, sx:scale*spacing[u], sy:sign*scale*spacing[v], w, h};
  // Crosshair moves on the two stationary views without re-painting their CTs.
  const x = left+(cross[u]+.5)*p.map.sx, y = top+(cross[v]+.5)*p.map.sy;
  p.vertical.hidden = p.horizontal.hidden = !$('cross').checked;
  p.vertical.style.transform = 'translateX('+Math.floor(x)+'px)';
  p.horizontal.style.transform = 'translateY('+Math.floor(y)+'px)';
  const interpolate = smooth && n!==2;
  const key = [k,revision,overlay,interpolate,scale,left,top,w,h].join('/');
  if (key === p.last) return;
  const cached = slice(p,k);
  const g = p.ctx;
  g.setTransform(1,0,0,1,0,0);
  g.fillStyle = '#000';
  g.fillRect(0,0,width,height);
  g.setTransform(ratio*scale,0,0,sign*ratio*scale,ratio*left,ratio*top);
  g.imageSmoothingEnabled = true;
  g.drawImage(cached.surface, 0, 0, a, b);
  g.lineJoin = g.lineCap = 'round';
  g.lineWidth = 1.45/scale;
  for (let i=0; i<rois.length; i++) {
    if (!checks[i].checked) continue;
    const pathKey = interpolate ? i+rois.length : i;
    if (!cached.paths.has(pathKey)) {
      const path = interpolate ? reconstructedROI(rois[i],buffers[i+1],n,k,spacing)
                               : outline(p.axis,k,rois[i],buffers[i+1]);
      cached.paths.set(pathKey,path);
    }
    const path = cached.paths.get(pathKey);
    if (!path) continue;
    g.strokeStyle = palette[i%palette.length];
    g.stroke(path);
  }
  if (points.length && checks[rois.length].checked) {
    g.strokeStyle = '#ff9b43';
    for (const [i,q] of points.entries()) {
      const d = (k-q[n])*spacing[n], radius = info.radii?.[i] ?? 5;
      if (Math.abs(d) >= radius) continue;
      g.beginPath();
      g.arc((q[u]+.5)*spacing[u], (q[v]+.5)*spacing[v], Math.sqrt(radius*radius-d*d), 0, 2*Math.PI);
      g.stroke();
    }
  }
  // A labelled, physical length reference. Use the same scale as image and contours.
  g.setTransform(ratio,0,0,ratio,0,0);
  if (w >= 330 && h >= 165) {
    const mm = [100,50,20,10,5,2,1,.5,.2,.1].find(n => n*scale <= Math.min(95,w/4));
    if (mm) {
      const x0 = Math.round(w/2 - mm*scale/2)+.5, x1 = x0+mm*scale, y0 = h-36.5;
      g.save(); g.shadowBlur=3; g.shadowColor='#000';
      g.strokeStyle = '#cdd8de'; g.fillStyle='#cdd8de'; g.lineWidth=1;
      g.beginPath(); g.moveTo(x0,y0-3); g.lineTo(x0,y0+2); g.lineTo(x1,y0+2); g.lineTo(x1,y0-3); g.stroke();
      g.font = '11px Consolas, monospace'; g.textAlign='center';
      g.fillText(mm+' mm',w/2,y0-3); g.restore();
    }
  }
  p.range.value = k+1;
  p.range.style.setProperty('--at',(100*k/Math.max(1,shape[n]-1))+'%');
  p.prev.disabled = k === 0; p.next.disabled = k === shape[n]-1;
  say(p.counter, (k+1)+' / '+shape[n]);
  say(p.position, 'XYZ'[n]+'  '+fmt(axisMm(n,k),3)+' mm');
  say(p.factor, Math.round(p.zoom*100)+'%');
  p.last = key;
  p.node.dataset.index = k;
}

function paint() {
  frame = 0;
  for (const pane of panes) draw(pane);
  say($('coords'), cross.map((v,a) => 'XYZ'[a]+' '+axisMm(a,v).toFixed(2)).join('   ')+' mm');
  say($('value'),fmt(pixels[index(...cross)],3));
  // Warm only the active view, in small units of idle time, never a timer on the input path.
  if (window.requestIdleCallback) {
    if (idle) cancelIdleCallback(idle);
    const p = panes[active], k = cross[p.axis.n];
    const offsets = [p.direction, -p.direction, 2*p.direction, -2*p.direction].slice(0,p.capacity-1);
    const warm = budget => {
      idle = 0;
      if (frame || p !== panes[active] || p.node.hidden || cross[p.axis.n] !== k) return;
      if (budget.timeRemaining() > 3) {
        const j = k + offsets.shift();
        if (j>=0 && j<shape[p.axis.n] && !p.cache.has(j)) slice(p,j);
      }
      if (offsets.length) idle = requestIdleCallback(warm);
    };
    if (offsets.length) idle = requestIdleCallback(warm);
  }
}
function schedule() {
  if (!frame) frame = requestAnimationFrame(paint);
}

function activate(i) {
  if (single && i !== active) return;
  active = i;
  for (const p of panes) p.node.classList.toggle('active',p.i===i);
}
function setTool(name) {
  tool = name;
  $('views').dataset.mode = name;
  for (const b of $('tools').children) b.setAttribute('aria-pressed', b.dataset.tool===name);
}
function layout(i, on) {
  single = on;
  active = i;
  $('views').classList.toggle('single', single);
  $('layoutBtn').querySelector('span').textContent = single ? '三视图' : '单视图';
  $('layoutBtn').querySelector('use').setAttribute('href',single?'#grid':'#single');
  for (const p of panes) {
    p.node.hidden = single && p.i !== i;
    p.maximize.title = single ? '返回三视图' : '放大'+p.axis.name;
    p.maximize.setAttribute('aria-label',p.maximize.title);
    p.maximize.querySelector('use').setAttribute('href',single?'#grid':'#single');
  }
  activate(i);
  schedule();
}
function focusAt(xyz) {
  cross.splice(0,3,...xyz.map((x,a)=>clamp(Math.round(x),0,shape[a]-1)));
  for (const p of panes) { p.dx = p.dy = 0; p.zoom = 1; }
  schedule();
}
function step(p, k) {
  const n = p.axis.n;
  const next = clamp(k,0,shape[n]-1);
  if (next === cross[n]) return;
  p.direction = Math.sign(next-cross[n]);
  cross[n] = next;
  schedule();
}
function zoomAt(p, x, y, factor) {
  const z = clamp(p.zoom*factor, .4, 18), amount = z/p.zoom;
  p.dx = (x - p.canvas.clientWidth/2)*(1-amount)+p.dx*amount;
  p.dy = (y - p.canvas.clientHeight/2)*(1-amount)+p.dy*amount;
  p.zoom = z;
  schedule();
}
function wheel(p, ev) {
  ev.preventDefault();
  if (!ev.deltaY || gesture) return;
  activate(p.i);
  if (ev.ctrlKey || ev.metaKey) {
    zoomAt(p, ev.offsetX, ev.offsetY, Math.exp(-Math.sign(ev.deltaY)*.15));
    return;
  }
  // A mouse detent is one slice. Accumulate high-resolution trackpad deltas.
  const dir = Math.sign(ev.deltaY), now = ev.timeStamp;
  if (now - p.lastWheel > 180 || Math.sign(p.wheel) !== dir) p.wheel = 0;
  p.lastWheel = now;
  let count = dir;
  if (ev.deltaMode === 0 && Math.abs(ev.deltaY) < 40) {
    p.wheel += ev.deltaY;
    count = Math.trunc(p.wheel/28);
    p.wheel -= count*28;
    if (!count) return;
  } else p.wheel = 0;
  step(p,cross[p.axis.n]-count);
}
function drag(p, ev) {
  if (!gesture || gesture.p !== p || gesture.id !== ev.pointerId) return;
  const g = gesture, dx = ev.clientX-g.x, dy = ev.clientY-g.y;
  if (g.mode === 'locate') {
    const {left,top,sx,sy} = p.map;
    const {u,v} = p.axis;
    cross[u] = clamp(Math.floor((ev.offsetX-left)/sx),0,shape[u]-1);
    cross[v] = clamp(Math.floor((ev.offsetY-top)/sy),0,shape[v]-1);
  } else if (g.mode === 'pan') {
    p.dx = g.dx+dx; p.dy = g.dy+dy;
  } else if (g.mode === 'zoom') {
    zoomAt(p,g.ox,g.oy,(g.start*Math.exp(-dy*.009))/p.zoom);
  } else {
    const rate = Math.max(.5, g.width/250);
    windowing(g.width+dx*rate, g.level-dy*rate);
  }
  schedule();
}
function bindPanel(axis, i) {
  const node = $('panel').content.firstElementChild.cloneNode(true);
  const get = s => node.querySelector(s);
  const canvas = get('canvas'), ctx = canvas.getContext('2d',{alpha:false});
  const range = get('input'), plane = get('.plane');
  const image = ctx.createImageData(shape[axis.u],shape[axis.v]);
  const makeLine = (dir, a) => {
    const line = document.createElement('div');
    line.className = 'line '+dir;
    line.style.backgroundColor = axes.find(b=>b.n===a).color;
    plane.appendChild(line);
    return line;
  };
  const p = {i, node, canvas, ctx, range, axis, image, dest:new Uint32Array(image.data.buffer),
    vertical:makeLine('vertical',axis.u),horizontal:makeLine('horizontal',axis.v),
    direction:1, cache:new Map(), capacity:clamp(Math.floor(12*1024*1024/image.data.byteLength),1,6),
    maximize:get('.maximize'), counter:get('.counter'), position:get('.position'), factor:get('.zoom'),
    prev:get('[data-step="-1"]'), next:get('[data-step="1"]'), wheel:0, dx:0, dy:0, zoom:1};
  node.style.setProperty('--axis',axis.color);
  node.dataset.plane = ['axial','coronal','sagittal'][i];
  get('strong').textContent = axis.name;
  node.querySelectorAll('.orientation').forEach((e,k)=>e.textContent=axis.letters[k]);
  canvas.setAttribute('aria-label',axis.name+'影像');
  range.max = shape[axis.n];
  range.setAttribute('aria-label',axis.name+'层号');
  $('views').appendChild(node);
  for (const b of [p.prev,p.next])
    b.onclick = () => {activate(i); step(p,cross[axis.n]+Number(b.dataset.step));};
  p.maximize.onclick = () => layout(i,!single);
  range.oninput = () => {activate(i); step(p,+range.value-1);};
  range.onfocus = canvas.onfocus = () => activate(i);
  canvas.ondblclick = () => layout(i,!single);
  canvas.oncontextmenu = e => e.preventDefault();
  node.addEventListener('wheel',e => wheel(p,e),{passive:false});
  canvas.onpointerdown = ev => {
    if (ev.button>2 || gesture || !p.map) return;
    ev.preventDefault();
    canvas.focus({preventScroll:true});
    activate(i);
    canvas.setPointerCapture(ev.pointerId);
    const mode = ev.button===2 ? 'window' : ev.button===1 || ev.shiftKey ? 'pan' : tool;
    gesture = {id:ev.pointerId, p, mode, start:p.zoom, x:ev.clientX, y:ev.clientY,
      dx:p.dx, dy:p.dy, ox:ev.offsetX, oy:ev.offsetY, width:ww, level:wl};
    if (mode==='locate') drag(p,ev);
  };
  canvas.onpointermove = e => drag(p,e);
  canvas.onlostpointercapture = canvas.onpointerup = canvas.onpointercancel = e => {
    if (gesture?.id===e.pointerId) gesture = null;
  };
  return p;
}
const panes = axes.map(bindPanel);
const observer = new ResizeObserver(schedule);
for (const p of panes) observer.observe(p.canvas);

function overlays() {
  overlay++;
  say($('toggleAll'),checks.every(c=>c.checked)?'全部隐藏':'全部显示');
  schedule();
}
function addRegion(name, focus, color, enabled) {
  const row = document.createElement('div');
  row.className = 'region';
  row.style.setProperty('--color',color);
  const check = document.createElement('input');
  check.type = 'checkbox';
  check.checked = enabled;
  check.onchange = overlays;
  check.setAttribute('aria-label','显示'+name);
  const button = document.createElement('button');
  button.title = '定位到'+name;
  button.append(document.createElement('i'),document.createTextNode(name));
  const locate = $('tools').querySelector('svg').cloneNode(true);
  button.appendChild(locate);
  button.onclick = () => {check.checked=true; overlays(); focusAt(focus);};
  row.append(check,button);
  $('roiList').appendChild(row);
  checks.push(check);
}
rois.forEach((r,i)=>addRegion(r.name,r.focus,palette[i%palette.length],i<2));
if (points.length) addRegion(info.revision ? '方案球 · '+points.length+' 个' : '原始球心 · 5 mm 半径',points[0],'#ff9b43',true);
$('structures').hidden = !checks.length;
$('roiLabel').textContent = (raw ? 'RTSTRUCT' : '轮廓')+' · '+rois.length;
$('toggleAll').onclick = () => {
  const on = checks.some(c => !c.checked);
  checks.forEach(c=>c.checked=on);
  overlays();
};
function setSmooth(enabled) {
  smooth = enabled;
  $('smooth').setAttribute('aria-pressed',smooth);
  $('voxel').setAttribute('aria-pressed',!smooth);
  schedule();
}
$('roiMode').hidden = !rois.length;
$('smooth').onclick = () => setSmooth(true);
$('voxel').onclick = () => setSmooth(false);
$('cross').onchange = schedule;
$('layoutBtn').onclick = () => layout(active,!single);
for (const b of $('tools').children) b.onclick = () => setTool(b.dataset.tool);
for (const b of $('presets').children) b.onclick = () => windowing(+b.dataset.ww,+b.dataset.wl);
for (const input of [$('ww'),$('wl')]) {
  input.oninput = () => {
    if ($('ww').validity.valid && $('wl').validity.valid && $('ww').value && $('wl').value)
      windowing(+$('ww').value,+$('wl').value,false);
  };
  input.onchange = input.onblur = () => { $('ww').value=ww; $('wl').value=wl; };
}
$('defaultWin').onclick = () => windowing(400,40);
$('resetBtn').onclick = () => {
  $('cross').checked = true;
  setTool('locate');
  layout(0,false);
  focusAt(info.focus);
  windowing(400,40);
};
$('helpBtn').onclick = () => $('help').showModal();
$('closeHelp').onclick = () => $('help').close();
$('fullBtn').onclick = async () => {
  try {
    if (document.fullscreenElement) await document.exitFullscreen();
    else await document.documentElement.requestFullscreen();
  } catch { say($('hint'),'请按 F11 进入浏览器全屏'); }
};
document.onkeydown = ev => {
  if (ev.altKey || ev.ctrlKey || ev.metaKey || $('help').open || ev.target.type==='number') return;
  const p = panes[active], n = p.axis.n;
  if (ev.target.type==='range' && ['ArrowLeft','ArrowRight','ArrowUp','ArrowDown','Home','End'].includes(ev.key)) return;
  switch (ev.key.toLowerCase()) {
    case 'arrowup':case 'arrowright': step(p,cross[n]+1); break;
    case 'arrowdown':case 'arrowleft': step(p,cross[n]-1); break;
    case 'home':step(p,0);break;
    case 'end':step(p,shape[n]-1);break;
    case '1': case '2': case '3': case '4': setTool($('tools').children[+ev.key-1].dataset.tool);break;
    case 'escape':if (single) layout(active,false);else return;break;
    case ' ':if (ev.target.closest('button,input')) return;layout(active,!single);break;
    case 'f':$('fullBtn').click();break;
    case 'r':$('resetBtn').click();break;
    case 's':if (rois.length) setSmooth(!smooth);break;
    case 'c':$('cross').click();break;
    case '?':$('helpBtn').click();break;
    default:return;
  }
  ev.preventDefault();
};
$('resetBtn').click();
// A local link can open the same comparison plane in two viewer versions.
// Slice and structure numbers follow the one-based labels shown on screen.
const initial = new URLSearchParams(location.hash.slice(1));
const xyz = initial.get('view')?.split(',').map(Number);
if (xyz?.length===3 && xyz.every((v,i)=>Number.isInteger(v) && v>0 && v<=shape[i])) {
  focusAt(xyz.map(v=>v-1));
  const shown = initial.get('show')?.split(',').map(Number);
  if (shown?.length && shown.every(i=>Number.isInteger(i) && i>0 && i<=rois.length))
    rois.forEach((_,i)=>checks[i].checked=shown.includes(i+1));
}
overlays();
cancelAnimationFrame(frame);
paint();
$('loading').hidden = true;
document.title = 'CT 影像浏览 · '+shape[2]+' 层 · LatticeMC';
document.body.dataset.ready = 'true';
})().catch(error => {
  const status = document.getElementById('loading');
  status.querySelector('strong').textContent = '无法载入影像';
  status.querySelector('span').textContent = error.message;
  status.querySelector('progress').hidden = true;
  document.body.dataset.ready = 'error';
});
