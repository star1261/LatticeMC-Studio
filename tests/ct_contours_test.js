'use strict';
// Pure geometry tests. No patient images, DOM, canvas rasterisation, or packages.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
class Curves {
  constructor() { this.loops = []; }
  moveTo(x,y) {
    this.loop = [];
    this.current = [x,y];
    this.loops.push(this.loop);
  }
  bezierCurveTo(...c) {
    const seg = [...this.current,...c];
    assert.ok(seg.every(Number.isFinite));
    this.loop.push(seg);
    this.current = c.slice(-2);
  }
  closePath() { assert.deepEqual(this.current,this.loop[0].slice(0,2)); }
}
const src = fs.readFileSync(path.join(__dirname,'../ui/shared/ct-contours.js'),'utf8');
const render = vm.runInNewContext(src+'\nreconstructedROI',{Path2D:Curves});
const spacing = [.8,1.2,3];

function trace(rows, n=1) {
  const width = rows[0].length;
  const roi = {start:[3,5,7],size:n===1 ? [width,1,rows.length] : [1,width,rows.length]};
  const data = Uint8Array.from(rows.join(''),Number), original = data.slice();
  const out = render(roi,data,n,roi.start[n],spacing);
  assert.deepEqual(data,original);
  const expected = [], actual = [];
  for (const [j,row] of rows.entries()) {
    const padded = '0'+row+'0';
    for (let i=0; i<=width; ++i)
      if (padded[i]!==padded[i+1]) expected.push([i,j]);
  }
  for (const loop of out?.loops||[]) {
    for (const [i,segment] of loop.entries()) {
      const [x,y,a,b,c,d,X,Y] = segment;
      // Each original crossing occurs once. Half-slice caps do not overshoot.
      const col = x/spacing[1-n]-roi.start[1-n], row = y/spacing[2]-roi.start[2]-.5;
      if (Number.isInteger(row)) actual.push([Math.round(col),row]);
      assert.ok(Math.abs(Y-y)<=spacing[2]+1e-9);
      for (const t of [a,c]) assert.ok(t>=Math.min(x,X)-1e-9 && t<=Math.max(x,X)+1e-9);
      for (const t of [b,d]) assert.ok(t>=Math.min(y,Y)-1e-9 && t<=Math.max(y,Y)+1e-9);
      const next = loop[(i+1)%loop.length];
      assert.ok(Math.abs((X-c)*(next[3]-Y)-(Y-d)*(next[2]-X))<1e-7,'tangent mismatch');
      assert.ok((X-c)*(next[2]-X)+(Y-d)*(next[3]-Y)>0,'tangent reversed');
    }
  }
  assert.deepEqual(actual.sort(),expected.sort());
  return out?.loops.length||0;
}
for (const n of [0,1]) {
  assert.equal(trace(['000','000'],n),0);
  assert.equal(trace(['010','000','010'],n),2);
  assert.equal(trace(['100','010','001'],n),3);
  assert.equal(trace(['11111','11011','11011','11111'],n),2);
  assert.equal(trace(['11111','10001','10001'],n),1);
  assert.equal(trace(['11111','01110','00100'],n),1);
  for (let mask=0;mask<512;mask++)
    trace(mask.toString(2).padStart(9,'0').match(/.../g),n);
}
// Deliberately subpixel polygon crossing, nested hole and scan line through a vertex.
const outer = [[1.2,1],[5.6,1],[5.6,3],[1.2,3]];
const inner = [[2.2,1.5],[3.7,1.5],[3.7,2.5],[2.2,2.5]];
const r = {start:[1,1,4],size:[6,3,3],polygons:{4:[outer],5:[outer,inner],6:[outer]}};
const copy = JSON.stringify(r);
const curves = render(r,null,1,2,spacing);
assert.equal(curves.loops.length,2);
assert.equal(curves.loops[0][0][0],(1.2+.5)*spacing[0]);
assert.equal(render(r,null,0,3,spacing).loops.length,2);
assert.equal(render(r,null,1,1,spacing).loops.length,1);
assert.equal(render(r,null,1,0,spacing),null);
assert.equal(JSON.stringify(r),copy);
console.log('PASS: coronal/sagittal loops, caps, holes, split/merge, subpixel crossings and immutable inputs');
