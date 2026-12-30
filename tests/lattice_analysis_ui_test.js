// Offline unit coverage for the workbench loader. No browser, fetch or network.
"use strict";
const assert = require("node:assert/strict");
const fs = require("node:fs"), vm = require("node:vm");
const path = require("node:path");
const loader = fs.readFileSync(path.join(__dirname,"../ui/reports/lattice-loader.js"),"utf8");
const report = fs.readFileSync(path.join(__dirname,"../ui/reports/lattice-analysis.js"),"utf8");
const renderer = {};
vm.runInNewContext(report,renderer);
const half = renderer.pvdrRelativeHalfWidth;
const row = {status:"ok",pvdr:8,valley:0.025,
  intervals:{pvdr:[7.5,9],valley:[.02,.03],zero_valleys:0}};
assert.equal(half(row,98),12.5);
assert.equal(half(row,2),12.5);
assert.equal(half(row,1),null);
for (const [limits,expected] of [[[6,9],25],[[8,8],0],[[10,11],37.5],
                                [[10,2],null],[[0,8],null],[[Infinity,11],null],[null,null]]) {
  assert.equal(half({...row,intervals:{...row.intervals,pvdr:limits}},98),expected);
}
for (const invalid of [{pvdr:null},{pvdr:0},{valley:0},{intervals:null},
                       {uncertainty:"adaptive"},{status:"outside"},
                       {intervals:{...row.intervals,valley:[0,1]}},
                       {intervals:{...row.intervals,zero_valleys:1}}]) {
  assert.equal(half({...row,...invalid},98),null);
}
console.log("PASS asymmetric PVDR relative width, zero/invalid ratios and seed availability");
const id = "20261226-000000-0123abcd";
function shell(reply, pathname="/token/results/"+id+"/lattice.html", protocol="http:") {
  const nodes = {}, calls = [], loaded = [];
  const get = key=>nodes[key]??={hidden:false,textContent:""};
  const context = {
    document:{getElementById:get,querySelector:get}, location:{pathname,protocol},
    fetch:async (url,opts)=>{
      calls.push([url,opts]);
      const body = reply.shift();
      if (body==null) throw Error("offline");
      return {ok:!body.error,json:async()=>body};
    },
    displayLattice:value=>loaded.push(value)
  };
  vm.runInNewContext(loader,context);
  return {nodes,calls,loaded};
}
const flush = ()=>new Promise(resolve=>setImmediate(resolve));
(async()=>{
  const payload = {result:{},csv:"a,b"};
  const ok = shell([payload]);
  await flush();
  assert.equal(ok.calls.length,1);
  const [[url,request]] = ok.calls;
  assert.equal(url,"../../api/lattice");
  assert.deepEqual(JSON.parse(request.body),{id});
  assert.equal(request.method,"POST");
  assert.equal(request.mode,"same-origin");
  assert.equal(request.headers["X-Lattice"],"1");
  assert.equal(request.headers["Content-Type"],"application/json");
  assert.equal(request.cache,"no-store");
  assert.equal(request.redirect,"error");
  assert.deepEqual(ok.loaded,[payload]);
  const lost = shell([null,{error:"缺少计分资料"},payload]);
  await flush();
  assert.equal(lost.nodes.retry.hidden,false);
  assert.equal(lost.nodes.main.hidden,true);
  assert.equal(lost.nodes.export.hidden,true);
  await lost.nodes.retry.onclick();
  assert.equal(lost.nodes.loadMessage.textContent,"缺少计分资料");
  await lost.nodes.retry.onclick();
  assert.deepEqual(lost.loaded,[payload]);
  for (const bad of [shell([payload],"/not-a-job"),shell([payload],undefined,"file:")]) {
    assert.equal(bad.calls.length,0);
    assert.equal(bad.nodes.retry.hidden,true);
    assert.match(bad.nodes.loadMessage.textContent,/工作台/);
  }
  console.log("PASS lattice analysis loader: same origin, failed response, retry, invalid ID");
})().catch(err=>{console.error(err);process.exitCode=1;});
