'use strict';
const assert=require('node:assert/strict'),vm=require('node:vm'),fs=require('node:fs'),path=require('node:path');
const context={};
vm.runInNewContext(fs.readFileSync(path.join(__dirname,'../ui/shared/dose-overlay.js'),'utf8'),context);
function trace(values,level=1,x=[0,2],y=[4,0]){
 const data=Float32Array.from(values),result=[];
 let a;
 const pen={moveTo(...p){a=p},lineTo(...q){result.push([a,q])}};
 context.doseIsoline(data,x,y,level,pen);
 assert.deepEqual(Array.from(data),values);
 return result;
}
// A uniformly high local patch has no boundary against unscored space.
assert.deepEqual(trace([2,2,2,2]),[]);
assert.deepEqual(trace([NaN,2,0,2]),[]);
assert.deepEqual(trace([NaN,0,2,NaN,0,2],1,[0,1,2]),[[[1.5,4],[1.5,0]]]);
assert.deepEqual(trace([0,0,0,0]),[]);
assert.deepEqual(trace([0,0,0,0],0),[]);
assert.deepEqual(trace([0,4,0,4]),[[[.5,4],[.5,0]]]);
assert.deepEqual(trace([0,0,2,2]),[[[2,2],[0,2]]]);
assert.deepEqual(trace([0,0,2,0,0,2],1,[0,1,1.5]),[[[1.25,4],[1.25,0]]]);
assert.deepEqual(trace([2,0,0,2]),[[[1,4],[1,0]],[[2,2],[0,2]]]);
for(const d of [[5,0,0,2],[0,2,4,0]])assert.equal(trace(d).length,2);
const shape=[3,4,5],bits=new Uint8Array(Math.ceil(60/8));
for(const [x,y,z] of [[1,0,0],[2,1,2],[0,2,4],[1,2,3]]){
 const i=(x*4+y)*5+z;bits[i>>3]|=1<<(i&7);
}
const old=bits.slice();
for(const a of [0,1])for(let k=0;k<shape[a];k++){
 const m=context.doseMaskPlane(bits,shape,a,k);
 for(let i=0;i<shape[1-a];i++)for(let z=0;z<5;z++){
   const p=((a===0?k:i)*4+(a===0?i:k))*5+z;
   assert.equal(m[z*shape[1-a]+i],(bits[p>>3]>>(p&7))&1);
 }
}
assert.deepEqual(bits,old);
assert.throws(()=>context.doseMaskPlane(bits,shape,0,3));
console.log('PASS sampled isodose geometry, saddles, cropped borders and packed GTV planes');
