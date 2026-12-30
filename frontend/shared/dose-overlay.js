'use strict';
// Display only. Coordinates may be nonuniform after cropping or preview sampling.
// Emit no artificial border segments against the unscored part of the CT.
function doseIsoline(field,x,y,level,path){
 const width=x.length;
 if(field.length!==width*y.length)throw Error('等剂量线网格长度无效。');
 if(!(level>0))return;
 for(let j=1;j<y.length;j++)for(let i=1;i<width;i++){
   const k=j*width+i;
   const a=field[k-width-1]-level,b=field[k-width]-level,c=field[k]-level,d=field[k-1]-level;
   if(!Number.isFinite(a)||!Number.isFinite(b)||!Number.isFinite(c)||!Number.isFinite(d))continue;
   const A=a>=0,B=b>=0,C=c>=0,D=d>=0;
   if(A===B&&B===C&&C===D)continue;
   const l=x[i-1],r=x[i],top=y[j-1],bot=y[j],pts=[];
   if(A!==B)pts.push([l+(r-l)*a/(a-b),top]);
   if(B!==C)pts.push([r,top+(bot-top)*b/(b-c)]);
   if(C!==D)pts.push([l+(r-l)*d/(d-c),bot]);
   if(D!==A)pts.push([l,top+(bot-top)*a/(a-d)]);
   function pair(s,t){
     const p=pts[s],q=pts[t];
     if(p[0]===q[0]&&p[1]===q[1])return;
     path.moveTo(p[0],p[1]);path.lineTo(q[0],q[1]);
   }
   if(pts.length===2)pair(0,1);
   else{
     // Bilinear saddle. At its exact zero the two strands meet and cross.
     const determinant=a*c-b*d;
     if(determinant===0){pair(0,2);pair(1,3)}
     else if(determinant>0){pair(0,1);pair(2,3)}
     else {pair(0,3);pair(1,2)}
   }
 }
}

// The packed source is x-major with z contiguous. Extract a native xz/yz
// mask even when the CT intensity preview has fewer columns.
function doseMaskPlane(bits,shape,normal,k){
 if(bits.length!==Math.ceil(shape[0]*shape[1]*shape[2]/8)||![0,1].includes(normal)||
    !Number.isInteger(k)||k<0||k>=shape[normal])throw Error('原始掩膜网格尺寸不匹配。');
 const width=shape[1-normal],depth=shape[2],out=new Uint8Array(width*depth);
 for(let i=0;i<width;i++){
   const offset=(normal===0?k*shape[1]+i:i*shape[1]+k)*depth;
   for(let z=0;z<depth;z++){
     const pos=offset+z;out[z*width+i]=(bits[pos>>3]>>(pos&7))&1;
   }
 }
 return out;
}
