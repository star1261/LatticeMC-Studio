'use strict';
// Translucent display surfaces use the editor's mm projection. A depth buffer
// prevents back faces from darkening a surface when it rotates. Body and targets
// remain independent layers. Neither depth nor the mesh participates in picking.
const LayoutSurface=(()=>{
  async function unpack(surface,decode){
    if(!surface)return null;
    const [points,normals,faces]=await Promise.all([
      decode(surface.points,Float32Array),decode(surface.normals,Int8Array),decode(surface.faces,Uint32Array)
    ]);
    if(points.length!==normals.length||points.length%3||faces.length%4||
       faces.some(i=>i>=points.length/3))throw Error('三维预览曲面数据不完整。');
    return {points,normals,faces,screen:new Float32Array(points.length/3*5)};
  }
  async function load(scene,decode){
    const [skin,...targets]=await Promise.all([scene.skin,...scene.targets.map(t=>t.surface)].map(
      data=>unpack(data,decode)));
    return new Layer(skin,targets);
  }

  function project(mesh,view,ratio){
    const {points:p,normals:n,screen:v}=mesh;
    const {right:r,down:d,depth:z,ox,oy,scale}=view;
    for(let i=0,j=0;i<p.length;i+=3,j+=5){
      const x=p[i],y=p[i+1],h=p[i+2];
      v[j]=(ox+(x*r[0]+y*r[1]+h*r[2])*scale)*ratio;
      v[j+1]=(oy+(x*d[0]+y*d[1]+h*d[2])*scale)*ratio;
      v[j+2]=x*z[0]+y*z[1]+h*z[2];
      const nx=n[i],ny=n[i+1],nz=n[i+2];
      const dx=(nx*r[0]+ny*r[1]+nz*r[2])/127;
      const dy=(nx*d[0]+ny*d[1]+nz*d[2])/127;
      const dz=(nx*z[0]+ny*z[1]+nz*z[2])/127;
      v[j+3]=Math.max(0,dz*.59-dx*.39-dy*.71);
      v[j+4]=Math.abs(dz);
    }
  }

  function triangle(out,v,i,j,k){
    const {w,h,z,light,facing}=out;
    const x0=v[i],y0=v[i+1],x1=v[j],y1=v[j+1],x2=v[k],y2=v[k+1];
    const x=Math.max(0,Math.ceil(Math.min(x0,x1,x2)-.5)),xm=Math.min(w-1,Math.floor(Math.max(x0,x1,x2)-.5));
    const y=Math.max(0,Math.ceil(Math.min(y0,y1,y2)-.5)),ym=Math.min(h-1,Math.floor(Math.max(y0,y1,y2)-.5));
    if(x>xm||y>ym)return;
    const a=x1-x0,b=y1-y0,c=x2-x0,d=y2-y0,det=a*d-b*c;
    if(Math.abs(det)<1e-8)return;
    const du=d/det,dv=-b/det;
    for(let sy=y;sy<=ym;sy++){
      let u=(d*(x+.5-x0)-c*(sy+.5-y0))/det;
      let t=(a*(sy+.5-y0)-b*(x+.5-x0))/det;
      for(let sx=x,p=sy*w+x;sx<=xm;sx++,p++,u+=du,t+=dv){
        if(u< -1e-5||t< -1e-5||u+t>1.00001)continue;
        const q=1-u-t,depth=v[i+2]*q+v[j+2]*u+v[k+2]*t;
        if(z[p]>=depth)continue;
        z[p]=depth;
        light[p]=v[i+3]*q+v[j+3]*u+v[k+3]*t;
        facing[p]=v[i+4]*q+v[j+4]*u+v[k+4]*t;
      }
    }
  }

  function shade(out,mesh,view,ratio,color,opacity){
    project(mesh,view,ratio);
    const {screen,faces}=mesh;
    const {z,light,facing,w,h,pixels}=out;
    z.fill(-Infinity);
    for(let j=0;j<faces.length;j+=4){
      const a=5*faces[j],b=5*faces[j+1],c=5*faces[j+2],d=5*faces[j+3];
      triangle(out,screen,a,b,c);triangle(out,screen,a,c,d);
    }
    const rgb=[1,3,5].map(i=>parseInt(color.slice(i,i+2),16));
    const dz=8/Math.max(.05,view.scale*ratio);
    for(let i=0,p=0;i<z.length;i++,p+=4){
      if(z[i]===-Infinity)continue;
      const edge=i>=w&&i<w*(h-1)&&i%w>0&&i%w<w-1&&
        (z[i]-z[i-1]>dz||z[i]-z[i+1]>dz||z[i]-z[i-w]>dz||z[i]-z[i+w]>dz);
      const rim=edge?1:Math.max(0,1-facing[i])**2;
      const intensity=.45+.53*light[i]+.36*rim;
      const alpha=Math.min(.95,opacity+rim*.36),under=pixels[p+3]/255*(1-alpha);
      const both=alpha+under;
      for(let ch=0;ch<3;ch++){
        pixels[p+ch]=(rgb[ch]*intensity*alpha+pixels[p+ch]*under)/both;
      }
      pixels[p+3]=both*255;
    }
  }

  class Layer{
    constructor(skin,targets){
      this.skin=skin;this.targets=targets;
      this.cache=document.createElement('canvas');
      this.key='';
    }
    draw(g,view,width,height,body,owner,color,drag,hidden=new Set()){
      const ratio=Math.min(drag ? 0.8 : 1.6,Math.sqrt((drag?140000:450000)/(width*height)));
      const w=Math.max(1,Math.round(width*ratio)),h=Math.max(1,Math.round(height*ratio));
      const key=[...view.right,...view.down,view.ox,view.oy,view.scale,width,height,ratio,body,owner,...hidden].join('/');
      if(this.key!==key){
        const n=w*h;
        if(!this.out||this.out.w!==w||this.out.h!==h){
          this.cache.width=w;this.cache.height=h;
          const image=this.cache.getContext('2d').createImageData(w,h);
          this.out={w,h,image,pixels:image.data,z:new Float32Array(n),light:new Float32Array(n),
            facing:new Float32Array(n)};
        }
        this.out.pixels.fill(0);
        if(body&&this.skin)shade(this.out,this.skin,view,ratio,'#b0cbe0',.27);
        this.targets.forEach((mesh,i)=>{
          if(mesh&&i!==owner&&!hidden.has(i))shade(this.out,mesh,view,ratio,color(i),.33);
        });
        if(this.targets[owner]&&!hidden.has(owner))shade(this.out,this.targets[owner],view,ratio,color(owner),.48);
        this.cache.getContext('2d').putImageData(this.out.image,0,0);
        this.key=key;
      }
      g.drawImage(this.cache,0,0,width,height);
    }
  }
  return {load};
})();
