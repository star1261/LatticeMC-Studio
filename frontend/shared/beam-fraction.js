'use strict';
// Directional measure of the two opposite cones through a circular pencil
// beam. This is the probability of geometric intersection, never a dose.
(()=>{
const pi=Math.PI,turn=2*pi,rad=pi/180;
const unit=x=>x<0?0:x>1?1:x;
const dot=(v,x,y,z)=>v[0]*x+v[1]*y+v[2]*z;
// Intersection of two unit-sphere caps, divided by 2π. h and k are
// cosines of their half angles, mu the cosine between their axes. The
// boundary arcs subtend 2A and 2B, the corner turning angle is C.
function lens(h,b,k,t,mass,mu){
  if(mu===1)return h>k?1-h:mass;
  if(mu<=h*k-b*t)return 0;
  if(mu>=h*k+b*t)return h>k?1-h:mass;
  // The same spherical-triangle determinant gives all three sines.
  // Use atan2 for tangencies, where three independent acos operations
  // can introduce spurious positive slivers next to a zero-weight band.
  const q=mu-h*k;
  const det=Math.sqrt(Math.max(0,(b*t-q)*(b*t+q)));
  const A=Math.atan2(det,k-h*mu),B=Math.atan2(det,h-k*mu);
  return Math.max(0,(Math.atan2(det,-q)-h*A-k*B)/pi);
}
function cap(s,k,t,mass,mu){
  if(s===0)return mass;
  const h=Math.abs(s),b=Math.sqrt((1-h)*(1+h));
  const f=lens(h,b,k,t,mass,mu)+lens(h,b,k,t,mass,-mu);
  return s<0?2*mass-f:f;
}
// Length of a directed sector overlapping cos(az-centre)>=limit, in
// radians. Reverse sweeps visit the same interval in the opposite order.
function length(centre,limit,from,width){
  if(limit>=1)return 0;
  if(limit<=-1)return width;
  const r=Math.acos(limit);
  if(width===turn)return 2*r;
  const c=((centre-from)%turn+turn)%turn;
  return Math.max(0,Math.min(width,c+r)-Math.max(0,c-r))+
    Math.max(0,Math.min(width,c+r-turn))+Math.max(0,width-(c-r+turn));
}
function fixed(arc,x,y,z,h,limit,sine){
  const {basis,start,span}=arc;
  const a=dot(basis.a,x,y,z),b=dot(basis.b,x,y,z),v=h*sine;
  const scale=Math.sqrt((a*a+b*b)*(1-sine)*(1+sine));
  if(scale<1e-14)return Math.abs(v)>=limit?1:0;
  const centre=Math.atan2(a,b),from=Math.min(start,start+span)*rad,width=Math.abs(span)*rad;
  return unit((length(centre,(limit-v)/scale,from,width)+
               length(centre+pi,(limit+v)/scale,from,width))/width);
}
function fraction(arc,x,y,z,r2,d2=x*x+y*y+z*z){
  if(d2<=r2)return 1;
  const {low,high,basis}=arc,h=dot(basis.n,x,y,z);
  const full=Math.abs(arc.span)===360;
  if(full&&low===0&&high===0){
    const h2=h*h;
    return h2>=r2?0:2/pi*Math.asin(Math.sqrt(unit((r2-h2)/(d2-h2))));
  }
  if(low===high)return fixed(arc,x,y,z,h,Math.sqrt(d2-r2),low);
  if(!full)throw Error('有限仰角的部分弧需角度积分。');
  const t2=r2/d2,k=Math.sqrt(1-t2),mass=t2/(1+k);
  if(low===-1&&high===1)return mass;
  const mu=Math.min(1,Math.abs(h)/Math.sqrt(d2)),spread=high-low;
  const t=Math.sqrt(t2),m=Math.sqrt(1-mu*mu);
  if(spread<1e-7)return fixed(arc,x,y,z,h,Math.sqrt(d2-r2),(low+high)*.5);
  if(low===-high){
    if(mu*k-m*t>=high)return 0;
    if(mu<k&&mu*k+m*t<=high)return unit(mass/high);
  }
  return unit((cap(low,k,t,mass,mu)-cap(high,k,t,mass,mu))/spread);
}
window.BeamFraction={fraction};
})();
