'use strict';
// Node.js 18+, standard library only. The checks are finite and independent
// of the LaTeX source. Exponents use rational arithmetic, volumes use doubles.
const assert = require('node:assert/strict');
let checks=0;
function gcd(a,b) { while(b) [a,b]=[b,a%b]; return a<0n?-a:a; }
class Fraction {
  constructor(n,d=1n) {
    n=BigInt(n);d=BigInt(d);
    if(!d)throw new Error('division by zero');
    if(d<0n){d=-d;n=-n;}
    const g=gcd(n,d);this.n=n/g;this.d=d/g;
  }
  plus(x){x=F(x);return F(this.n*x.d+x.n*this.d,this.d*x.d);}
  times(x){x=F(x);return F(this.n*x.n,this.d*x.d);}
  minus(x){return this.plus(F(x).times(-1));}
  div(x){x=F(x);return F(this.n*x.d,this.d*x.n);}
}
function F(n,d=1){return n instanceof Fraction?n:new Fraction(n,d);}
function eq(x,y){x=F(x);y=F(y); assert.equal(x.n*y.d,x.d*y.n);++checks;}
function pos(x){assert.ok(F(x).n>0n);++checks;}
for(let d=2;d<=256;d++){
  const rho=F(d-2,d), sigma=F(d-2,2), beta=F((d-2)*(d-1),d);
  eq(beta.plus(1).minus(F(2,d)), d-2);
  eq(sigma.plus(1),F(d,2));
  if(d>=3) {
    // Powers of tau and Y in the two sectional counts at their balance.
    for(const [l,y] of [[1,0],[0,1],[3,-4],[7,-6],[11,-9]]){
      const X=F(2*l,d).plus(rho.times(y));
      eq(F(l).minus(X),X.times(d).minus(l).minus((d-1)*y).times(rho));
      eq(F(l).minus(X),rho.times(l-y));
    }
    eq(2*d-4,rho.times(2*d));
  }
  if(d===3)pos(F(1).minus(rho.times(2)));
  if(d===4)eq(rho.times(2),1);
  if(d<5)continue;
  const nu=F(d,2*(d-2)*(d-1)),om=F(d-4,2*d);
  pos(rho.times(2).minus(1));
  pos(F(d-2,d-1).minus(F(d-1,d+1)));
  pos(F(d*(d-1),d+1).minus(F(d-2,d-1)));
  // Test independent directions in the exponent plane of T and log(1/T).
  for(const [t,e] of [[1,0],[0,1],[2,-1],[4,-9],[9,5]]){
    const h=F(2*t,d),delta=F(-e).div(beta),a=h.div(2).plus(F(e,d-2));
    eq(delta.times(d-1).plus(a.times(d)),t);
    eq(delta.times(beta).plus(a.times(d-2)),h.times(sigma));
    eq(delta.times(beta).plus(e),0);
    const goal=om.times(-t).minus(nu.times(e));
    // Packing of the positive tests times the captured fraction of one fine cap.
    eq(h.times(sigma).times(-1).plus(h.minus(a).times(F(d,2))).minus(delta.times(sigma)),goal);
    // Independently solve the two upper-bound balances.
    const l=F(-t,2).plus(nu.times(e)),W=l.times(F(2,d)).plus(F(e,d-1));
    eq(l.times(rho.times(2).minus(1).plus(F(2,d))).minus(W),goal);
    eq(W.times(d-2).minus(l).minus(e),goal);
    eq(rho.times(-t).minus(l),goal);
  }
}
for(let k=0;k<=90;k++){
  let n=0;
  for(let r=0;r<=k;r++)for(let u=0;u<=k;u++)if(r+u<=k)++n;
  eq(n,F((k+1)*(k+2),2));
}
// Gaussian quadrature on [0,1]. The roots are obtained by Newton's method.
function rule(n){
  const out=[];
  for(let k=1;k<=n;k++){
    let x=Math.cos(Math.PI*(k-.25)/(n+.5)),d;
    for(let it=0;it<20;it++){
      let a=1,b=x;
      for(let m=2;m<=n;m++)[a,b]=[b,((2*m-1)*x*b-(m-1)*a)/m];
      d=n*(x*b-a)/(x*x-1);
      x-=b/d;
      if(Math.abs(b/d)<2e-16) break;
    }
    out.push([(1+x)/2,1/((1-x*x)*d*d)]);
  }
  return (f,a=0,b=1)=>out.reduce((sum,[x,w])=>sum+w*f(a+(b-a)*x),0)*(b-a);
}
const Q=rule(160),P=rule(96);
function integrals(d,h,R,U,delta){
  const s=(d-2)/2,b=h/2**18,k=2**-10,w=b/4096;
  // Pole directions e1 and -e1. Write v=(p(z)+u1+z)/w.
  // After dropping the common disk factor, the density in z,v is
  // v^s(2b+2 delta z-w v)^s. The two height bounds are affine in v.
  const z0=(k*h/R-3*b)/(3+delta+k*h/R**2),z1=w/(3+delta+k*h/R**2);
  assert.ok(z0>0&&z0+z1<U);
  const split=(U-z0)/(U+z1);
  const zCross=U*(z0+z1)/(U+z1);
  function primitive(v,z){
    const a=2*b-w*v,c=2*delta*z;
    const phi=c===0?1:-Math.expm1(-(s+1)*Math.log1p(c/a))*(a+c)/((s+1)*c);
    return z*(v*(a+c))**s*phi;
  }
  // Integrate first in z exactly. Substitute v=y^2 for the outer quadrature.
  const total1=Q(y=>2*y*primitive(y*y,U*(1-y*y)));
  const part1=Q(y=>2*y*primitive(y*y,z0+z1*y*y),0,Math.sqrt(split))
             +Q(y=>2*y*primitive(y*y,U*(1-y*y)),Math.sqrt(split),1);
  // Reverse the order, with direct quadrature over transverse disk sections.
  function slice(z,lo=0){
    return P(y=>2*y*(y*y*(2*b+2*delta*z-w*y*y))**s,
             Math.sqrt(lo),Math.sqrt(Math.max(lo,1-z/U)));
  }
  // Split the z-axis geometrically at the radius transition b/delta.
  function to(Z){
    let a=0,sum=0;
    for(let r=Math.min(Z,b/delta);;r=Math.min(Z,4*r)){
      sum+=P(y=>2*y*(r-a)*slice(r-(r-a)*y*y));
      if(r===Z)return sum;
      a=r;
    }
  }
  const total2=to(U);
  const part2=to(z0)+P(v=>z1*slice(z0+z1*v,v),0,split);
  const err=Math.max(Math.abs(total1/total2-1),Math.abs(part1/part2-1));
  assert.ok(part1>0&&part1<total1&&err<3e-9);
  const scale=d===4?(h/(R*U))**(d/2):(h/U)**(d/2)*delta**(-s);
  return {d,h,R,U,delta,fraction:part1/total1,fractionOverScale:part1/total1/scale,relativeDiscrepancy:err};
}
const volumeChecks=[];
for(const h of [2**-80,2**-108]){
  for(const d of [4,5,6,7,8]){
    for(const R of (d===4?[2**-10,2**-13]:[2**-10])){
      const delta=d===4?1e-5:1e-5*(-d/2*Math.log(h))**(-d/((d-2)*(d-1)));
      const U=Math.sqrt(h)*(d===4?16:(-d/2*Math.log(h))**(1/(d-2)))/4;
      volumeChecks.push(integrals(d,h,R,U,delta));
    }
  }
}
console.log(JSON.stringify({exactRationalChecks:checks,volumeChecks,
 maximumRelativeDiscrepancy:Math.max(...volumeChecks.map(a=>a.relativeDiscrepancy))},null,2));

