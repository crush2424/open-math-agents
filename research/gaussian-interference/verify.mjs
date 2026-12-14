// Exact arithmetic checks for the Gaussian interference note. Run with Node.js.
// All calculations are BigInt or reduced rationals. No external dependencies.
// This checks the algebra, not the probabilistic or coding arguments.
"use strict";
function check(b, why) { if (!b) throw new Error(why); }
function gcd(a,b) { while (b!==0n) [a,b]=[b,a%b]; return a<0n ? -a : a; }
function Q(n,d=1n) {
  if (Array.isArray(n)) return n;
  n=BigInt(n); d=BigInt(d); check(d!==0n,"zero denominator");
  if (d<0n) {n=-n; d=-d;}
  const h=gcd(n,d); return [n/h,d/h];
}
function add(...a) {return a.map(x=>Q(x)).reduce(([p,q],[r,s])=>Q(p*s+q*r,q*s),Q(0));}
function mul(...a) {return a.map(x=>Q(x)).reduce(([p,q],[r,s])=>Q(p*r,q*s),Q(1));}
function sub(a,b) {return add(a,mul(-1,b));}
function div(a,b) {const [p,q]=Q(b); return mul(a,Q(q,p));}
function sq(a) {return mul(a,a);}
function eq(a,b) {return sub(a,b)[0]===0n;}
function pos(a) {return Q(a)[0]>0n;}
function poly(A,z) {return A.reduceRight((s,a)=>add(a,mul(z,s)),Q(0));}
const p=Q(29,5), c=Q(20,3);
function alpha(v) {return div(mul(sub(v,1),add(80,mul(12,sub(v,4)))),mul(15,sub(v,4)));}
const a=alpha(p);
check(eq(a,Q(4064,225)),"endpoint");
const moment=add(1,mul(-1,sq(p)),mul(2,sub(p,1),a));
check(eq(moment,Q(52784,375)) && pos(sub(144,moment)),"tangent");

// Check the cleared bivariate identity by interpolation directly from the
// rational functions. Degrees at most (9,4) require 10 x 5 evaluations.
// Evaluation at r>2 is used ONLY to prove a polynomial identity.
const coeffs=[
  [3302400,783360,-211680,-48600],
  [552960000,414720000,71577600,16829440,10606464,122400,-775008,-99144],
  [2949120000,3072000000,1112883200,183214080,29544448,4611840,-1363392,-568512,-50544]
];
for(const col of coeffs) {
  let bound=BigInt(col[0]);
  for(let j=1;j<col.length;j++) if(col[j]<0) bound+=BigInt(col[j])*2n**BigInt(j);
  check(bound>0n,"polynomial sign");
  console.log("Lower bound on [0,2]: "+bound);
}
for(let r=1;r<=10;r++) for(let z=0;z<=4;z++) {
  const v=add(r,4), B=add(80,mul(12,r)), V=mul(r,sub(mul(30,v),B),B);
  const k=div(mul(2,sub(sq(B),mul(1200,v))),V);
  const av=alpha(v), A=add(1,mul(av,z)), C=add(1,mul(v,z)), D=add(1,mul(2,v,z));
  // Use x=vz/(1+vz) in the original posterior inequality.
  const x=div(mul(v,z),C);
  const f=mul(sub(1,x),sub(div(v,add(1,x)),add(1,x)));
  const H=div(sub(v,1),A);
  // Differentiate alpha=(v-1)(80+12(v-4))/(15(v-4)) from scratch.
  const da=div(sub(mul(r,add(B,mul(12,sub(v,1)))),mul(B,sub(v,1))),mul(15,sq(r)));
  const dH=div(sub(A,mul(sub(v,1),da,z)),sq(A));
  const left=mul(add(div(1,C),mul(-1,dH),mul(k,sub(f,H))),V,sq(mul(15,r)),sq(A),sq(C),D);
  const right=poly([0,mul(r,r,r,poly(coeffs[0],r)),poly(coeffs[1],r),poly(coeffs[2],r)],z);
  check(eq(left,right),"bivariate interpolation");
}

// Degree at most four after clearing F'(x). Use the four log derivative
// terms directly. Checking five distinct x values proves the identity.
const A=Q(5273,7500), B=Q(-2168194,703125), C=Q(62884904,10546875);
for (let x=0;x<=4;x++) {
  const u=add(1,x), w=add(1,mul(4,x)), d=add(1,mul(div(p,c),x)), e=add(1,mul(div(a,c),x));
  const deriv=add(div(sub(p,1),sq(e)),div(c,u),div(mul(-1,p),d),
                  mul(div(sub(c,1),3),sub(div(1,u),div(4,w))));
  check(eq(mul(deriv,u,w,d,sq(e)),poly([0,A,B,C],x)),"secant interpolation");
}
const discr=sub(sq(B),mul(4,A,C));
check(pos(A) && pos(C) && pos(mul(-1,discr)),"secant sign");
console.log("Discriminant: "+discr.join("/"));

// Channel constants in nats. b is an amplitude.
const g=Q(1,4), P=Q(10), N=add(1,P), theta=Q(13,60), beta=Q(1,3);
const t=div(add(mul(sub(1,theta),g),theta),N);
check(eq(t,Q(3,80)) && eq(div(g,t),c),"observation strength");
const lambda=div(sub(g,t),sub(1,g));
check(eq(lambda,Q(17,60)) && eq(add(theta,lambda),Q(1,2)),"entropy weights");
const upper=mul(sub(1,beta),theta,div(P,N));
const dq=div(2,sub(1,g));
const lower=add(mul(beta,div(sub(1,g),2),dq),mul(sub(beta,1),div(mul(g,P),mul(2,N)),dq));
check(eq(upper,lower) && eq(upper,Q(13,99)),"right derivative");
check(eq(div(mul(g,P),sub(N,g)),Q(10,43)),"supporting weight");
console.log("Right derivative: "+upper.join("/")+" nat per use.");

// A separate, positive gap at b^2=5/4. Keep all logarithms together
// so that only one small series with a positive remainder is needed.
{
  const L1=Q(45,4), L2=Q(29,2), w=Q(1,6), P0=Q(18605,144);
  const u=add(div(mul(sub(1,w),g),L1),div(w,L2)), b=div(g,u);
  check(eq(u,Q(47,1566)) && eq(b,Q(783,94)), "finite strengths");
  const j=(k,z)=>add(1,mul(k,z));
  function cubic(z) {
    const x=j(b,z), y=j(mul(4,b),z), v=j(p,z), h=j(a,z);
    const df=add(div(sub(div(mul(4,b),y),div(b,x)),3),div(p,v),
                 div(mul(-1,b),x),div(sub(1,p),sq(h)));
    return mul(df,x,y,v,sq(h));
  }
  // Evaluate at 0, 1, -1 and 2 to reconstruct the cubic.
  const d0=cubic(0), d2=sub(div(add(cubic(1),cubic(-1)),2),d0);
  const odd=div(sub(cubic(1),cubic(-1)),2);
  const d3=div(sub(cubic(2),add(d0,mul(2,odd),mul(4,d2))),6),d1=sub(odd,d3);
  check(pos(d0)&&[d1,d2,d3].every(x=>x[0]<0n),"unique positive maximizer");
  const x=Q(1238785,100000000), y=Q(1238786,100000000);
  check(pos(cubic(x)) && cubic(y)[0]<0n,"root bracket");
  function power(a,n) {let s=Q(1); for(let i=0;i<n;i++)s=mul(s,a); return s;}
  const R=mul(sq(div(j(mul(4,b),y),j(b,y))),power(div(j(p,x),j(b,x)),6),
              power(L1,5),L2,div(1,power(P0,3)));
  const z=div(sub(R,1),add(R,1));
  check(pos(z)&&pos(sub(Q(1,3),z)),"log series domain");
  let up=Q(0);
  for(let i=1;i<16;i+=2)up=add(up,div(mul(2,power(z,i)),i));
  up=add(up,div(mul(2,power(z,17)),mul(17,sub(1,sq(z)))));
  const gap=sub(div(up,6),add(u,div(mul(sub(p,1),x),j(a,x))));
  check(pos(sub(Q(701,100000),gap)),"fixed-gain gap");
  console.log("Fixed-gain upper gap is strictly below 0.00701 nat per use.");
}
