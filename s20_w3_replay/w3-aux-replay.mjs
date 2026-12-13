// W3 independent auxiliary-cover replay. Node 20+, no dependencies.
// Usage: node w3-aux-replay.mjs /path/to/97eaa74/s20_proof/data
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { createHash } from 'node:crypto';
import assert from 'node:assert/strict';
const specs = [
 ['moves.txt','b91b80db0740b1080eb55fab0374384288badd4c'],
 ['racks6.txt','f2b0359bd9a0929c581e7a02e519ed8e6873253d'],
 ['racks14.txt','5a6683548b34ac8f7f99a75bee6368552f5ee269'],
 ['racks50.txt','a9dd1b27a1e16d67c6b30f8d86c34288085240b3'],
 ['racks500.txt','12fa45bb420b5ab8010b43e5e2eda476e9701733']
];
const input = specs.map(([name,sha])=>{
 const raw = readFileSync(join(process.argv[2],name));
 assert.equal(createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex'),sha);
 return raw.toString().trim().split(/\n/).map(x=>x.trim().split(/\s+/).map(Number));
});
const base=input[0].slice(1).map(z=>z.slice(0,2)), sets=[base];
input[0].slice(1).forEach((z,i)=>{
 assert.equal(z.length,3+2*z[2]);
 for(let j=3;j<z.length;j+=2)sets.push(base.map((p,k)=>i===k?[z[j],z[j+1]]:p));
});
assert.equal(sets.length,69);
for(const a of input.slice(1)){
 assert.equal(a.length,1+a[0][1]);
 for(const z of a.slice(1)){assert.equal(z.length,1+2*z[0]);sets.push(Array.from({length:z[0]},(_,j)=>[z[1+2*j],z[2+2*j]]));}
}
assert.equal(sets.length,141);
const midpoint=(()=>{
const Q=10n**15n,G=1n<<20n,U=5n*Q;
const floor=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y),ceil=(x,y)=>-floor(-x,y);
const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
function cs(t,q){return [q*q-t*t,2n*t*q,q*q+t*t]}
function edge(t){let [c,s,d]=cs(t,G);return floor((c+s)*Q,2n*d);}
function good(points,lo,hi){
 let [c,s,d]=cs(BigInt(lo+hi),2n*G),h=floor(Q*G,2n*(G+BigInt(hi-lo)));
 let w=min(edge(BigInt(lo)),edge(BigInt(hi)));
 if(s===0n||c===0n)return false;
 const boundaries=[
  floor(w*(c+s),d),ceil((U-w)*(c+s),d),
  floor(((U-w)*c+w*s),d),ceil(((U-w)*c+w*s),d),
  floor((w*c+(U-w)*s),d),ceil((w*c+(U-w)*s),d)
 ];
 let x0=boundaries[0],x1=boundaries[1],joints=boundaries.slice();
 const rects=points.map(([x,y])=>{let xx=c*x+s*y,yy=-s*x+c*y,r=[ceil(xx,d)-h,floor(xx,d)+h,ceil(yy,d)-h,floor(yy,d)+h];if(r[0]>x0&&r[0]<x1)joints.push(r[0]);if(r[1]>x0&&r[1]<x1)joints.push(r[1]);return r;});
 joints.sort((a,b)=>a<b?-1:a>b?1:0);
 rects.sort((a,b)=>a[2]<b[2]?-1:a[2]>b[2]?1:0);
 for(let i=1;i<joints.length;i++){
  const a=joints[i-1],b=joints[i];if(a===b)continue;
  const L=max(floor(c*a-(U-w)*d,s),floor(w*d-s*b,c));
  const H=min(ceil(c*b-w*d,s),ceil((U-w)*d-s*a,c));if(H<L)continue;
  let m=L, seen=false;
  for(let [x,z,y,t] of rects)if(x<=a&&b<=z&&t>=m){
   if(y>m)break;m=t;seen=true;if(m>=H)break;
  }
  if(!seen||m<H)return false;
 }
 return true;
}
function run(set,step=0){
 const pts=set.map(z=>z.map(v=>BigInt(v)*10n**9n));const queue=[[step,2**20-step]],remaining=[];let tests=0,passed=0;
 while(queue.length){const [l,h]=queue.pop();tests++;if(good(pts,l,h)){passed++;continue;}if(h-l<=1){remaining.push([l,h]);continue;}const m=(l+h)>>1;queue.push([m,h],[l,m]);if(tests>60000)return {tests,passed,remaining:[[-1,-1]]};}
 return {tests,passed,remaining};
}
return run;})();
const end=(()=>{
const G=1n<<20n,U=5000000n,R=500000n;
const lt=(a,b)=>a<b?-1:a>b?1:0,fac=[1n,1n,2n,6n,24n,120n,720n,5040n,40320n];
const bin=(n,k)=>fac[n]/(fac[k]*fac[n-k]);
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n));
const scale=(a,k)=>a.map(v=>v*k), sub=(a,b)=>add(a,scale(b,-1n));
const mul=(a,b)=>{let r=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]+=a[i]*b[j];return r;};
const C=[1n,0n,-1n], S=[0n,2n], D=[1n,0n,1n], W=scale(add(C,S),R), E=sub(scale(D,U),W), J=mul(D,D);
function point(x,y,m){return add(mul(x,C),mul(y,m));}
const u0=point(W,W,S), u1=point(E,E,S), xlow=point(E,W,S), xtop=point(W,E,S);
function make(set){return set.map(([x,y])=>{x=BigInt(x);y=BigInt(y);let a=add(scale(C,x),scale(S,y)),b=add(scale(S,-x),scale(C,y)),d=scale(D,R);return [sub(a,d),add(a,d),sub(b,d),add(b,d)].map(z=>mul(z,D));});}
function trial(rects,a,b){
 a=BigInt(a);b=BigInt(b);let k=b-a,m=a+b,T=2n*G;
 const ap=Array.from({length:8},(_,i)=>a**BigInt(i)),bp=Array.from({length:8},(_,i)=>k**BigInt(i)),gp=Array.from({length:8},(_,i)=>G**BigInt(i)),mp=Array.from({length:8},(_,i)=>m**BigInt(i)),tp=Array.from({length:8},(_,i)=>T**BigInt(i));
 function ev(p){let c=0n;for(let i=0;i<p.length;i++)c+=p[i]*mp[i]*tp[7-i];return c;}
 function ok(p){
  let n=p.length-1;while(n>0&&p[n]===0n)n--;if(n===0)return p[0]>=0n;
  let c=Array(n+1).fill(0n);for(let i=0;i<=n;i++)for(let j=0;j<=i;j++)c[j]+=p[i]*bin(i,j)*ap[i-j]*bp[j]*gp[n-i];
  for(let i=0;i<=n;i++){let z=0n;for(let j=0;j<=i;j++)z+=c[j]*bin(i,j)*(fac[n]/bin(n,j));if(z<0n)return false;}return true;
 }
 const list=rects.map(p=>({p,q:p.map(ev)})).sort((a,b)=>lt(a.q[2],b.q[2]));
 const cuts=[u0,u1,xlow,xtop,...rects.flatMap(p=>p.slice(0,2))].map(p=>({p,n:ev(p)})).sort((a,b)=>lt(a.n,b.n));
 for(let z=1;z<cuts.length;z++){let d=sub(cuts[z].p,cuts[z-1].p);if((cuts[z].n===cuts[z-1].n&&d.some(x=>x!==0n))||!ok(d))return "order";}
 const mn=ev(u0),mx=ev(u1),ll=ev(xlow),hh=ev(xtop), c=ev(C),s=ev(S);
 for(let z=1;z<cuts.length;z++){
  let h=cuts[z],l=cuts[z-1];if(l.n<mn||h.n>mx||l.n===h.n)continue;
  const [P,A,av]=h.n<=ll?[sub(mul(W,J),mul(S,h.p)),C,c]:[sub(mul(C,l.p),mul(E,J)),S,s];
  const [Q,B,bv]=h.n<=hh?[sub(mul(C,h.p),mul(W,J)),S,s]:[sub(mul(E,J),mul(S,l.p)),C,c];
  const p=ev(P)*tp[7],q=ev(Q)*tp[7];
  let edge=null,n=null;
  for(let v of list)if(v.q[0]<=l.n&&v.q[1]>=h.n){
    if(edge===null){if(v.q[2]*av>p)break;if(v.q[3]*av<p)continue;if(!ok(sub(P,mul(v.p[2],A)))||!ok(sub(mul(v.p[3],A),P)))continue;edge=v.p[3];n=v.q[3];}
    else if(v.q[3]>n&&v.q[2]<=n&&ok(sub(edge,v.p[2]))&&ok(sub(v.p[3],edge))){edge=v.p[3];n=v.q[3];}
    if(edge!==null&&n*bv>=q&&ok(sub(mul(edge,B),Q)))break;
  }
  if(edge===null||n*bv<q||!ok(sub(mul(edge,B),Q)))return "cover";
 }
 return "ok";
}
function near(set,lim=4096){
 const rects=make(set), q=[[0,lim]],bad=[];let passes=0,total=0;
 while(q.length){let [a,b]=q.pop(),r=trial(rects,a,b);total++;if(r==="ok"){passes++;continue;}if(b-a<=1){bad.push([a,b,r]);continue;}let m=(a+b)>>1;q.push([m,b],[a,m]);if(total>10000)return {total,bad:[[-1,-1,r]],passes};}
 return {total,bad,passes};
}
return {near,trial,make};})();
let m=0,n=0;
for(let i=0;i<sets.length;i++){
 const set=sets[i], mid=midpoint(set,4096);
 assert.equal(mid.remaining.length,0,'midpoint set '+i);
 m+=mid.passed;n+=mid.tests;
 const ends=[end.near(set,4096),end.near(set.map(([x,y])=>[y,x]),2053)];
 for(const e of ends){assert.equal(e.bad.length,0,'endpoint set '+i);assert.equal(e.passes,1);}
}
assert.equal(m,129426);assert.equal(n,258711);
for(let i=0;i<base.length;i++)
 assert.notEqual(end.trial(end.make(base.filter((_,k)=>k!==i)),0,1),'ok');
console.log({sets:sets.length,midpointSlabs:m,intervalTests:n,endpointIntervals:282,deletionControls:22});

