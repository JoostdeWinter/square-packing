// Independent pointwise check for the translated n=58 table, not a coverage proof.
function probe(w, cases) {
 const gcd=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a;};
 const q=(n,d=1n)=>{ n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g];};
 const sum=([a,b],[c,d])=>q(a*d+b*c,b*d), neg=([a,b])=>[-a,b], sub=(a,b)=>sum(a,neg(b)), mul=([a,b],[c,d])=>q(a*c,b*d), div=([a,b],[c,d])=>q(a*d,b*c);
 const lt=([a,b],[c,d])=>a*d<b*c, abs=a=>lt(a,q(0))?neg(a):a, min=(a,b)=>lt(a,b)?a:b,max=(a,b)=>lt(a,b)?b:a;
 const dot=(a,b)=>sum(mul(a[0],b[0]),mul(a[1],b[1]));
 const rays=[[1,0],[8,1],[4,1],[2,1],[1,1],[1,2],[1,4],[1,8],[0,1]].map(p=>p.map(x=>q(x)));
 const det=(u,v)=>sub(mul(u[0],v[1]),mul(u[1],v[0]));
 const shift=(d,S)=>{
   if(!d[0][0]||!d[1][0])return q(0);
   if(d[1][0]<0n)return neg(shift(d.map(neg),S));
   const f=d[0][0]<0n?S.fn:S.fp, v=[abs(d[0]),d[1]];
   for(let j=0;j<8;j++){
     const l=det(v,rays[j+1]), r=det(rays[j],v);
     if(l[0]>=0n&&r[0]>=0n)return div(sum(mul(l,f[j]),mul(r,f[j+1])),det(rays[j],rays[j+1]));
   } throw Error("cone");
 };
 const rows=w.segments.map(s=>({h:q(s.h_num,w.coord_denom),a:q(s.a_num,w.coord_denom),b:q(s.b_num,w.coord_denom),
   wt:q(s.weight_num,w.weight_denom),fp:[q(0),...s.f_pos.map(x=>q(x,w.shift_denom)),q(0)],fn:[q(0),...s.f_neg.map(x=>q(x,w.shift_denom)),q(0)]}));
 const side=q(w.side_num,w.side_den), half=q(1,2), threshold=q(w.threshold_num,w.threshold_den);
 function claim([x,y,s]) {
   const d=sum(q(1),mul(s,s)), c=div(sub(q(1),mul(s,s)),d), sn=div(mul(q(2),s),d);
   const R=mul(half,sum(c,sn));
   if([x,y].some(u=>lt(u,R)||lt(mul(side,half),u)))throw Error("tile outside quarter");
   let mass=q(0);
   for(const swap of [false,true])for(const fx of [false,true])for(const fy of [false,true]){
     const transform=([a,b])=>{if(swap)[a,b]=[b,a];return [fx?neg(a):a, fy?neg(b):b];};
     const center=transform([x,y]).map((v,i)=>(i?fy:fx)?sum(side,v):v);
     const N=transform([c,sn]), M=transform([neg(sn),c]);
     const dirs=[...rays,...rays.slice(1,-1).map(([v,u])=>[neg(v),u]),N,M];
     const widths=dirs.map(v=>mul(half,sum(abs(dot(v,N)),abs(dot(v,M)))));
     for(const row of rows){
       if(lt(R,abs(sub(row.h,center[1]))))continue;
       let lo=row.a,hi=row.b;
       for(let j=0;j<dirs.length;j++){
         const v=dirs[j];if(!v[0][0])continue;
         const z=sub(sub(dot(v,center),mul(row.h,v[1])),shift(v,row));
         const A=div(sub(z,widths[j]),v[0]),B=div(sum(z,widths[j]),v[0]);
         lo=max(lo,min(A,B));hi=min(hi,max(A,B));
         if(!lt(lo,hi))break;
       }
       if(lt(lo,hi))mass=sum(mass,mul(sub(hi,lo),row.wt));
     }
   }
   return {mass:mass.map(String),decimal:Number(mass[0])/Number(mass[1]),pass:!lt(mass,threshold)};
 }
 return cases.map(([x,y,a,b])=>{
   const s=q(a,b), R=div(sum(sub(q(1),mul(s,s)),mul(q(2),s)),mul(q(2),sum(q(1),mul(s,s))));
   return claim([x===null?R:q(x,20),y===null?R:q(y,20),s]);
 });
}
if (typeof module!=="undefined") module.exports=probe;

if(require.main===module){const w=JSON.parse(require('node:fs').readFileSync(process.argv[2],'utf8'));const c=[];for(const [a,b] of [[1,1<<23],[1,256],[1,32],[1,8],[1,4],[2,5]])for(const [x,y] of [[null,null],[null,42],[30,75],[80,80]])c.push([x,y,a,b]);console.log(JSON.stringify(probe(w,c).map((out,i)=>({case:c[i],...out})),null,2));}

