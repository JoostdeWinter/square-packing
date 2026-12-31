// Reproduce Rust Step 6 root-chart preflight on the translated n=58 witness.
// Usage: node preflight.cjs data58.json
function preflight(w,scale) {
 const S=BigInt(scale), half=S/2n;
 const upper=4n*S, side=8n*S;
 if(w.n!==58||w.side_num!==8||w.side_den!==1||w.coord_denom!==20)throw Error("expects n=58");
 const set=new Set([half]);
 for(const {h_num} of w.segments){
   const h=BigInt(h_num)*S/20n,H=(BigInt(h_num)*S+19n)/20n;
   for(const c of [h-half,h+half,H-half,H+half,side-H-half,side-H+half,side-h-half,side-h+half])
     if(c>=half&&c<=upper)set.add(c);
 }
 const cs=[...set].sort((a,b)=>a<b?-1:1);
 let gap=side;
 for(let i=1;i<cs.length;i++) if(cs[i]-cs[i-1]<gap)gap=cs[i]-cs[i-1];
 const end=cs.at(-1), top=end<upper?upper-end:null;
 let tau=S/128n;
 while((gap<2n*tau||(top!==null&&top<tau))&&tau>4n)tau/=2n;
 const inv=[];
 for(let i=1;i<cs.length;i++)if(cs[i]-tau<cs[i-1]+tau)
   inv.push({prev:String(cs[i-1]),next:String(cs[i]),width:String(cs[i]-cs[i-1]-2n*tau)});
 const charts=1+(cs.length-1)*3+(end===upper?-1:1);
 return {scale:String(S),criticalHeights:cs.length,minGap:String(gap),tau:String(tau),
         tauExact:String(tau)+"/"+String(S),charts,roots:charts*charts,invertedGaps:inv};
}
if(typeof module!=="undefined"){
  module.exports=preflight;
  if(require.main===module){
    const w=JSON.parse(require("node:fs").readFileSync(process.argv[2],"utf8"));
    for(const scale of [2n**40n,5n*(2n**40n)]) console.log(JSON.stringify(preflight(w,scale),null,2));
  }
}

