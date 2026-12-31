// Lossless Joost #1485 text -> Goregaokar #1526 Rust JSON interchange.
// node convert.cjs data58.txt > data58.json
// Only representation and exact mass are checked here, not geometry coverage.
function convert(text) {
  function check(ok, msg) { if (!ok) throw Error(msg); }
  const lines = text.trim().split(/\r?\n/).map(line => line.trim().split(/\s+/).map(s => {
    check(/^[-+]?\d+$/.test(s), "bad integer");
    const n = Number(s); check(Number.isSafeInteger(n), "integer out of range"); return n;
  }));
  function row(i, n) { check(lines[i]?.length === n, "bad field count on line "+(i+1)); return lines[i]; }
  const [K,U,nh,ns,W] = row(0,5);
  check(K===8 && U===20 && nh===32 && ns===32 && W===67108864,"unexpected n=58 header");
  const heights=row(1,nh), ends=row(2,ns+1), [nr]=row(3,1);
  check(nr===843 && lines.length===nr+5,"unexpected row count");
  check(ends[0]===0 && ends.at(-1)===K*U/2 && ends.slice(1).every((e,i)=>e>ends[i]),"bad ends");
  check(heights.every((h,i)=>h>0 && h<=K*U/2 && (!i||h>heights[i-1])),"bad heights");
  const [n,tn,td] = row(nr+4,3);
  check(n===58 && tn===998015276 && td===1000000000,"unexpected n or threshold");
  let raw=0n;
  const segments=Array.from({length:nr},(_,i)=>{
    const [l,p,w,...f] = row(4+i,17);
    check(l>=0&&l<nh&&p>=0&&p<ns&&w>0&&f.every(x=>Math.abs(x)<=256),"invalid segment "+i);
    const a=ends[p], b=ends[p+1];
    raw+=BigInt(w)*BigInt(b-a);
    return {h_num:heights[l],a_num:a,b_num:b,f_pos:f.slice(0,7),f_neg:f.slice(7,14),weight_num:w};
  });
  const numerator=8n*raw, denom=BigInt(W)*BigInt(U);
  check(numerator*BigInt(td)<BigInt(n)*BigInt(tn)*denom,"mass too high");
  return { witness:{schema:"agentic-math.square-packing.selector-lower-bound.v1",n,side_num:K,side_den:1,
    threshold_num:tn,threshold_den:td,coord_denom:U,weight_denom:W,shift_denom:128,segments}, numerator, denom };
}
if (typeof module !== "undefined") {
  module.exports=convert;
  if (require.main===module) {
    const fs=require("node:fs");
    process.stdout.write(JSON.stringify(convert(fs.readFileSync(process.argv[2],"utf8")).witness,null,2)+"\n");
  }
}

