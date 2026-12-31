#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
# Pass an available checkout of the public verifier at the source pin.
root=$(realpath "${1:?supply Manishearth/agentic-math checkout at pin 28c6d3c7}")
threads="${2:-4}"
printf '%s\n' '2d57a0ef96e48f5a33843481b0e3bd1a10132bf9902d2a1bb2d788a38d9937c9  data58.txt' | (cd ..; sha256sum -c)
(cd "$root"; sha256sum -c squares/lower/n57/SHA256SUMS)
node convert.cjs ../data58.txt > data58.json
printf '%s\n' 'b411a09ba23a81dc87d845d2d7522b4cd9a201b5bcc57e2ed8cbb2282b2a6994  data58.json' | sha256sum -c
node chart-preflight.cjs data58.json > preflight.jsons
node - <<'JS'
const fs=require('fs');const w=require('./data58.json');const v=require('./probes.cjs')(w,[[null,null,1,256]])[0]; const [a,b]=v.mass.map(BigInt); if(a*1000n>=1001n*b)throw Error('control mass too high'); console.log('Exact negative control claim mass:',v.mass.join('/'));
w.threshold_num=1001;w.threshold_den=1000;fs.writeFileSync('negative58.json',JSON.stringify(w)+'\n');
JS
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
here="$PWD"
cp -r "$root/squares/rust/selector-verify/"{src,Cargo.toml,Cargo.lock} "$work/"
python3 - "$work" <<'PY'
from pathlib import Path
import sys
p=Path(sys.argv[1])/'src'/'fixed.rs'
s=p.read_text()
for old,new in (('1i128 << SHIFT','5i128 << SHIFT'),('1u128 << SHIFT','5u128 << SHIFT')):
    assert s.count(old)==1
    s=s.replace(old,new)
p.write_text(s)
p=p.with_name('main.rs')
p.write_text(p.read_text().replace('SCALE = 2^40 = {SCALE}','SCALE = {SCALE}'))
PY
(
  cd "$work"
  patch -p1 < "$here/tight-wall.patch"
  cargo test --release --locked
  cargo build --release --locked
  ./target/release/selector-verify verify "$root/squares/lower/n57/witness.json" --threads "$threads" |& tee "$here/run57.log"
  SELECTOR_N58_TIGHT_WALL=1 ./target/release/selector-verify verify "$here/data58.json" --threads "$threads" |& tee "$here/run58.log"
  set +e
  ./target/release/selector-verify verify "$here/negative58.json" --threads "$threads" |& tee "$here/control58.log"
  result=${PIPESTATUS[0]}
  test "$result" = 1 && grep -q '^\[1/2\] Exact BigRational Mass Check: PASS' "$here/control58.log"
)
