#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 - "$tmp/oldsend.h" <<'PY'
from pathlib import Path
import sys
src=Path("eng.h").read_text()
s=src[src.index("static bool send("):src.index("static bool apart(")]
s=s[:s.index("// Check all neighbouring")]+Path("screening/old.inc").read_text()+s[s.index("cross(Z,cx,cy,m,z.x[p]"):]
Path(sys.argv[1]).write_text(s.replace("static bool send(","static bool oldsend("))
PY
g++ -std=c++17 -O1 -march=native -ffp-contract=off -fno-fast-math -I. -I"$tmp" screening/experiment.cc -o "$tmp/example"
"$tmp/example"
python3 -B screening/witness.py
