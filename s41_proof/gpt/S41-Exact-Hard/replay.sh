#!/usr/bin/env bash
# Full, single-process plan replay. Run audit.py for the shorter record check.
set -euo pipefail
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
tmp=$(mktemp -d)
tmp=$(cd -- "$tmp" && pwd -P)
trap 'rm -rf -- "$tmp"' EXIT
compiler=${CXX:-g++}
flags=(-std=c++17 -O3 -march=native -ffp-contract=off -fno-fast-math)
mkdir "$tmp/data" "$tmp/trees"
cd "$here"
python3 -B grid_bounds.py
# Reject a malformed plan or unbound certificate before starting the long run.
python3 -B - <<'PY'
import audit
plan = audit.read_plan(audit.setup())
leaves = audit.trace(plan)
audit.extensions(leaves)
print('Plan and certificate ledger checked.')
PY

"$compiler" "${flags[@]}" "$here/joint.cc" -o "$tmp/joint"
"$compiler" "${flags[@]}" "$here/replay/check.cpp" -o "$tmp/check"
cp -- "$here/m41.txt" "$tmp/data/m41.txt"
(
    cd "$tmp/data"
    ZONES=1 "$tmp/joint" < "$here/plan" > "$tmp/trace.log"
)
rm -- "$tmp/data/m41.txt"
cmp -- "$here/trace.log" "$tmp/trace.log"

# Feed the freshly emitted polygons, not the saved inputs, to the tree checker.
(
    cd "$tmp/trees"
    for file in "$here"/certificates/*.sqt; do
        name=${file##*/}
        stem=${name%.sqt}
        cp -- "$file" .
        ln -s -- "../data/$stem.remain" "$stem.remain"
        printf '%s\n' "$stem"
    done > "$tmp/tree-list"
    "$tmp/check" < "$tmp/tree-list" > "$tmp/replay.log"
)
cmp -- "$here/replay.log" "$tmp/replay.log"

# Compare every emitted polygon and bound file before checking the rational
# proofs against their saved rectangles. Also compare both CSV indexes.
python3 -B "$here/audit.py" --generated "$tmp"
