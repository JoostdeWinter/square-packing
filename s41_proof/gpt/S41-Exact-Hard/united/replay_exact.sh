#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"
cp "$here/../m41.txt" .
"${CXX:-g++}" -std=c++17 -march=native -ffp-contract=off -fno-fast-math -O2 "$here/sweep.cc" -o sweep
python3 "$here/combine.py" all
unset PIVOT
HALF=13853387 ITERS=1800 BATCH=3 LOOPS=1 ./sweep all
cmp surv1.remain "$here/E.remain"
