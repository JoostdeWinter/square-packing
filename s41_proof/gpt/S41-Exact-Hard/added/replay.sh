#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"
cp "$here/../m41.txt" .
"${CXX:-g++}" -std=c++17 -march=native -ffp-contract=off -fno-fast-math -O2 "$here/../diamond/hull.cpp" -o hull
ITERS=1800 PIVOT="$(seq -s ' ' 0 40)" BATCH=3 LOOPS=2 ./hull "$here/../data/joint8005100_40020440_-1_01111011"
cmp left1.txt "$here/left1.txt"
python3 "$here/check.py"
