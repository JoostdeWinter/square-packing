#!/usr/bin/env bash
# The separate paired replay verifies the three input .remain files.
set -euo pipefail
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cd "$tmp"
cp "$here/../m41.txt" .
mkdir sweep1 sweep2 sweep3 last
"${CXX:-g++}" -std=c++17 -march=native -ffp-contract=off -fno-fast-math -O2 "$here/hull.cpp" -o hull
export ITERS=1800
mapfile -t roots < "$here/inputs"
test "${#roots[@]}" = 3
more="20 9 31 16 24 22 18 2 38 8 32 10 30 28 12 3 37 15 25 19 21 14 26 27 13 7 33 120 220 119 121 209 231 222 218 210 230 216 224 238 202"
for w in sweep1 sweep2 sweep3 last;do cp m41.txt "$w/";done
(
 cd sweep1
 unset PIVOT
 BATCH=3 LOOPS=3 ../hull "$here/../data/${roots[0]}" "$here/../data/${roots[1]}" "$here/../data/${roots[2]}" > run.log
)
(
 cd sweep2
 PIVOT="$more" BATCH=6 LOOPS=2 ../hull ../sweep1/left{1,2,3} > run.log
)
(
 cd sweep3
 PIVOT="$more" BATCH=8 LOOPS=3 ../hull ../sweep2/left{1,2,3} > run.log
)
(
 cd last
 python3 "$here/divide.py" ../sweep3/left2 16,33
 PIVOT="20 9 31 16 24 22 18 2 38 8 32 10 30 28 12 3 37 15 25" BATCH=3 LOOPS=1 ../hull in01 in02 > run.log
 mv left1.remain left5.remain
 mv left2.remain left6.remain
 cp ../sweep3/left{1,3}.remain .
)
for i in 1 3 5 6;do cmp "$here/data/left$i.remain" "last/left$i.remain";done
python3 "$here/check.py" last
