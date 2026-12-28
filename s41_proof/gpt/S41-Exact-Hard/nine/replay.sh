#!/bin/bash
set -euo pipefail
export LC_ALL=C
cd "$(dirname "$0")"
sha256sum --quiet -c SHA256SUMS
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
flags=(-std=c++17 -O3 -march=native -ffp-contract=off -fno-fast-math)
g++ "${flags[@]}" two/check.cpp -o "$d/two"
for group in 4005080 40010440; do
    "$d/two" "two/tree_${group}.bin" "$group" 6.92669309446881
done
g++ "${flags[@]}" -pthread seven/check.cpp -o "$d/seven"
"$d/seven" seven/data.txt
