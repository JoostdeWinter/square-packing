#!/usr/bin/env bash
set -eu
unset W1A_W W1A_MUT
export LC_ALL=C
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
base="$(cd "$(dirname "$0")" && pwd)"
cd "$base"
python3 -B audit.py
python3 -B cover.py
work="$(mktemp -d)"
trap 'rm -rf -- "$work"' EXIT
cd "$work"
mkdir replay
python3 -m zipfile -e "$base/W1a_coverage_check.zip" .
python3 -m zipfile -e "$base/W1a-coverage-review.zip" .
(
  cd w1a
  sha256sum --quiet -c SHA256SUMS
  g++ -std=c++17 -O2 -march=native -fopenmp -fsanitize=undefined -fno-sanitize-recover=all -o ../replay/test tests/tests.cpp
  OMP_NUM_THREADS=1 ../replay/test
)
if [ "${1:-full}" = full ]; then
  bash "$base/full.sh"
elif [ "$1" = sample ]; then
  g++ -std=c++17 -O3 -march=native -fopenmp w1a/src/w1a.cpp -o replay/w1a
else
  echo 'Use bash replay.sh [full|sample]' >&2
  exit 1
fi
./replay/w1a asg 54 6 18 3 < "$base/diff.txt" > replay/diff-403.txt
./replay/w1a asg 54 6 24 6 < "$base/diff.txt" > replay/diff-deeper.txt
g++ -std=c++17 -O3 -march=native -fopenmp W1a-coverage-review/filter.cpp -o replay/prior
./replay/prior 54 "$base/diff.txt" replay/diff-414.txt 6 18 3
for file in diff-403.txt diff-deeper.txt diff-414.txt; do
  cmp "$base/$file" "replay/$file"
done
echo 'The three supplementary 15-row comparisons match.'
