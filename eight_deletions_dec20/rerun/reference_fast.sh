#!/usr/bin/env bash
# The reference replay of base/REPLAY.md with optimised builds in place of the sanitizer builds.
# Run from the folder after get_base.py: bash rerun/reference_fast.sh
# Every checker output is still compared byte for byte with the archived receipts.
set -euo pipefail
cd "$(dirname "$0")/../base"
mkdir fast
tar -xzf FAMILY66P_c22518d8f2f4b052.tar.gz -C fast
cd fast
sha256sum -c --quiet ALL_SOURCES.sha256
echo 'PASS archived sources'
old="'-O2','-fsanitize=undefined','-fno-sanitize-recover=all'"
new="'-O3','-march=native'"
for f in work/r63_astra/positive.py work/r49_astra/direct_verify.py; do
  test "$(grep -cF "$old" "$f")" = 1
  sed -i "s/$old/$new/" "$f"
done
test "$(grep -cF 'g++ -std=c++17 -O3 -fPIC' work/r63_astra/replay.sh)" = 1
sed -i 's/g++ -std=c++17 -O3 -fPIC/g++ -std=c++17 -O3 -march=native -fPIC/' work/r63_astra/replay.sh
# The remaining lines are those of work/r63_astra/all_replay.sh after its source check.
unset PYTHONOPTIMIZE PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1 NUMPY_MADVISE_HUGEPAGE=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR="$PWD/work/r63_astra/tmp"
mkdir -p "$TMPDIR"
bash work/r63_astra/replay.sh
python3 -B work/r63_astra/positive.py
python3 -B work/r49_astra/seed_prices.py
printf '%s  %s\n' b37e4d478391ff14d541af61e7b5c3dd676e26b5d420131a6ca77a0d2e5ddcb6 work/r49_astra/SEED_PRICES.json | sha256sum -c -
printf '%s\n' 'Reference floor on [0,sqrt(2)-1] and exact budget PASS; family transfer is the written argument, not a kernel all-turn build.'
