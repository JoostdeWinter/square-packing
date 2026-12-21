#!/usr/bin/env bash
# Stage all input locally on Linux to avoid 2,751 cross-filesystem input reads.
set -euo pipefail
start=$(date +%s%N)
cd "$(dirname "$0")"
base=$(pwd)
# Fetch the four input files of wlo2 once, with pinned SHA-256 digests.
python3 -IB get_data.py
output=$(mktemp -d "$base/run-$(date +%Y%m%d-%H%M%S)-XXXXXX")
scratch=$(mktemp -d /tmp/s30-replay-XXXXXXXX)
finish() {
  result=$?
  trap - EXIT
  if [ -f "$scratch/classes.csv" ]; then
    cp "$scratch/classes.csv" "$output/classes.csv" || result=1
  fi
  rm -rf -- "$scratch"
  end=$(date +%s%N)
  echo "Launcher elapsed $(( (end-start+999999999)/1000000000 )) s including setup and file copies. Exit $result." | tee -a "$output/run.log"
  echo "Output folder $output"
  exit "$result"
}
trap finish EXIT
cp -R original SHA256SUMS fast.cc driver.cc replay.py "$scratch/"
cd "$scratch"
python3 -IB replay.py "$@" --out classes.csv 2>&1 | tee "$output/run.log"
