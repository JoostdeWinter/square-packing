#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
cmp m41.txt cover/m41.txt
python3 cover/check.py
bash replay.sh
python3 uuu/paired.py .
bash diamond/replay.sh
python3 tally.py
bash added/replay.sh
bash united/replay_exact.sh
echo "PASS paired geometry and united enclosure"
