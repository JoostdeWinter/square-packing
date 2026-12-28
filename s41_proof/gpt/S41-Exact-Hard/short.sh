#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
bash inputs.sh
python3 cover/check.py
python3 grid_bounds.py
python3 audit.py
python3 uuu/paired.py .
python3 diamond/check.py
python3 tally.py
python3 added/check.py
bash exact.sh
echo 'PASS stored enclosure checks. Skipped geometry and nine complementary trees.'
