#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
python3 reference.py
python3 polynomial.py
python3 reduce_angles.py
python3 endpoint.py
echo 'PASS exact construction and exclusions conditional on the common enclosure.'
