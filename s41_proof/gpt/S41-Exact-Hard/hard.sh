#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
bash inputs.sh
bash geometry.sh
bash exact.sh
bash nine/replay.sh
echo 'PASS exceptional calculation. Ordinary geometry must be checked separately.'
