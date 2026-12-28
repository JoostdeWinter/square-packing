#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
cmp m41.txt ordinary/m41.txt
cmp groups.csv ordinary/groups.csv
cmp grid_192_48.h ordinary/grid_192_48.h
cmp grid_192_48.h nine/two/grid_192_48.h
cmp replay/bounds.h nine/two/bounds.h
cmp replay/eng.h nine/two/eng.h
cmp m41.txt cover/m41.txt
python3 replay/constants.py
python3 ordinary/audit.py
