#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 export.py
python3 -u compare.py > replay/comparison.txt
python3 verify_cert.py rational/n210.cert > replay/clearance.txt
python3 verify_export.py inputs/witness.schema.yaml > replay/schema.txt
if [ -f algebraic/n210.json ]; then python3 freecheck.py algebraic/n210.json > replay/algebraic.txt; fi
cat replay/comparison.txt replay/clearance.txt replay/schema.txt
