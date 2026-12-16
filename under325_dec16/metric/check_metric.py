"""Locally re-score a submission file against the official Kaggle metric (version 362888901).

python check_metric.py partial.csv 383219173.csv [--roundtrip]
The extra pass through pandas is a diagnostic for data import that converts literals to doubles.
"""
import argparse
import csv
from decimal import Decimal as D, getcontext
from pathlib import Path
import hashlib
import sys
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[var]='1'
getcontext().prec=90
metric_path=Path(__file__).with_name('metric.py')
if hashlib.sha256(metric_path.read_bytes()).hexdigest()!='d269f24b02d5f33fbd2149f76b83414b3b446be4d02776560e04631af3365ccf':
    raise ValueError('This script expects the unedited Kaggle metric from script version 362888901')
import metric
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('submission',type=Path)
parser.add_argument('target_csv',type=Path)
parser.add_argument('--roundtrip',action='store_true')
args=parser.parse_args()
raw=args.submission.read_text(encoding='utf-8-sig')
targets={int(v['n']):D(v['target']) for v in csv.DictReader(args.target_csv.open(encoding='utf-8-sig'))}
ids=[int(r['id']) for r in csv.DictReader(raw.splitlines())]
if not ids or len(ids)!=len(set(ids)):
    raise ValueError('Expected unique integer IDs in a nonempty file')
out=csv.writer(sys.stdout,lineterminator='\n')
out.writerow(('read_mode','n','result','side_50dp','target','target_minus_side','smaller'))
failed=False
for mode in ('decimal','pandas') if args.roundtrip else ('decimal',):
    s=raw if mode=='decimal' else metric.pd.read_csv(args.submission).to_csv(index=False)
    for n,rows in sorted(metric._parse_submission_csv(s).items()):
        _,_,side,reason=metric.evaluate_single_puzzle(n,rows)
        t=targets[n]
        delta=t-D(side) if side else None
        failed |= side is None
        out.writerow([mode,n,reason,side,t,delta,delta>0 if side else False])
        sys.stdout.flush()
sys.exit(int(failed))
