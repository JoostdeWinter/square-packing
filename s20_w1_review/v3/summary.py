"""Summarize coverage after verify.py. Counts do not by themselves establish soundness."""
from collections import Counter
from pathlib import Path
import statistics
folder=Path(__file__).parent
rows=(folder/'assignments.txt').read_text().splitlines()
proofs=(folder/'proofs.txt').read_text().splitlines()
total=Counter()
accounted=Counter()
steps=[]
target='2097119_3145725'
example=[]
for i,(row,p) in enumerate(zip(rows,proofs,strict=True),1):
    m=row.split()[0]
    total[m]+=1
    if p=='-':continue
    accounted[m]+=1
    if m==target:example.append(i)
    steps.append(len(p.split()))
print('Rows with proof:',len(steps),'of',len(rows))
print('Integer fields: total, min, median, max:',sum(steps),min(steps),statistics.median(steps),max(steps))
print('Mask pairs present:',len(total))
print('With at least one certificate:',len(accounted))
print('With all listed rows certified:',sum(total[k]==accounted[k] for k in total))
print(target, 'listed:',total[target],'certified:',len(example),'rows:',*example)
