"""Compare every grid alternative to an integer contradiction."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import grid
from localLP import check_one,require,selections,system
if not __debug__:raise RuntimeError('Assertions required')
enclosure,row=sys.argv[1:]
v,data=grid.profile(0,enclosure,verbose=False,check_paths=True)
records=json.loads(Path(__file__).with_name(row+'.json').read_text())
cases=list(selections(v))
require(type(records)==list and len(records)==len(cases)>0,'incomplete grid coverage')
for i,(sel,cert) in enumerate(zip(cases,records,strict=True)):
    rows=system(sel,v,data)
    check_one(rows,cert,7*len(sel))
    if i==0:
        try:check_one(rows,[[cert[0][0],0]],7*len(sel))
        except ValueError:pass
        else:raise ValueError('zero multiplier accepted')
print('PASS grid',row,'vacancies',v,'max slope <=',data[0],
      'paths 8, matrices 256, integer contradictions',len(records))
