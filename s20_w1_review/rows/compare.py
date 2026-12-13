"""Optional comparison against the implementation used for the 11-case archive."""
from pathlib import Path
import sys,hashlib,json
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'11-cases'/'grid'))
import grid,localLP
fp=hashlib.sha256()
n=0
for label in ['1608','2079','3353','6420']:
    v,data=grid.profile(0,home/'data'/(label+'.txt'),verbose=False,check_paths=True)
    for i,c in enumerate(localLP.selections(v)):
        rows=localLP.system(c,v,data)
        fp.update(json.dumps([label,i,rows],sort_keys=True,separators=(',',':')).encode())
        n+=len(rows)
if fp.hexdigest()!='0877c690033850e8f25dfd6d1f6015f777b64575cdfc368809ae84d59cc50037':
    raise ValueError('digest mismatch')
print('PASS original implementation',n,'rows',fp.hexdigest())
