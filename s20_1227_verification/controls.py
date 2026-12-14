"""Small regressions for exact terminal decisions."""
from gridcheck import *
from cornercheck import view
from copy import deepcopy
assert __debug__
def negative(why,check,*args):
    try:check(*args)
    except AssertionError:print('Rejected',why);return
    raise RuntimeError('failed control '+why)
tag,n,t=next(parse('evidence/out/1608.box'))
E,systems=envelope(n,t,1608)
nc,rows=next(systems)
cert=json.loads(Path('spec/11-cases/grid/1608.json').read_text())[0]
verify_combination(rows,cert,nc*7)
negative('zero weight',verify_combination,rows,[[cert[0][0],0]]+cert[1:],nc*7)
negative('duplicate row',verify_combination,rows,[cert[0]]+cert,nc*7)
negative('out-of-range row',verify_combination,rows,cert+[[len(rows),1]],nc*7)
negative('no strict row',verify_combination,[(False,r) for s,r in rows],cert,nc*7)
bad=deepcopy(rows);bad[cert[0][0]][1][0]=10**80
negative('positive weighted column',verify_combination,bad,cert,nc*7)
_,n,t=next(parse('evidence/out/6431.box'))
for swap in [False,True]:
    view(n,t,swap)
    damaged=deepcopy(t)
    i=7 if swap else 9
    k=next(iter(t[i]));v=list(t[i][k])
    v[int(swap)]=(0,5)
    damaged[i][k]=tuple(v)
    negative('overlapping corner ranges '+str(swap),view,n,damaged,swap)
for f in sorted(Path('evidence/out').glob('*.box')):
    first=f.read_text().splitlines()[0].split()
    if first[:2]==['P','2']:
        path1=list(map(int,first[2:11]));path2=list(map(int,first[11:]))
        _,n,t=next(parse(f))
        negative('same-axis paths',check_paths,n,t,[path1,path1])
        path1[-1]=path1[-2]
        negative('repeated path tile',check_paths,n,t,[path1,path2])
        break
else:raise RuntimeError('two-path example missing')
print('PASS terminal controls')
