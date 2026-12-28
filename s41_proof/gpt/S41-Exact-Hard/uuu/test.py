"""A few negative controls for the UUU verifier."""
from supplement import *

def reject(name,function):
    try:function()
    except ValueError:
        print('PASS rejected',name)
        return
    raise AssertionError('unexpectedly accepted '+name)

G=inputs()
proof=json.loads((HERE/'proof.json').read_text())
wrong=hull(G)
wrong[27][5]=Q('.5')
reject('widened 27 angle interval',lambda:geometry(wrong))
reject('empty weighted contradiction',lambda:check(G,[{'conclusion':[]}]))
proof[0]['cuts'][0][-1][0][1]=-1
reject('negative row multiplier',lambda:check(G,proof))
with open(HERE/'twenty-map.csv')as f:
    key,t,*idx=next(csv.reader(f))
idx[0]=idx[1]
reject('repeated mark',lambda:read20(HERE/'domains',key,int(t),list(map(int,idx))))
