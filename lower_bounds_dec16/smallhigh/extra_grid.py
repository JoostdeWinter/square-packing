"""Additional strip exclusions after a direct full-board grid replay."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json
import gridverify,geometry,verify_high
if not __debug__:
    raise SystemExit('Enable assertions.')
ROOT=Path(__file__).resolve().parent
U=10**8

def check(path,n,L,binary,workers=1,match=False):
    """Caller verifies the base grid at side L. Return the certified endpoint."""
    path=Path(path)
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    receipt=ROOT/'extra'/(digest+'.json')
    if not receipt.is_file():
        return L
    rec=json.loads(receipt.read_text())
    assert rec['sha256']==digest and rec['n']==n and F(rec['prior'])==L
    if n<325:
        count,frame,mass,rows=gridverify.load(path)
    else:
        assert n<485
        from micro import fullgrid
        count,frame,mass,rows=fullgrid.load(path)
    assert count==n and frame==L and 0<mass<n and F(rec['mass'])==mass
    new=F(rec['new'])
    assert new-L==F(rec['gain']) and 0<new-L<F(1,2)
    assert sorted((e,j) for e,j,*_ in rec['bins'])==[(e,j) for e in ('x','y') for j in range(84)]
    for e,j,u,d,nodes,leaves,least in rec['bins']:
        assert all(type(v) is int for v in (j,u,d,nodes,leaves,least))
        assert F(u,U)==new-L and 1<=d<=8 and nodes>=leaves>0 and least>=geometry.M
    if binary:
        out=verify_high.strips(binary,workers,frame,rows,rec,match)
        print('PASS extra',n,'side',rec['new'],'roots',len(out),
              'nodes',sum(x[3] for x in out),'least',min(x[5] for x in out))
    return new
