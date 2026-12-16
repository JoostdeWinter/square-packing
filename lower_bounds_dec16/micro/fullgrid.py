"""Quartet-symmetric tensor field on the larger boards. See FULLGRID.md."""
from fractions import Fraction as F
from pathlib import Path
if not __debug__:raise SystemExit('Enable assertions.')
def load(filename):
    h,z,c=Path(filename).read_text().splitlines()
    n,L,N,S,D=map(int,h.split())
    assert 325<=n<=484 and S>0 and D>0 and 18*S<L<22*S and 0<N<1000
    z=list(map(int,z.split()))
    c=list(map(int,c.split()))
    f=(N+1)//2
    assert len(z)==N+1 and z[0]==0 and z[-1]==L
    assert all(0<b-a<=S for a,b in zip(z,z[1:]))
    assert all(x+y==L for x,y in zip(z,z[::-1]))
    assert len(c)==f*(f+1)//2 and min(c)>=0
    rows=[]
    total=0
    for i in range(N):
        for j in range(N):
            p,q=sorted((min(i,N-1-i),min(j,N-1-j)))
            v=c[p+q*(q+1)//2]
            if not v:continue
            total+=v*(z[i+1]-z[i])*(z[j+1]-z[j])
            if 4*max(z[i],z[j])>2*L+3*S:continue
            x,y=min(z[i+1],12*S),min(z[j+1],12*S)
            assert x>z[i] and y>z[j]
            m=v*(x-z[i])*(y-z[j])
            rows.append(((F(z[i],S),F(z[j],S),F(x,S),F(y,S)),F(m,S*S*D)))
    assert 0<total<n*S*S*D
    return n,F(L,S),F(total,S*S*D),rows
