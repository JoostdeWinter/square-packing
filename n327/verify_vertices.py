"""Independent exact check using rational vertices, axis-aligned bounding boxes,
and polygon projection intervals. Uses Python integers only."""
from pathlib import Path
import sys
def require(test,*info):
    if not test:raise ValueError(info)
def verify(path):
    with open(path) as f:
        n,L,D=map(int,f.readline().split())
        rows=[tuple(map(int,line.split())) for line in f if line.strip()]
    require(len(rows)==n and L>0 and D>0,'header')
    polygons=[]; tested=0
    for i,(x,y,t) in enumerate(rows):
        c,s,q=D*D-t*t,2*D*t,D*D+t*t
        den=2*D*q
        v=[(2*x*q+D*(a*c-b*s),2*y*q+D*(a*s+b*c)) for a in [-1,1] for b in [-1,1]]
        bounds=(min(x for x,y in v),max(x for x,y in v),min(y for x,y in v),max(y for x,y in v))
        require(all(0<=a*D<=L*den for xy in v for a in xy),'wall',i)
        axes=((c,s),(-s,c))
        for j,(w,e,b,ax) in enumerate(polygons):
            tested+=1
            X,Y,Z,W=bounds; A,B,C,F=b
            if Y*e<=A*den or B*den<=X*e or W*e<=C*den or F*den<=Z*e:continue
            for u,h in (*axes,*ax):
                p=[u*a+h*b for a,b in v];r=[u*a+h*b for a,b in w]
                if max(p)*e<=min(r)*den or max(r)*den<=min(p)*e:break
            else:raise ValueError(('overlap',i,j))
        polygons.append((v,den,bounds,axes))
    return n,tested
if __name__=='__main__':
    for p in sys.argv[1:]:
        print(Path(p).name,*verify(p),'PASS')
