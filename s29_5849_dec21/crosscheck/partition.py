"""Optional independent planar checks. The extra dependency is SymPy."""
from collections import Counter
from pathlib import Path
import sys
import sympy as sy

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from cover import marks, L, H, U, demand


def area2(a,b,d):
    return (b[0]-a[0])*(d[1]-a[1])-(d[0]-a[0])*(b[1]-a[1])


def main():
    m = marks()
    edges = []

    def add(*vertices):
        v = list(vertices)
        if area2(*v[:3])<0:
            v.reverse()
        for i in range(len(v)):
            demand(area2(v[i-2],v[i-1],v[i])>0,"nonconvex cell")
        edges.extend(zip(v,v[1:]+v[:1]))

    for short,long in [(0,5),(11,5),(16,21),(27,21)]:
        for i in range(5):
            add(m[short+i],m[long+i],m[long+i+1])
        for i in range(4):
            add(m[short+i],m[short+i+1],m[long+i+1])
    for j in range(11,15):
        add(m[j],m[j+1],m[j+6],m[j+5])

    # Work in each wall's local coordinates. Count all real polynomial
    # roots on [0,1] independently of the subdivided coefficient tests.
    t = sy.Symbol('t')
    C,D,E = 1-t**2, 2*t, 1+t**2
    checks = 0
    for axis,wall in [(1,-H),(1,H),(0,-H),(0,H)]:
        if axis==1:
            start = 0 if wall<0 else 27
            strip = list(range(start,start+5))
        else:
            strip = [0,5,11,16,21,27] if wall<0 else [4,10,15,20,26,31]
        for i,j in zip(strip,strip[1:]):
            p,q = m[i],m[j]
            fp,fq = list(p),list(q)
            fp[axis]=fq[axis]=wall
            add(p,q,tuple(fq),tuple(fp))
            h,k = abs(p[axis]-wall),abs(q[axis]-wall)
            d = abs(p[1-axis]-q[1-axis])
            poly = sy.Poly(U*(C+D)*E-h*C*C-k*D*D-d*C*D,t)
            demand(poly.eval(0)>0 and poly.eval(1)>0 and poly.count_roots(0,1)==0,
                   "wall inequality failed")
            checks += 1
    for i in [0,4,27,31]:
        x,y=m[i]
        a,b=H if x>0 else -H, H if y>0 else -H
        add((x,y),(a,y),(a,b),(x,b))

    # The oriented boundary of all cells combined is the board boundary.
    left=Counter(edges)-Counter((b,a) for a,b in edges)
    for (a,b),count in left.items():
        demand(count==1 and ((abs(a[0])==H and a[0]==b[0]) or
               (abs(a[1])==H and a[1]==b[1])), "uncancelled internal edge")
    demand(sum(abs(a[0]-b[0])+abs(a[1]-b[1]) for a,b in left)==4*L, "perimeter")
    demand(sum(area2((0,0),a,b) for a,b in edges)==2*L*L, "area")
    demand(checks==18, "wall segment count")
    print("Partition verified. All 18 wall inequalities passed exact root counting.")


if __name__=="__main__":
    main()
