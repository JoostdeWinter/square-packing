"""Small exact feasible control based on David Ellsworth's 28-square design."""
from fractions import Fraction as F
from itertools import combinations
from cover import U, L, marks, demand

def rotate(p):
    return (-p[1],p[0])

def dot(a,b):
    return a[0]*b[0]+a[1]*b[1]

def difference(a,b):
    return a[0]-b[0], a[1]-b[1]

def support(e,n):
    return (abs(dot(e,n))+abs(dot(rotate(e),n)))/2

def example():
    # A rational approximation, with a slight expansion of the centres.
    t = F(270676,1000000)
    c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    tilt, axis = (c,s), (F(1),F(0))
    h, q = (3+4*c+3*s)/(2*(c+s)), (2*c-s-1)/2
    group = [((F(1,2)+i-h,F(1,2)+j-h),axis)
             for i,j in [(0,0),(1,0),(2,0),(0,1)]]
    for i,j in [(-1,0),(-2,0),(-1,1)]:
        a,b = F(1,2)+i-q, F(1,2)+j-q
        group.append(((a*c-b*s,a*s+b*c),tilt))
    tiles = []
    for p,e in group:
        for _ in range(4):
            tiles.append((tuple(v*F(501,500) for v in p),e))
            p = rotate(p)
    points = [(F(x,U),F(y,U)) for x,y in marks()]
    used = set()
    for x,e in tiles:
        demand(dot(e,e)==1 and max(map(abs,x))+support(e,axis)<F(L,2*U),
               "control containment")
        distances = [max(abs(dot(difference(p,x),n)) for n in (e,rotate(e)))
                     for p in points]
        d = min(distances)
        demand(d<F(1,2) and distances.count(d)==1, "control owner")
        used.add(distances.index(d))
    for (x,e),(y,f) in combinations(tiles,2):
        demand(any(abs(dot(difference(x,y),n))>support(e,n)+support(f,n)
                   for n in (e,rotate(e),f,rotate(f))), "control separation")
    demand(len(tiles)==len(used)==28,"control count")
    return sorted(set(range(32))-used)

if __name__=="__main__":
    print("Feasible 28-square example, omitted",example())
