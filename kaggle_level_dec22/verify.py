"""Cross-check .pin certificates by oriented polygon edges with integer arithmetic."""
from itertools import combinations
from pathlib import Path
import csv
from fractions import Fraction

def require(test, *info):
    if not test:
        raise ValueError(info)

def polygon(x, y, t, g, side):
    # The denominator of each vertex is 2*g*d. Each x,y is in units 1/g.
    a,b,d = g*g-t*t,2*g*t,g*g+t*t
    require(a*a+b*b==d*d, 'basis')
    corners=[]
    for p,q in [(-1,-1),(1,-1),(1,1),(-1,1)]:
        u=2*d*x+g*(p*a-q*b)
        v=2*d*y+g*(p*b+q*a)
        require(0<=u<=2*d*side and 0<=v<=2*d*side, 'outside')
        corners.append((u,v))
    return corners,d

def outside(P,Q):
    # P has counterclockwise edges. Q may touch any edge from the right.
    (p,d),(q,e) = P,Q
    for (x,y),(X,Y) in zip(p,p[1:]+p[:1]):
        A,B=X-x,Y-y
        C=e*(A*y-B*x)
        if all(d*(A*v-B*u)<=C for u,v in q):
            return True
    return False

def verify(path):
    head,*rows = Path(path).read_text().splitlines()
    n,S,G = map(int,head.split())
    require(n==len(rows)>0 and S>0 and G>0, 'header')
    polygons = []
    boxes = []
    for row in rows:
        x,y,t=map(int,row.split())
        vertices, d = polygon(x,y,t,G,S)
        polygons.append((vertices,d))
        # Round each axis-aligned bounding box outward on the 1/G grid.
        xs, ys = zip(*vertices)
        boxes.append((min(xs)//(2*d), -(-max(xs)//(2*d)),
                      min(ys)//(2*d), -(-max(ys)//(2*d))))
    count=0
    for i,j in combinations(range(n),2):
        xmin,xmax,ymin,ymax=boxes[i]
        umin,umax,vmin,vmax=boxes[j]
        if xmax<=umin or umax<=xmin or ymax<=vmin or vmax<=ymin:
            count+=1
            continue
        p,q=polygons[i],polygons[j]
        require(outside(p,q) or outside(q,p),'overlap',i+1,j+1)
        count+=1
    require(count==n*(n-1)//2, 'pair count')
    return n, Fraction(S,G), count

ROOT = Path(__file__).resolve().parent

def main():
    total = 0
    with (ROOT / 'scores.csv').open(encoding='utf-8', newline='') as fh:
        for row in csv.DictReader(fh):
            n = int(row['n'])
            m, side, count = verify(ROOT / 'certificates' / f'n{n}.pin')
            require(m == n and side == Fraction(row['exact_side']), 'exact side', n)
            upper = Fraction(row['upper_12'])
            require(side <= upper < side + Fraction(1, 10**12), 'bound', n)
            require(side < Fraction(row['best_public']) and side < Fraction(row['squaremath']), 'comparison', n)
            require(abs(side - Fraction(row['kaggle_side'])) < Fraction(1, 10**10), 'Kaggle score', n)
            total += count
            print(f"PASS  n={n}   s({n}) <= {row['upper_12']}   {count:,} pairs")
    print(f'PASS  {total:,} pairs')

if __name__ == '__main__':
    main()
