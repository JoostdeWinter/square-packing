"""Re-use or independently test the core regions of the finite measures."""
from collections import defaultdict
from fractions import Fraction as F
import gzip
import json
from math import ceil, floor
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'upstream'))
import finite
import geometry

if not __debug__:
    raise SystemExit('Enable Python assertions.')
G = geometry.G
PREVIOUS = {n:F(side) for n,(side,_) in finite.CASES.items()}

def rectangle_field(n):
    """Expand a list of orbit masses, retaining all eight images with multiplicity."""
    assert n in (19,28,29,30,38,39,40,41,43,51,58,69,161,188,217)
    source = ROOT / 'fields' / f'{n}.json.gz'
    obj = json.loads(gzip.decompress(source.read_bytes()))
    assert obj['n'] == n and not obj['points']
    S = F(obj['L'])
    assert 0 < S < 15
    cells = defaultdict(F)
    total = F()
    for row in obj['rectangles']:
        x,y,X,Y = map(F, row['rectangle'])
        m = F(row['mass'])
        assert 0 <= x < X <= S and 0 <= y < Y <= S and m > 0
        total += m
        for a,b,A,B in ((x,y,X,Y),(y,x,Y,X)):
            for left,right in ((a,A),(S-A,S-a)):
                for low,high in ((b,B),(S-B,S-b)):
                    cells[left,low,right,high] += m/8
    assert 0 < total < n and sum(cells.values()) == total
    return S, cells.items()

def measure(n):
    """Return the frame, old board, total mass and a subset used for coverage."""
    if n in PREVIOUS and n != 51:
        frame, rows = finite.measure(n)
        old = PREVIOUS[n]
    else:
        frame, rows = rectangle_field(n)
        old = frame
    total = sum(m for _,m in rows)
    assert 0 < total < n
    # Discard only nonnegative terms. Count every term in the original total.
    kept = [(box,m) for box,m in rows
            if max(box[:2]) <= frame/2+F(3,4) and max(box) < 12]
    return frame, old, total, kept

def domain(frame,old,side,edge):
    """Enclose all eligible centres, optionally restricted to one new strip."""
    assert old < side and edge in ('x','y','full')
    assert 2*707107**2 > 10**12
    def box(low,p,q):
        # The half extent increases up to the fold at sqrt(2)-1.
        if (q+p)**2 >= 2*q*q:
            high = F(707107*G,10**6)
        else:
            high = F(G*(q*q+2*p*q-p*p),2*(q*q+p*p))
        assert low <= high
        lower = floor(G*(frame-side)/2+low)
        mid = ceil(G*frame/2)
        limit = min(mid, ceil(G*(frame-old)/2+high))
        return lower,lower,limit if edge == 'x' else mid,limit if edge == 'y' else mid
    return box


def check_total(n):
    """Check the orbit list directly, without expanding all eight images.

    An orbit contributes its input mass, including when some images coincide.
    The geometric replay separately checks the expanded sum in measure().
    """
    if n in PREVIOUS and n != 51:
        source = geometry.DATA / 'finite' / f'{n}.txt'
        lines = source.read_text().splitlines()
        count, frame, given = lines[0].split()
        assert int(count) == n
        S = F(frame)
        old = PREVIOUS[n]
        entries = (line.split() for line in lines[1:])
    else:
        source = ROOT / 'fields' / f'{n}.json.gz'
        obj = json.loads(gzip.decompress(source.read_bytes()))
        assert obj['n'] == n and not obj['points']
        old = S = F(obj['L'])
        given = None
        entries = ((*row['rectangle'], row['mass']) for row in obj['rectangles'])
    assert 0 < S < 15
    total = F()
    for row in entries:
        x, y, X, Y, mass = map(F, row)
        assert 0 <= x < X <= S and 0 <= y < Y <= S and mass > 0
        total += mass
    assert 0 < total < n and (given is None or total == F(given))
    return old, total
