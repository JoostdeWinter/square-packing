# Modified from P. Vachharajani, r63_astra/geometry.py, Apache-2.0.
# Reuse the common full pixel and evaluate the same rational sample directly.
import ast
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, zip_longest
from math import comb
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
DRAFT = HERE.parents[1]/'lean/SqPack/SqPack/Draft'


def trim(row):
    values = list(row)
    while values and not values[-1]:
        values.pop()
    return tuple(values)


@lru_cache(65536)
def add(left, right):
    return trim(first+second for first,second in zip_longest(left,right,fillvalue=0))


@lru_cache(65536)
def times(factor, row):
    return tuple(factor*value for value in row) if factor else ()


def minus(left, right):
    return add(left,times(-1,right))


@lru_cache(65536)
def product(left, right):
    result = [0]*(len(left)+len(right))
    for index, number in enumerate(left):
        if number:
            for offset, value in enumerate(right):
                result[index+offset] += number*value
    return trim(result)


def at(row, value):
    result = 0
    for number in reversed(row):
        result = result*value+number
    return result


@lru_cache(65536)
def sample(row):
    assert len(row)<=41
    return sum(value << (6*(40-degree)) for degree,value in enumerate(row))


@lru_cache(65536)
def sign(row):
    if not row:
        return 0
    first = next(index for index,value in enumerate(row) if value)
    poly = row[first:]
    direction = 1 if poly[0]>0 else -1
    oriented = times(direction,poly)
    bound = 0
    for value in reversed(oriented):
        bound = value+min(0,bound//32)
    if bound>0:
        return direction
    degree = len(poly)-1
    bern = [sum(oriented[power]*comb(degree-power,rank-power)*32**(degree-power) for power in range(rank+1)) for rank in range(degree+1)]
    if min(bern)>=0 and bern[-1]>0:
        return direction
    raise ValueError(('no strict constant sign',row))


C = (1,0,-1)
S = (0,2)
U = (1,0,1)
CS = product(C,S)
SUPPORT = product((0,0,32),product(product(C,C),U))
D = product(U,SUPPORT)
M = product(D,CS)
AREA = times(2,product(M,M))
NORM = ((C,S),(times(-1,S),C))
CORNERS = tuple((times(5,product(SUPPORT,minus(times(along,C),times(across,S)))),times(5,product(SUPPORT,add(times(along,S),times(across,C))))) for along,across in ((-1,-1),(1,-1),(1,1),(-1,1)))


@lru_cache(1)
def topology():
    source = (DRAFT/'R56MovingMesh.lean').read_text()
    assert tuple(ast.literal_eval(re.search(r'^def denominator : List ℤ := (.*)$',source,re.M)[1])) == D
    def entries(stem):
        groups = re.findall(rf'^def {stem}(\d+) : Array .*? := #(.*)$', source, re.M)
        assert [int(key) for key,_ in groups] == list(range(len(groups)))
        return [item for _,body in groups for item in ast.literal_eval(body)]
    rows = [trim(row) for row in entries('nums')]
    nodes = [(rows[first],rows[last]) for first,last in entries('pairs')]
    groups = {}
    for index in range(8):
        for name,body in re.findall(r'^def (g\d+) : List Face := (.*)$',(DRAFT/f'R56MeshG{index}.lean').read_text(),re.M):
            assert name not in groups
            groups[name] = ast.literal_eval(body)
    chain = (DRAFT/'R56MeshChain.lean').read_text()
    for name,first,last in re.findall(r'^def (j\d+) := (\w+) \+\+ (\w+)$',chain,re.M):
        groups[name] = groups[first]+groups[last]
    faces = groups['j84']
    padding = ast.literal_eval(re.search(r'^def padding : List Face := (.*)$',chain,re.M)[1])
    edges = sorted({tuple(sorted(pair)) for face in faces for pair in combinations(face,2)})
    assert (len(nodes),len(faces),len(edges),len(padding))==(1452,2746,4197,152)
    return nodes,faces,edges,padding


def cross(left,right):
    return minus(product(left[0],right[1]),product(left[1],right[0]))


def events(center):
    for corner in CORNERS:
        for coord,offset in zip(center,corner):
            level = add(coord,offset)
            for grid in range(-7,9):
                yield minus(level,times(grid,D))
    for normal in NORM:
        projections = [[product(axis,minus(ticks,coord)) for ticks in (times(grid,D) for grid in range(-7,9))] for axis,coord in zip(normal,center)]
        for east in projections[0]:
            for north in projections[1]:
                for distance in (-5,5):
                    yield minus(add(east,north),times(distance,product(D,U)))


def fast_events(center):
    # Work in the same fixed permutation for every node. In each list the
    # polynomials increase strictly throughout the whole turn interval.
    # Bisect on an exact sample and prove the two bracketing signs.
    def bracket(count, term):
        a,b=-1,count
        while b-a>1:
            m=(a+b)//2
            if sample(term(m))<0:a=m
            else:b=m
        if a>=0:assert sign(term(a))==-1
        z=0
        if b<count:
            sg=sign(term(b))
            assert sg>=0
            z=int(sg==0)
        return [-1]*b+[0]*z+[1]*(count-b-z)
    # D positive. For the two projections C-15S>0 on (0,1/32].
    assert sign(D)==1 and sign(S)==1 and sign(minus(C,times(15,S)))==1
    for corner in CORNERS:
        for coord,offset in zip(center,corner):
            level=add(coord,offset)
            yield from bracket(16,lambda i:minus(level,times(8-i,D)))
    for axis,(nx,ny) in enumerate(NORM):
        for distance in (-5,5):
            rhs=times(distance,product(D,U))
            def value(i):
                q,r=divmod(i,16)
                x,y=(q-7,r-7) if axis==0 else (8-r,q-7)
                return minus(add(product(nx,minus(times(x,D),center[0])),
                                 product(ny,minus(times(y,D),center[1]))),rhs)
            yield from bracket(256,value)



def verify_mesh():
    nodes,faces,edges,padding = topology()
    assert nodes[0]==((),()) and nodes[1412]==(D,()) and nodes[1451]==(D,D) and nodes[39]==((),D)
    boundary = Counter()
    def border(polygon, direction):
        for first,last in zip(polygon,(*polygon[1:],polygon[0])):
            boundary[tuple(sorted((first,last)))] += direction*(1 if first<last else -1)
    for face in padding:
        assert any(all(nodes[vertex][axis]==level for vertex in face) for axis in (0,1) for level in ((),D))
        border(face,1)
    for face in faces:
        border(face,1)
        first,second,third = (nodes[vertex] for vertex in face)
        assert sign(cross(tuple(map(minus,second,first)),tuple(map(minus,third,first))))==1
    border((0,1412,1451,39),-1)
    assert not any(boundary.values())
    masks = []
    for node in nodes:
        assert all(sign(coord)>=0 and sign(minus(D,coord))>=0 for coord in node)
        signs = list(fast_events(node))
        assert len(signs)==1152
        masks.append(tuple(sum(1<<index for index,value in enumerate(signs) if value==direction) for direction in (-1,1)))
    for face in faces:
        first,second,third = (masks[vertex] for vertex in face)
        assert not ((first[0]|second[0]|third[0]) & (first[1]|second[1]|third[1])),face
        assert (first[0]|second[0]|third[0]|first[1]|second[1]|third[1])==(1<<1152)-1
    print('PASS: directed chain is the frame, 152 flat fillers; 2746 strictly oriented triangles, all 1452 vertices in the phase square; 1152 independent geometric events per face keep one strict sign on its relative interior for every 0<t<=1/32. No sampling as a sign test.')


def grid_slots(numerator, denominator):
    base, rem = divmod(numerator,denominator)
    return (base,) if rem else (base-1,base)


def hull(points):
    def half(ordered):
        result = []
        for point in ordered:
            while len(result)>=2:
                first,last = result[-2:]
                if (last[0]-first[0])*(point[1]-first[1]) > (last[1]-first[1])*(point[0]-first[0]):
                    break
                result.pop()
            result.append(point)
        return result
    ordered = sorted(points)
    return half(ordered)[:-1]+half(reversed(ordered))[:-1] if len(ordered)>1 else ordered


def intersections(center):
    vertices = [tuple(map(add,center,offset)) for offset in CORNERS]
    marks = {}
    ms,ds = sample(M),sample(D)
    def mark(point):
        key = tuple(map(sample,point))
        assert marks.setdefault(key,point)==point, ('coincidence only at sample',key)
    for index,first in enumerate(vertices):
        mark(tuple(product(CS,coord) for coord in first))
        last = vertices[(index+1)%4]
        for axis in (0,1):
            fixed = first[axis]
            lower,upper = sorted((sample(fixed),sample(last[axis])))
            factor = (product(S,S) if axis==0 else product(C,C)) if index%2==0 else times(-1,product(C,C) if axis==0 else product(S,S))
            for grid in range(-(-lower//ds),upper//ds+1):
                point = [(),()]
                point[axis] = times(grid,M)
                point[1-axis] = add(product(CS,first[1-axis]),product(factor,minus(times(grid,D),fixed)))
                mark(tuple(point))
    # At t=1/64 the rotation has cosine 4095/4097, sine 128/4097.
    # This simplifies just the sample evaluation after the event checks.
    X,Y=map(sample,center)
    xx=[(east,east*ds-X) for east in range(-7,9)]
    yy=[(north,north*ds-Y) for north in range(-7,9)]
    lim=5*4097*ds
    for east,x in xx:
        for north,y in yy:
            if abs(4095*x+128*y)<=lim and abs(4095*y-128*x)<=lim:
                mark((times(east,M),times(north,M)))
    pixels, rails = defaultdict(set),defaultdict(set)
    for key in marks:
        east,north=key
        for col in grid_slots(east,ms):
            for row in grid_slots(north,ms):
                pixels[row,col].add(key)
        if north%ms==0:
            for col in grid_slots(east,ms):
                rails['h',north//ms,col].add(key)
        if east%ms==0:
            for row in grid_slots(north,ms):
                rails['v',row,east//ms].add(key)
    result = {}
    for (row,col),points in pixels.items():
        if len(points)==4 and all(x%ms==y%ms==0 for x,y in points):
            # Four lattice vertices of this unit cell. mark() already
            # checked that polynomial points at tied samples coincide.
            result['a',row,col]=AREA
            continue
        ordered = hull(points)
        if len(ordered)>2:
            poly = ()
            for first,last in zip(ordered,(*ordered[1:],ordered[0])):
                poly = add(poly,cross(marks[first],marks[last]))
            assert sign(poly)==1
            result['a',row,col]=poly
    total = ()
    for poly in result.values():
        total = add(total,poly)
    assert total==times(100,AREA)
    for key,points in rails.items():
        if len(points)>1:
            axis = 0 if key[0]=='h' else 1
            low,high = min(points),max(points)
            width = minus(marks[high][axis],marks[low][axis])
            assert sign(width)==1
            result[key]=times(2,product(M,width))
    return result


def midpoint(left,right):
    def halve(row):
        assert all(value%2==0 for value in row)
        return tuple(value//2 for value in row)
    return tuple(halve(add(first,last)) for first,last in zip(left,right))


if __name__=='__main__':
    assert __debug__ and sys.dont_write_bytecode
    verify_mesh()
