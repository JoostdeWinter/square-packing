"""Optional cross-check of signed-strip and undisplaced periodic rows.
The extra one-dimensional profile is shared. The base is integrated by direct
cell partition, without the quadratic formula for a periodic extension or strip.
"""
import csv,sys,argparse
from collections import defaultdict, Counter
from functools import lru_cache
from bisect import bisect_right
from fractions import Fraction as Q
from pathlib import Path
if not __debug__:raise SystemExit('Enable assertions')
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT),str(ROOT/'large'),str(ROOT/'large_end')]
from cert import Witness
import signed,phase_period,multi,padcut
from frontier.polish import net
from frontier.strict import windows
from strip_lemma import width,pad,P

def proof(A):
    if A==0:return None
    if 1<=A<=128:return signed
    if 129<=A<=640:return phase_period
    if 641<=A<=896:return multi
    if 1000<=A<=1896:return padcut
    if 2049<=A<=2304:return net
    if 2305<=A<=3072:return windows
    raise ValueError(A)

@lru_cache(maxsize=256)
def extra(method,w,s,cap,neg,arm):
    if method is windows:return method.profile(w,s,cap,neg,arm=arm)
    return method.profile(w,s,cap,neg)

def direct(w,k,d,A):
    L=k+w.alpha
    copies=1
    h=2*abs(d)
    m=w.start
    step=w.step
    method=proof(A)
    profile=phase_period
    H=padcut.pad(w) if method in (padcut,net,windows) else signed.PAD
    if method==padcut:A-=1000
    arm=0
    if method is net:
        A-=method.START-641
        profile=net
    elif method is windows:
        c,s,arm=windows.decode(A)
        A=641+32*multi.CAPS.index(c)+s
        profile=windows
    assert k>=w.k0 and (w.trim or A==0)
    if A==0:
        assert d==0
        cut=L/2
        G=0
    elif A<=128:
        cut=L/2
        j,a=width(A)
        V,_,_=signed.variation(w)
        G=Q(sum(pad(V,j,a)),P*w.D)
    elif A<=640:
        ix,s=divmod(A-129,128)
        cap=phase_period.CAPS[ix]
        cut=phase_period.seam(w,k,s)
        G=extra(profile,w,s,cap,d<0,arm)
    else:
        ix,s=divmod(A-641,32)
        cap=multi.CAPS[ix]
        copies=multi.count(w,k,s)
        cut=Q(w.Z[m+s],w.S)+1
        G=extra(profile,w,s,cap,d<0,arm)
    S=2*w.S*copies
    assert (cut*S).denominator==1
    x=int(cut*S)
    order=[*range(m),*(list(range(m,m+step))*(k-w.k0)),*range(m,w.N)]
    z=[0]
    for i in order:z.append(z[-1]+2*copies*w.w[i])
    assert z[-1]==L*S
    end=z[-1]+2*copies*d
    left=[x+i*(S+2*d)+min(0,2*d) for i in range(copies)]
    right=[a+h for a in left]
    assert 0<left[0]<=right[-1]<end and (not d or left[0]<right[-1])
    points=sorted({0,end,*left,*right}|{u+2*d*i for i in range(copies+1) for u in z if 0<u+2*d*i<end})
    sizes=defaultdict(int)
    def cell(pos):
        ix=bisect_right(z,pos)-1
        assert 0<=ix<len(order) and z[ix]<=pos<z[ix+1]
        return order[ix]
    for lo,hi in zip(points,points[1:]):
        i=bisect_right(right,lo)
        pos=lo-2*d*i
        if i==copies or hi<=left[i]:key=(cell(pos),)
        elif d>0:key=()
        else:key=(cell(pos),cell(pos-2*d))
        sizes[key]+=hi-lo
    assert sum(sizes.values())==end
    def value(row,key):
        if len(key)==1:return row[key[0]]
        v=row[m:m+step]
        if len(key)==0:return max(v)
        return row[key[0]]+row[key[1]]-min(v)
    total=0
    for ii,y in sizes.items():
        col=[value(row,ii) for row in w.a]
        total+=y*sum(v*value(col,jj) for jj,v in sizes.items())
    # For the first strip, the extra profile is supported away from the second
    # strip. Both copies therefore retain their area after the second join.
    base=Q(total,S*S*w.D)+4*copies*Q(h,S)*G
    if not w.trim:return base
    inner=Q(end,S)-2*w.m-2*H
    assert inner>0
    return base-inner*inner*(w.uniform-1)

def check(w,k,d,A):
    m=direct(w,k,d,A)
    assert m==(proof(A).joined_mass(w,k,d,A) if A else w.mass(k))
    return m

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('table',type=Path,nargs='?',default=ROOT/'best.csv')
    parser.add_argument('--fields',type=Path,nargs='+',default=[ROOT/p for p in ('large/fields','large_end/fields','frontier/fam/fields')])
    args=parser.parse_args()
    paths={p.stem:p for folder in args.fields for p in folder.glob('*.txt')}
    group=defaultdict(set)
    for row in csv.DictReader(args.table.open()):
        if not row['proof'].startswith('period/'):continue
        d,A=int(row['d']),int(row['A'])
        if 0<=A<=896 or 1000<=A<=1896 or 2049<=A<=3072:
            group[row['proof'].split('/',1)[1]].add((int(row['source']),int(row['k']),d,A))
    done=Counter()
    for name,cases in group.items():
        w=Witness(paths[name])
        for n,k,d,A in sorted(cases):
            assert check(w,k,d,A)<n
            sign='contraction' if d<0 else 'expansion' if d>0 else 'unchanged'
            done[sign,proof(A).__name__.split('.')[-1] if A else 'original']+=1
    assert done
    print('PASS direct integral',sum(done.values()),'unique source rows',dict(done))
if __name__=='__main__':main()
