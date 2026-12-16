"""Exact finite-family checks derived from the current best strict and weak bounds."""
from fractions import Fraction as F
from pathlib import Path
import csv,sys,math
if not __debug__:raise SystemExit('Enable assertions')
ROOT=Path(__file__).resolve().parent
rows={int(r['n']):r for r in csv.DictReader((ROOT/'best.csv').open())}
def above(n,L):
    if n not in rows:return False
    r=rows[n]
    return F(r['side'])>L or (r['relation']=='>' and F(r['side'])==L)
def check(ks,N,L,name):
    for k in ks:
        n,x=N(k),L(k)
        if not above(n,x):
            if '--explore' in sys.argv:
                print('below',name,k,n,round(float(x),10),rows.get(n,{}).get('side'))
                continue
            raise ValueError((name,k,n,x))
    if '--explore' not in sys.argv:print('PASS',name,'for k from',min(ks),'through',max(ks))
def area(first,limit,threshold):
    nmin={k:limit(k) for k in range(first,32)}
    pairs=[]
    for k,start in nmin.items():
        for n in range(start,min(1000,(k+1)**2-6)+1):
            if n==190:
                assert 14**2>190+threshold
                continue
            assert n in rows,n
            gap=F(rows[n]['side'])**2-n
            pairs.append((gap,n))
    low,n=min(pairs)
    if '--explore' in sys.argv:
        under=[(m,round(float(z),5)) for z,m in pairs if z<=threshold]
        print('area',first,limit(10),len(pairs),float(low),n,under[:12])
    else:
        assert low>threshold
        print('PASS squared side minus count exceeds',threshold,'for',len(pairs),'ledger rows and the known 190.')
def main():
    assert all(rows[k*k-6]['relation']=='=' and F(rows[k*k-6]['side'])==k
               for k in range(10,32) if k!=14)
    print('PASS 21 exact table entries of the form s(k² − 6) = k')
    check(range(6,32),lambda k:k*k+1,lambda k:k+F(2,k),'s(k² + 1) > k + 2/k')
    check(range(6,32),lambda k:k*k+2,lambda k:k+F(3,k),'s(k² + 2) > k + 3/k')
    check(range(6,32),lambda k:k*k+3,lambda k:k+F(3,k),'s(k² + 3) > k + 3/k')
    check(range(7,32),lambda k:k*k+k-5,lambda k:k+F(1,2)+F(1,3*k+77),'s(k² + k − 5) > k + 1/2 + 1/(3k + 77)')
    total=0
    for k in range(6,32):
        for m in range(1,min(1000-k*k,2*k-3)+1):
            n=k*k+m
            # Above a proved count, deleting tiles gives the same lower bound.
            i=k*k+min(m,2*k-5)
            if i==190:
                # The exact12-31 verifier includes k=14.
                assert rows[138]['proof']=='exact12-31'
                lower=F(14)
            else:
                lower=F(rows[i]['side'])
            assert lower**2>n+3, (n,lower)
            if m<=2*k-4: assert lower>k+F(m+3,2*k), (n,lower)
            total+=1
    print('PASS squared side exceeds n+3 for',total,'cases, 37<=n<=1000, 1<=m<=2k-3')
    print('PASS side exceeds k+(m+3)/(2k) on the same range up to m=2k-4')
    area(6,lambda k:k*k+7,F(4))
    area(8,lambda k:k*k+k-7,F(9,2))
    area(9,lambda k:k*k+k-8,F(9,2))
    if '--explore' in sys.argv:
        area(6,lambda k:k*k+7,F(4))
        area(9,lambda k:k*k+k-8,F(9,2))
        for i in range(1,12):
            L,k=min(((F(rows[k*k+i]['side'])-k)*k,k) for k in range(6,32) if k*k+i in rows)
            print('plus',i,float(L),'at',k)
        for i in range(7,14):
            L,k=max(((k-F(rows[k*k-i]['side']))*k,k) for k in range(10,32) if k*k-i in rows)
            print('minus',i,float(L),'at',k)
if __name__=='__main__':main()
