"""Half-integer family, exact arithmetic and optional geometry check. Python 3.10+."""
from pathlib import Path
import sys
sys.dont_write_bytecode=True
from fractions import Fraction as Q
import hashlib,sys,csv,io,subprocess
ROOT=Path(__file__).resolve().parent
if not __debug__: raise SystemExit('Enable assertions.')
M=16
D=10**10
H=116
B=5600000
SLACK=Q(322028520139,640000000000)
NESTED_SLACK=Q(429974120139,640000000000)-4*Q(B,D)*70
SUPPLEMENT=ROOT/'G70_8.68363.txt'
SHORT_SIDE=Q('8.68363')
def supplement():
    import gridverify
    n,L,mass,_=gridverify.load(SUPPLEMENT,mass_only=True)
    assert n==70 and L==SHORT_SIDE and 0<mass<70
    return 4*Q(B,D)*mass

TICK=10**12
def read():
    for line in (ROOT/'predecessor.sha256').read_text().splitlines():
        sha,name=line.split('  ',1)
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==sha,name
    data=(ROOT/'upstream/data/field16.txt').read_bytes()
    assert hashlib.sha256(data).hexdigest()=='0d51d5ce17a7559b904197557af0a518a72f648fd5c7bb664f47959f46229ed7'
    raw=[list(map(int,r.split())) for r in data.splitlines()]
    C,W=raw[:H],raw[H:]
    assert len(C)==len(W)==H and all(len(r)==H for r in C) and all(len(r)==M for r in W)
    assert all(r==r[::-1] for r in W)
    assert all(C[i][j]==C[j][i] for i in range(H) for j in range(H))
    assert min(map(min,raw))>=0 and min(map(min,W[113:]))>=D
    assert sum(map(sum,W))==H*M*D
    return C,W
def board(k,C,W,nested=False):
    assert k>=18
    N=M*k+M//2
    assert N>=2*139 and (N-2*H)%M==0
    dist=[min(j,N-1-j) for j in range(N)]
    def val(i,j):
        if i>j:i,j=j,i
        v=C[i][j] if j<H else W[i][(j-H)%M] if i<H else D
        if not nested and max(0,j-H)**2<=2*M*M and max(0,i+j-2*H)**2<=5*M*M:
            v+=B
        return v
    return [[val(i,j) for i in dist] for j in dist]
def join(row,a,b):
    # Output transition intervals only. Ordinary intervals keep the old values.
    return list(row[:a+1])+[max(row[j-1],row[j]) for j in range(a+1,b)]+list(row[b-1:])
def coefficients(f,a,b):
    assert 0<=a<b<=len(f) and b-a>=23
    v=[join(r,a,b) for r in f]
    p=sum(map(sum,f))
    q=sum(map(sum,v))
    z=sum(sum(join(r,a,b)) for r in zip(*v))
    return Q(p,M*M*D), Q(2*(q-p),M*D), Q(z-2*q+p,D)
# Vary the transition location with the transverse distance from the nearest wall.
PROFILE=((0,81),(128,84),(130,89),(132,92),(134,96),(139,100),(140,105),(141,116))
CAPS=('0.0035','0.010','0.015','0.02328','0.031')
def shape(N,delta):
    assert N>=296 and 0<delta<Q(1,M)
    def start(i):
        u=min(i,N-1-i)
        return max(v for t,v in PROFILE if t<=u)
    a=[start(i) for i in range(N)]
    # For index difference h, a transverse gap of max(h-1,0)/M is guaranteed.
    # Any index difference >=24 already gives distance at least 23/16 > sqrt(2).
    radius=[]
    for h in range(24):
        t=max(h-1,0)
        v=next(v for v in range(25) if v>M*delta and (v-M*delta)**2+t*t>=2*M*M)
        radius.append(v)
    b=[max(a[j]+radius[abs(i-j)] for j in range(max(0,i-23),min(N,i+24))) for i in range(N)]
    assert a==a[::-1] and b==b[::-1] and max(b)<=N
    for i in range(N):
        for j in range(max(0,i-23),min(N,i+24)):
            gap=b[i]-a[j]
            assert gap>=radius[abs(i-j)]
    if delta==Q('0.0035'):
        assert max(b)==139 and all(a[i]==116 and b[i]==139 for i in range(141,N-141))
    return a,b
def bent(f,delta):
    a,b=shape(len(f),delta)
    v=[join(row,x,y) for row,x,y in zip(f,a,b,strict=True)]
    p=sum(map(sum,f))
    q=sum(map(sum,v))
    # Transition j sits at x in [j/M,j/M+d). Clamp j=N to N-1.
    z=sum(sum(join(row,x,y)) for row,x,y in zip(zip(*v,strict=True),a+a[-1:],b+b[-1:],strict=True))
    return Q(p,M*M*D),Q(2*(q-p),M*D),Q(z-2*q+p,D)
def formula(k):
    return Q(k*k+k-5)-SLACK,2*k+Q(4854259924903,40000000000),Q(150110722239,10**10)
def uniform():
    t=4*18+241
    c0,c1,c2=formula(18)
    assert Q(1,t)<Q('0.0035')
    assert c2>0 and SLACK*t>c1+c2/t
    assert 4*SLACK>2
    base,d1,d2=nested_formula(18)
    den=Q('3.884')*18+Q('235.7')
    assert Q(1,den)<Q('0.0035')
    assert den<4*18+234
    assert d2>0 and NESTED_SLACK*den>d1+d2/den
    assert Q('3.884')*NESTED_SLACK>2
    assert fits(Q('0.0035'))
    print('PASS uniform inequalities')
def nested_formula(k):
    return Q(k*k+k-5)-Q(429974120139,640000000000),2*k+Q(4853481524903,40000000000),Q(150105122239,10**10)
def fits(d):
    rem=SHORT_SIDE-Q(H,M)-d
    return rem>0 and rem*rem>=2
def valid(seam,n,coeff,d):
    a,b,cap,nested=seam
    c0,c1,c2=coeff
    if not 0<d<Q(1,M):return False
    if nested and not fits(d):return False
    if cap:
        if d>Q(cap):return False
    elif Q(b-a,M)-d<=0 or (Q(b-a,M)-d)**2<2:return False
    return c0+c1*d+c2*d*d<n
def best(seam,n,coeff):
    assert coeff[0]<n and min(coeff[1:])>0
    low,high=0,TICK//M
    while high-low>1:
        mid=(low+high)//2
        if valid(seam,n,coeff,Q(mid,TICK)):low=mid
        else:high=mid
    d=Q(low,TICK)
    assert valid(seam,n,coeff,d)
    assert not valid(seam,n,coeff,Q(low+1,TICK))
    return d
def dec(x):
    num=x*TICK
    assert num.denominator==1
    i,j=divmod(num.numerator,TICK)
    return f'{i}.{j:012d}'
def run():
    C,W=read()
    uniform()
    out=[]
    addon=supplement()
    for k in range(18,32):
        variants={}
        for nested in (False,True):
            f=board(k,C,W,nested)
            for a,b in [(81,104),(80,104),(81,105)]:
                variants[a,b,'',nested]=coefficients(f,a,b)
            for cap in CAPS:variants[0,0,cap,nested]=bent(f,Q(cap))
            assert variants[0,0,'0.0035',nested]==(nested_formula(k) if nested else formula(k))
        for key,(c0,c1,c2) in list(variants.items()):
            if key[-1]:variants[key]=(c0+addon,c1,c2)
        for j in range(9):
            n=k*k+k-5+j
            d,seam=max((best(seam,n,c),seam) for seam,c in variants.items())
            a,b,cap,nested=seam
            c0,c1,c2=variants[seam]
            mass=c0+c1*d+c2*d*d
            assert d>1/(Q("3.884")*k+Q("235.7"))>Q(1,4*k+234)>Q(1,84*k+42)
            out.append(dict(n=n,side=dec(k+Q(1,2)+d),k=k,j=j,a=a,b=b,mass=mass,slack=n-mass,cap=cap,supplement="G70" if nested else "beta"))
    s=io.StringIO()
    w=csv.DictWriter(s,fieldnames=out[0].keys(),lineterminator='\n')
    w.writeheader()
    w.writerows(out)
    path=ROOT/'endpoints.csv'
    if path.exists():assert path.read_text()==s.getvalue()
    else:path.write_bytes(s.getvalue().encode())
    print('PASS',len(out),'exact joined-mass checks and one-tick negative controls')
if __name__=='__main__':
    run()
    if '--geometry' in sys.argv:
        subprocess.run([sys.executable,'-B',ROOT/'upstream/verify.py','rectangles','--workers','1'],check=True)
        subprocess.run([sys.executable,'-B',ROOT/'supplement.py'],check=True)
    else:print('Arithmetic only. Use --geometry to replay prior local field coverage.')
