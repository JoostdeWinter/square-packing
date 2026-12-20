"""Second arithmetic check. Read the packed Lean data in the pinned archive.
Does not read the JSON board or import contraction.py. See base/ for source.
"""
import re,tarfile,hashlib
from pathlib import Path
from fractions import Fraction as Q
root=Path(__file__).resolve().parent
raw=root/'base/FAMILY66P_c22518d8f2f4b052.tar.gz'
with tarfile.open(raw) as t:
    data=t.extractfile('lean/SqPack/SqPack/Draft/R50Board.lean').read()
assert hashlib.sha256(data).hexdigest()=='2005e9a60549c4d0c522854752687f403a304c4fe038e797c43aeb07fa002099'
f=data.decode('utf-8')
u=int(re.search(r'def unit : Nat := (\d+)',f).group(1))
def rows(name,width):
    text=f.split('def '+name+' : Array Nat := #[',1)[1].split(']',1)[0]
    def separate(a):
        s=int(a,16).to_bytes(width*8,'little')
        return [int.from_bytes(s[i:i+8],'little') for i in range(0,len(s),8)]
    return [separate(v) for v in re.findall(r'0x[0-9a-fA-F]+',text)]
cc=rows('cornerRail',100)
al=rows('wallAlong',10)
ac=rows('wallAcross',10)
cp=rows('cornerPixel',10)
wp=rows('wallPixel',10)[0]

def check(k,L,d,w,beta):
    h=k-20
    # Construct rows by concatenation and reversal.
    def pad(l,r):return l+r+l[::-1]
    wall=[pad(list(r),[v]*h) for r,v in zip(cp,wp)]
    inner=pad(wp,[u//100]*h)
    arr=wall+[inner]*h+wall[::-1]
    def penalty(a,b):
        return sum(abs(x-y) for x,y in zip(a,b))
    a=100*sum(map(sum,arr))
    v=100*(sum(penalty(arr[i],arr[i+1]) for i in range(k-1))+sum(penalty(s,s[1:]) for s in arr))
    density=100*sum(inner)
    total=0
    safe=0
    common=0
    for j in range(10*k+1):
        m=min(j,10*k-j)
        edge=cc[m] if m<100 else [x[m%10] for x in ac]
        center=al[m]*h if m<=100 else [0]*(10*h)
        rail=pad(edge,center)
        assert len(rail)==10*k
        total+=sum(rail)
        if m<=100:
            common+=10*min(center)
            ext=[rail[0]]*15+rail+[rail[-1]]*15
            safe+=sum(min(ext[i:i+31]) for i in range(10*k))
    assert Q(common,u)==Q('1.175961869')
    assert Q(safe,u)==Q(1213506207533991391,39062500000000000)+Q(common,u)*(k-29)
    assert Q(a+2*total,u)==k*k-Q(2197817169088645079,312500000000000000)
    n=k*k-d
    # Work in units of the packed reference, using the full safe integral.
    W=Q(k)-Q('21.44')-w
    e=(k-L)/(W+k*beta)
    b=e*beta
    assert (b-e**2*(Q('.13')+Q('.208')*beta))*w>e*Q('.0325')
    change=Q('.708')*b
    area=(1-b)**2*a-2*(1-b)*e*W*density+u*e**2*W*W
    area+=change*(1+2*change)*v+u*Q('.26')*Q('1.015')*e*(W+1+Q('.51')/w)
    rem=total-b*safe-common*e*(W-(W+Q('.5')+Q('.5')/w)/2)
    assert area+2*rem<n*u
    print('PASS literal',n,'>',float(L),'unused budget',round(float(n-(area+2*rem)/u),10))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Turn on assertions')
    check(29,Q('28.96767'),8,Q('3.15'),Q('.01124'))
    check(30,Q('29.96988'),8,Q('3.55'),Q('.00993'))
    check(31,Q('30.97177'),8,Q('3.95'),Q('.00888'))
    check(30,Q('29.93855'),9,Q('3.25'),Q('.01148'))
    check(31,Q('30.94244'),9,Q('3.75'),Q('.00995'))

