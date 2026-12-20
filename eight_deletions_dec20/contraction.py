"""Exact coefficient checks for the contraction proof. Python 3.10+ standard library.
The separate reference computation checks the one-tile cover.
"""
from pathlib import Path
from fractions import Fraction as Q
import hashlib, json, tarfile
from collections import Counter
import sys
ROOT=Path(__file__).resolve().parent
BASE=ROOT/'base'
SIG=Q(2197817169088645079,312500000000000000)
H=Q('1.175961869')

def read():
    data=(BASE/'incumbent.board.json').read_bytes()
    archive=BASE/'FAMILY66P_c22518d8f2f4b052.tar.gz'
    assert hashlib.sha256(data).hexdigest()=='923dac7316257cad3248797fb6646a9b252202c57d8a1011e7e0d46c343fc3e8'
    assert hashlib.sha256(archive.read_bytes()).hexdigest()=='c22518d8f2f4b052e729caa9f2618a6e341820dc83304d3319a56f893463de47'
    with tarfile.open(archive) as ar:
        assert data==ar.extractfile('work/r49_astra/incumbent.board.json').read()
    z=json.loads(data)
    assert Q(z['saving'])==SIG and z['depth']==z['wall']['height']==10
    u=z['unit'];w=z['wall']; scale=u//z['corner_unit']
    assert u==100*w['unit']==z['corner_unit']*scale
    patch,extra=Counter(),Counter()
    for i,j,v in z['repairs']:
        for a,b in {(i,j),(j,i)}:patch[a,b]+=v
    for i,j,v in z['line_additions']:extra[i,j]+=v
    def pixel(i,j):
        a,b=sorted((i,j))
        if b<10:return 100*(scale*z['corner_pixels'][a][b]+patch[a,b])
        return 100*w['area'][a] if a<10 else u
    def line(i,j):
        if i<100 and j<100:return scale*z['corner_segments'][i][j]+extra[i,j]
        if j>=100:
            if i>100:return 0
            return 50*w['horizontal'][i][min(j%10,9-j%10)]
        f=min(i%10,(-i)%10)
        return w['transverse'][j][f]*(100 if f in (0,5) else 50)
    # The array stores mass on a tenth, so a line density is 10*line/u.
    wall=[pixel(i,11) for i in range(10)]
    assert 0<=min(wall) and sorted(wall)==wall and max(wall)<=u
    assert 20-2*Q(sum(wall),u)==Q('13.856049158')
    assert all(line(i,j)==line(i,j+10)==line(i,j+20) for i in range(101) for j in range(100,110))
    assert 20*sum(min(line(i,j) for j in range(100,110)) for i in range(101))==H*u
    def compute(k):
        assert k>=23
        p=[[pixel(min(x,k-1-x),min(y,k-1-y)) for x in range(k)] for y in range(k)]
        assert all(min(row)>=0 for row in p)
        A=sum(map(sum,p))
        V=2*sum(abs(a-b) for row in p for a,b in zip(row,row[1:]))
        m=10*k; total=low=0
        for y in range(m+1):
            row=[line(min(y,m-y),min(x,m-1-x)) for x in range(m)]
            assert min(row)>=0
            total+=sum(row)
            if min(y,m-y)<=100:
                low+=sum(min(row[max(0,j-15):j+16]) for j in range(m))
        assert Q(A+2*total,u)==k*k-SIG
        return Q(A,u),Q(V,u),Q(low,u)
    return compute

def coeff(k,w,beta):
    r=k-31
    A=Q(1819128491899484409,6250000000000000)+Q('34.287901684')*r+r*r
    V=Q(428685403287138747,6250000000000000)+Q('3.999999948')*r
    J=Q(31)+(k-29)*H
    S=k-Q('13.856049158')
    W=k-Q('21.44')-w
    M=W+beta*k
    C=beta*(A+J)+W*S-Q('.354')*beta*V
    C-=Q('.13')*Q('1.015')*(W+1+Q('.51')/w)
    C+=H*(W-Q('.5')*(W+Q('.5')+Q('.5')/w))
    D=beta**2*A+2*beta*W*S+W*W+2*(Q('.708')*beta)**2*V
    return M,C,D,A,V,J

def condition(k,w,b,e):
    assert k>=29 and 0<w and 2*w+Q('21.44')<=k
    assert 0<e<=Q('.015') and 0<b<=Q('.014')
    assert b>Q('.0325')/w+e*(Q('.13')+Q('.208')*b)
    assert Q('.708')/(1-(1+b)*e)<Q('.72')
    assert (1-(1+b)*e)*Q('.51')>Q('.5')
    assert k-Q('21.44')-w>Q('.5')+Q('.5')/w

cases=[
    (29,8,'3.15','.01124','28.96767','28.9674'),
    (30,8,'3.55','.00993','29.96988','29.96772'),
    (31,8,'3.95','.00888','30.97177','30.97000'),
    (30,9,'3.25','.01148','29.93855','29.934959854'),
    (31,9,'3.75','.00995','30.94244','30.93872')]

def finite(k,d,w,b,L,previous):
    w,b,L,previous=map(Q,(w,b,L,previous))
    M,C,D,*_=coeff(k,w,b)
    e=(k-L)/M
    condition(k,w,b,e)
    margin=2*e*C-e**2*D-d+SIG
    assert L>previous and margin>0,(k,d,float(margin))
    waste=L**2-(k*k-d)
    if d==8:assert waste > (Q(25,4) if k>=31 else Q(49,8))
    print('PASS',k*k-d,'>',float(L),' e',e,' margin',round(float(margin),10),' endpoint waste',round(float(waste),10))
    return margin

def positive(name,fun,k,degree):
    values=[fun(k+i) for i in range(degree+3)]
    result=[]
    for i in range(degree+1):
        assert values[0]>0,(name,k,i,values[0])
        result.append(values[0])
        values=[b-a for a,b in zip(values,values[1:])]
    assert all(x==0 for x in values)
    print('PASS',name,'from',k,'forward differences',*(str(x) for x in result))

def family():
    w=Q(4)
    beta=Q('.010')
    M=coeff(32,w,beta)[0]
    condition(32,w,beta,1/(12*M))
    def test(k):
        M,C,D,*_=coeff(k,w,beta)
        return 24*M*(C-(k-14)*M)-D
    positive('uniform coefficient k-14',test,32,2)
    for d,alpha in ((8,Q(7,8)),(9,Q(7,4))):
        assert 32*(d-SIG)<2*alpha*(32-14)
        print('PASS',d,'deletions, s > k - ('+str(alpha)+')/k for k >= 32')

def main():
    if not __debug__:raise SystemExit('Turn on assertions')
    assert Q('.708')**2>Q(1,2) and (1+2*Q('.208'))**2>2
    # max sin(theta)*(cos(theta)-sin(theta))^2 at 1-3t-2t^2=0.
    a,b=Q('.28077'),Q('.28078')
    assert 1-3*a-2*a*a>0>1-3*b-2*b*b
    assert (b*(1-a)**2)**2 < Q('.13')**2*(1+a*a)**3
    assert Q('.708') < Q('.72') and Q('1.44')**2>2/(1-Q('.015')*Q('1.014'))**2
    compute=read()
    base=compute(29)[2]
    for k in (29,30,31,32,33,40,52):
        A,V,J=coeff(k,Q(3),Q('.012'))[3:]
        a,v,j=compute(k)
        assert A==a and V==v and j>=J and (j-base)==(k-29)*H
    print('PASS board. Sigma =',SIG, 'H =',H,'J(29) =',base)
    for row in cases:finite(*row)
    family()
    print('PASS contraction arithmetic')
if __name__=='__main__':main()
