"""Exact arithmetic for the strip contraction. Run with Python 3.10+.
The global covering premise is separate. See Strip-Contraction.pdf and ../issue1399.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib,sys,time
from turn import D,S,need,certify,prices,density,step,file
base=Path(__file__).parent.resolve()
digest='53ee92fa5f79652052f2798d2f90ecc67f8d60701cf9f74be3d6655220ee8ff7'
sigma=F(4950281786640,618475290624)
previous=F(2197817169088645079,312500000000000000)
def envelope(prices):
    need(step*len(prices)==13*S and S%step==0,'price partition')
    z=S//step
    need(z%4==0 and min(prices)>=0,'quarter endpoints')
    # Centres run from 1/2 to 12+3/4. Each interval expands by 3/4.
    halo=3*z//4
    lo=z//2
    hi=12*z+halo
    a=[max(prices[max(lo,i-halo):min(hi,i+halo+1)],default=0) for i in range(hi+halo)]
    return F(sum(a),1000*z)
def common():
    from projection import guards
    guards()
    need(hashlib.sha256(file.read_bytes()).hexdigest()==digest,'wrong periodic table')
    need(sigma>8 and sigma>F('8.00400899'),'mass')
    m,bands=density(file)
    R=F(sum(m)+12*sum(bands),12*D)
    I=envelope(prices)
    need(R==F(3646939895,1073741824) and R>F('3.396') and I==F(1867,4000) and I<F('.467'),'strip constants')
    return m,bands,R,I
rho=F('.82')
def shift(w,lam,e,beta):
    return 3*e/(16*w*w*lam)+e*(1+beta)/(4*w*lam)
def margin(k,j,w,d,beta,e,L,R,I):
    b=e*beta
    lam=1-b-e
    need(k>=28 and j>=1 and w>=1 and 0<d<=F('.75') and 2*w<=k-24-2*rho,'ramp width')
    need(beta>0 and 0<e and lam>=F('.95') and 2*(d*lam)**2>1,'radius')
    need(w*beta*lam>F('.0108'),'projection guard')
    W=k-24-2*rho-w
    T=W+beta*(k-24-4*d)
    M=W+beta*k
    J=k-24+2*R
    G=k-24-2*rho+F('1.05')+2*d
    loss=2*I*(W-e*(W-w/3)+1/(4*w*lam)+G*shift(w,lam,e,beta))/(lam-e)
    a=sigma+2*e*(T*J-loss)-(e*T)**2-(8+j)
    need(a>0,'mass shortfall')
    need(k-e*M>L,'claimed endpoint')
    return a,k-e*M-L
def uniform(k0,a,r,w,beta,em):
    d=F('.74')
    lam=1-em*(1+beta)
    need(w>=1 and lam>=F('.95') and 2*(d*lam)**2>1 and w*beta*lam>F('.0108'),'uniform shape')
    def expr(k):
        W=k-24-2*rho-w; M=W+beta*k; T=W+beta*(k-24-4*d)
        G=k-24-2*rho+F('1.05')+2*d
        B=2*F('.467')*(W+1/(4*w*lam)+G*shift(w,lam,em,beta))/(lam-em)
        need(W>=w and 0<T<=M and em*M>=F(1,2*r),'uniform range')
        return T*(k-F('17.208'))-B-M*F(1,4*r)-M*(k-a)
    v=expr(k0);u=expr(k0+1)-v
    need(v>0 and u>0 and expr(k0+2)==v+2*u,'uniform affine comparison')
    need((8-previous)*r>a-F('13.864'),'comparison to 1379')
    print(f'k >= {k0}, a = {a}, r = {r}, comparison intercept {v}, slope {u}.')
def cases():
    with (base/'cases.tsv').open(encoding='ascii') as f:
        next(f)
        for row in f:
            k,j,*v=row.split()
            yield (int(k),int(j),*map(F,v))
def main():
    start=time.process_time()
    m,bands,R,I=common()
    print('Wall integral',R,'one-wall turn envelope integral',I,flush=True)
    certify(m,bands,prices,step,'--verbose' in sys.argv)
    uniform(30,F('19.10'),6,F(2),F('.0057'),F('.038'))
    uniform(32,F('18.69'),5,F(3),F('.0038'),F('.031'))
    seen=set()
    for k,j,w,d,beta,e,L,prior in cases():
        n=k*k-8-j
        need(n not in seen and L>prior,'row index or comparison')
        seen.add(n)
        a,b=margin(k,j,w,d,beta,e,L,R,I)
        print(f's({n}) > {float(L):.6f}, gain {float(L-prior):.9f}, mass margin {float(a):.8g}, side margin {float(b):.8g}')
    need({775,832,891,951,952,1014,1015}==seen,'missing test cases')
    print('PASS for the strip estimates and endpoint arithmetic in %.3f CPU seconds.'%(time.process_time()-start))
    print('The written geometry and the periodic covering theorem are external premises.')
if __name__=='__main__':main()
