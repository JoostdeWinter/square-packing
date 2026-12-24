"""One-sided bound on the angular variation of the periodic strip envelope.
Everything that affects acceptance is integer arithmetic. See Strip-Contraction.pdf.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib,sys,time
D=2**32
S=12*2**26
DEN=2*S**6
G=2*S*S
Q=S*S
def need(test,why):
    if not test:raise ValueError(why)
def ceildiv(x,y):return -((-x)//y)

def density(file):
    words=iter(Path(file).read_text().split())
    need([next(words) for _ in range(4)]==['COVER','12','12',str(D)],'header')
    m=[];bands=[]
    for a in range(13):
        for b in range(a+1):
            need((next(words),int(next(words)),int(next(words)))==('B',a,b),'order')
            p=[int(next(words)) for _ in range(144)]
            rails=[int(next(words)) for _ in range(24)]
            need(min(p+rails)>=0,'negative component')
            if a==12 and b<12:
                # The first coordinate is the periodic direction.
                bands.append(min(rails[12:]))
                m.extend(min(p[12*i+j] for i in range(12)) for j in range(12))
            if a==b==12:need(min(p)==max(p)==D,'central density')
    need(next(words,None) is None and len(m)==144,'table length')
    need(bands[0]==0 and len(bands)==12,"line readings")
    return m,bands

def interval(L,H):
    # p = tan(angle/2), scaled by S. Outward bounds on s,c,t,a=c-s,B=c+s.
    sl=2*L*Q//(Q+L*L)
    sh=ceildiv(2*H*Q,Q+H*H)
    cl=(Q-H*H)*S//(Q+H*H)
    ch=ceildiv((Q-L*L)*S,Q+L*L)
    tl=2*L*Q//(Q-L*L)
    th=min(S,ceildiv(2*H*Q,Q-H*H))
    al=max(0,cl-sh)
    ah=ch-sl
    # B is increasing up to pi/4. Use a loose upper bound if H overshoots.
    bl=(Q+2*L*S-L*L)*S//(Q+L*L)
    bh=ceildiv((Q+2*H*S-H*H)*S,Q+H*H) if H*H+2*H*S<=Q else ceildiv(1414214*S,1000000)
    return sl,sh,tl,th,al,ah,bl,bh,G*al*tl*tl,G*ah*th*th,al*al*tl,ah*ah*th

def positive(v,w,ang):
    # 0 <= v <= w, in units of 1/S. Returned endpoints have denominator DEN.
    sl,sh,tl,th,al,ah,bl,bh,lo,hi,rl,rh=ang
    if 2*v>=bh:return 0,0
    if 2*w<=al:return lo*v,hi*w
    # The ramp, including a possible zero beyond the ramp.
    r=max(0,min(S,(bl-2*w)*S//(2*sh))) if sh else 0
    u=min(S,ceildiv((bh-2*v)*S,2*sl)) if sl else S
    m=S+tl
    if 2*m*r>=Q:
        z=r*(m*r-Q)
    elif 2*m*u<=Q:
        z=u*(m*u-Q)
    else:
        z=-ceildiv(Q*Q,4*m)
    m=S+th
    zz=max(r*(m*r-Q),u*(m*u-Q))
    lower=(rh if z<0 else rl)*z
    upper=(rh if zz>0 else rl)*zz
    if 2*w>=bl:lower=min(lower,0);upper=max(upper,0)
    if 2*v<=ah:lower=min(lower,lo*v);upper=max(upper,hi*min(w,(ah+1)//2))
    return lower,upper

def bound(l,h,ang,jumps):
    tot=0
    for p,d in jumps:
        a=p-h;b=p-l
        if a>=0:
            x,y=positive(a,b,ang)
        elif b<=0:
            x,y=positive(-b,-a,ang);x,y=-y,-x
        else:
            x,y=positive(0,max(-a,b),ang)
            y=max(y,-x);x=-y
        tot+=d*(y if d>0 else x)
    return tot


def line_upper(l,h,a,bands):
    # For a horizontal line consider the central derivative and every
    # possible cap. The central derivative is nonpositive. On the cap
    # use a*(1-t)*(2*(1+t)*r-1)/2 <= 1/2. All uppers use scale DEN.
    sl,sh,tl,th,al,ah,bl,bh,*_=a
    val=0
    for p,d in bands:
        v=max(p-h,l-p,0);w=max(abs(l-p),abs(h-p))
        if 2*v>bh:continue
        # Always include the central branch if it can be reached.
        top=-2*al*tl*tl*S**3 if 2*v<=ah else -DEN
        if 2*w>=bl:top=max(0,top)
        if 2*w>=al:
            u=min(S,ceildiv((bh-2*v)*S,2*sl)) if sl else S
            part=2*(S+th)*u-Q
            cap=(ah*(S-tl) if part>=0 else al*(S-th))*part*Q
            top=max(top,min(DEN//2,cap))
        val+=d*top
    return val

def certify(m,bands,prices,step,verbose=False):
    arr=[0]+m+[D]
    jumps=[(i*(S//12),y-x) for i,(x,y) in enumerate(zip(arr,arr[1:])) if x!=y]
    need(len(prices)*step==13*S,'bin partition')
    visits=leaves=depth=0
    for i,price in enumerate(prices):
        left=max(S//2,i*step);right=min((i+1)*step,51*S//4)
        if left>=right:continue
        used=[(p,d) for p,d in jumps if left-3*S//4<=p<=right+3*S//4]
        lines=[(p*S,d) for p,d in enumerate(bands) if d and left-3*S//4<=p*S<=right+3*S//4]
        stack=[(left,right,0,S//2,0)]
        critical=0
        while stack:
            l,h,L,H,k=stack.pop()
            if L*L+2*L*S>Q:continue
            visits+=1;depth=max(k,depth)
            a=interval(L,H)
            if 2*h<a[6]:continue  # a tile centre has clearance >= (c+s)/2
            val=bound(l,h,a,used)+line_upper(l,h,a,lines)
            if 1000*val<=price*DEN*D:
                leaves+=1;critical=max(critical,val)
                continue
            if max(h-l,H-L)<=1:
                raise ArithmeticError((i,l/S,h/S,L/S,H/S,val/(DEN*D),price/1000))
            if h-l>=2*(H-L) or H-L<=1:
                u=(l+h)//2;stack.extend([(u,h,L,H,k+1),(l,u,L,H,k+1)])
            else:
                u=(L+H)//2;stack.extend([(l,h,u,H,k+1),(l,h,L,u,k+1)])
        if verbose:print('bin',i,'ceiling',price,'permille, visited',visits,'depth',depth,flush=True)
    print(f'Turn estimate passed. {visits:,} boxes visited, {leaves:,} certified leaves, maximum depth {depth}.')
    return visits,leaves,depth
file=Path(__file__).resolve().parents[1]/'certificates/cover_c8.txt'
prices=[
    0, 0, 0, 0, 0, 0, 0, 0, 80, 80, 80, 80, 80, 80, 80, 80,
    80, 80, 80, 80, 87, 88, 85, 63, 56, 56, 56, 56, 56, 56, 56, 56,
    56, 56, 56, 56, 56, 56, 53, 39, 33, 33, 33, 33, 33, 33, 33, 33,
    33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 32, 32, 32, 32, 32,
    32, 32, 32, 32, 32, 32, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30,
    30, 30, 30, 30, 30, 30, 30, 26, 26, 26, 26, 26, 26, 26, 26, 26,
    26, 26, 26, 26, 26, 26, 26, 22, 22, 22, 22, 20, 20, 20, 20, 20,
    20, 20, 20, 20, 20, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19,
    19, 19, 19, 19, 19, 18, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15,
    15, 15, 15, 15, 15, 15, 14, 11, 11, 11, 11, 11, 11, 11, 11, 11,
    11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11,
    11, 11, 11, 11, 11, 11, 11, 11, 17, 19, 19, 18, 13, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 6, 2, 0, 0, 0, 0, 0, 0,
]
step=S//16
if __name__=='__main__':
    m,bands=density(file)
    print('one wall',F(sum(m)+12*sum(bands),12*D),flush=True)
    tick=time.process_time();certify(m,bands,prices,step,'--verbose' in sys.argv)
    print('CPU seconds',round(time.process_time()-tick,3))
