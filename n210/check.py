"""Verify one or more exact algebraic packings. Python standard library only."""
import json,sys,math
from fractions import Fraction as F
from system261 import equations,polynomials

def require(test,reason):
    if not test: raise ValueError(reason)

def inverse_seed(J):
    # Floating point only proposes a preconditioner. Exact integer tests follow.
    n=len(J)
    aug=[row+[float(i==j) for j in range(n)] for i,row in enumerate(J)]
    for i in range(n):
        k=max(range(i,n),key=lambda j:abs(aug[j][i]))
        aug[i],aug[k]=aug[k],aug[i]
        p=aug[i][i]
        a=aug[i]=[x/p for x in aug[i]]
        for j in range(n):
            v=aug[j][i]
            if j!=i and v:aug[j]=[x-v*y for x,y in zip(aug[j],a)]
    return [r[n:] for r in aug]

def root(d):
    active,sys=equations(d)
    scale=d['scale'];X=d['root'];n=len(sys)
    require(n==len(X)>0 and active[0]==0 and scale>0,'shape')
    require(all(type(x)==int for x in X) and type(scale)==int,'data types')
    degree=max(len(m) for p in sys for m in p)
    den=scale**degree
    def numerator(p):
        return sum(c*math.prod(X[i] for i in m)*scale**(degree-len(m)) for m,c in p.items())
    f=[numerator(p) for p in sys]
    J=[{i:numerator(q) for i,q in p.grad().items()} for p in sys]
    K=10**22
    B=[[round(x*K) for x in row] for row in inverse_seed([[row.get(i,0)/den for i in range(n)] for row in J])]
    res=max(abs(sum(a*b for a,b in zip(row,f))) for row in B)
    norm=max(sum(map(abs,row)) for row in B)
    err=0
    for i,row in enumerate(B):
        e=[0]*n;e[i]=K*den
        for a,p in zip(row,J):
            if a:
                for j,v in p.items():e[j]-=a*v
        err=max(err,sum(map(abs,e)))
    # Bound the sum of absolute second partials for each polynomial over the whole box.
    M=2+max(abs(x)//scale for x in X)
    H=max(sum(abs(c)*len(m)*(len(m)-1)*M**(len(m)-2) for m,c in p.items() if len(m)>=2) for p in sys)
    rad=F(1,10**78)
    r=F(res,K*den)
    q=F(err,K*den)+F(norm*H,K)*rad
    require(q<F(1,2) and r<rad/2,'Banach contraction failed')
    print(f'  {n} equations, degree <= {degree}, residual after preconditioning {float(r):.2e}, Lipschitz bound {float(q):.2e}')
    y=iter(X);v=[]
    for i,x in enumerate(d['other']):
        if i in active:
            require(x is None,'unfixed variable')
            v.append(F(next(y),scale))
        else:
            require(type(x)==int,'fixed variable')
            v.append(F(x,scale))
    require(max(active)<len(v),'missing variable')
    return v,rad

def geometry(d,v,rad):
    N=d['n'];L=v[0];frames=d['frames'];terms=d['terms']
    require(len(frames)==N>0 and len(terms)==2*N,'count')
    require(0<L<32 and all(0<=g<len(v) for g in frames),'size')
    centered=d.get('centered',False)
    if not centered:terms=[[k,b,1,0] for k,b in terms]
    require(all(-1<=k<len(v) and type(b)==int and g in (-1,1) and h in (-1,0,1) for k,b,g,h in terms),'terms')
    A=[];Z=[];Q=[];T=[]
    for i,g in enumerate(frames):
        t=v[g] if g else F(0)
        c=(1-t*t)/(1+t*t);s=2*t/(1+t*t)
        a,b=[(e*v[k] if k>=0 else F(0))+F(u,2)+l*L/2 for k,u,e,l in terms[2*i:2*i+2]]
        require(abs(t)<1 and max(abs(a),abs(b))<40,'size of coordinates')
        A.append((c,s));Z.append((a,b));T.append(t)
        pivot=d.get('pivot',0)
        require(type(pivot)==int and (centered or pivot==0),'pivot')
        offset=(L+pivot)/2 if centered else 0
        Q.append((a*c-b*s+offset,a*s+b*c+offset))
    # With |delta t| <= rad, |delta c| and |delta s| <= 2 rad.
    # Local coordinates vary by <= 1.5 rad. World centre components vary by < 200 rad.
    # Each box slack changes by < 205 rad, each separation slack by < 2000 rad.
    guard=10000*rad
    W=set();P=set()
    for i,k,j,sg in d['walls']:
        c,s=A[i]
        require(k in (0,1) and j in (0,1) and sg in (-1,1) and c>guard and s*sg>guard,'wall contact signs')
        W.add((i,k,j))
    for i,j,k,w,a,b in d['pairs']:
        c,s=A[i];C,U=A[j]
        require(k in (0,1) and w in (-1,1) and a in (-1,1) and b in (-1,1),'pair contact indices')
        require(a*(c*C+s*U)>guard and b*(c*U-s*C)>guard,'pair contact signs')
        P.add(tuple(sorted((i,j))))
    wall_eq=pair_eq=0
    for i,(x,y) in enumerate(Q):
        c,s=A[i];h=(abs(c)+abs(s))/2
        for k,r in enumerate((x,y)):
            for j,gap in enumerate((r-h,L-r-h)):
                if gap>guard:continue
                key,b,e,l=terms[2*i+k]
                equality=frames[i]==0 and ((key,b+pivot,l)==((-1,-1,1) if j else (-1,1,-1)) if centered else (key,b)==((0,-1) if j else (-1,1)))
                require(equality or (i,k,j) in W,('wall',i,k,j,float(gap)))
                wall_eq+=1
        for j in range(i+1,N):
            dx=Q[j][0]-x;dy=Q[j][1]-y
            if max(abs(dx),abs(dy))>2:continue
            if (i,j) in P:pair_eq+=1;continue
            if frames[i]==frames[j] and any(terms[2*i+k][0]==terms[2*j+k][0] and terms[2*i+k][2:]==terms[2*j+k][2:] and abs(terms[2*i+k][1]-terms[2*j+k][1])>=2 for k in (0,1)):
                pair_eq+=1;continue
            C,U=A[j]
            gap=max(abs(dx*c+dy*s),abs(dy*c-dx*s),abs(dx*C+dy*U),abs(dy*C-dx*U))-(1+abs(c*C+s*U)+abs(c*U-s*C))/2
            require(gap>guard,('pair',i,j,float(gap)))
    print('  checked',N*(N-1)//2,'pairs and',4*N,'wall inequalities')
    print('  wall equalities',wall_eq,'exact pair separations via contacts or shared coordinates',pair_eq)
    return L

def rounded(x,digits,ceil):
    m=10**digits
    v= -((-x*m)//1) if ceil else x*m//1
    return str(v//m)+'.'+str(v%m).zfill(digits)
def run(fn):
    d=json.load(open(fn));print(fn)
    v,r=root(d)
    L=geometry(d,v,r)
    print('  PASS',d['n'],'squares. The exact construction side is in')
    print('  ['+rounded(L-r,79,False)+', '+rounded(L+r,79,True)+']')
    return L,r
if __name__=='__main__':
    for fn in sys.argv[1:]:run(fn)
