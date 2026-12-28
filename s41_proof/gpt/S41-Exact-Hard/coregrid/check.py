"""Exact grid and separator audit followed by the BA and BB certificates."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import math,json,struct,time,sys
if __package__:
    from . import caps
else:
    import caps
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent if (HERE.parent/'grid_192_48.h').is_file() else HERE.parent/'S41-6925'
SIDE='6.92669309446881'
H=Q(SIDE)/2
M=4_000_000
CUT=list(map(int,(ROOT/'grid_192_48.h').read_text().split('={')[1].split('}')[0].split(',')))
def verify(x,*msg):
 if not x:raise ValueError(msg)
verify(len(CUT)==193 and CUT[0]==0 and CUT[-1]==4096 and all(0<b-a<=34 for a,b in zip(CUT,CUT[1:])))
def J(p,k=1):
 a,b=p
 return ((a,b),(-b,a),(-a,-b),(b,-a))[k%4]
def dots(v,p):return v[0]*p[0]+v[1]*p[1]
def relative(p,n):return dots(n,p),dots(J(n),p)
E=(Q(4,5),Q(3,5))
def endpoint(i,k,side):
 v=CUT[k+side]
 return 4096**2-v*v,8192*v,4096**2+v*v
@lru_cache(None)
def slope(k):
 verify(0<=k<=192)
 a,b,_=endpoint(0,k,0)
 return Q(4*b-3*a,4*a+3*b)
def checkcaps(file,H):
 verify(caps.HLO<=H<=caps.HMAX)
 z,bins=caps.read(file,CUT)
 caps.pair(38,24,'xy',[24,20,16,11],[[24,23],[20,19],[16,15],[11,10]],z)
 caps.pair(30,22,'yx',[22,21,20,19],[[22,18,13],[21,17,12],[20,16,11],[19,15,10]],z)
 caps.pair(26,14,'xy',[14],[[14,13,12,11,10]],z)
 caps.pair(26,8,'flip',[8],[[8]],z)
 caps.pair(36,25,'xy',[25,23,19,15,10],[[25],[23],[19],[15],[10]],z)
 caps.bottom(z)
 caps.top(z)
 return caps.possible_B(z[38],bins,CUT,H)[0]
def read(file):
 data=file.read_bytes();p=0;z={i:{}for i in range(26,41)}
 while p<len(data):
  i,k,n,l=struct.unpack_from('<iiii',data,p);p+=16
  verify(0<=i<41 and 0<=k<192 and 3<=n<=16 and i==l)
  v=struct.unpack_from('<%df'%(2*n),data,p);p+=8*n
  if i not in z:continue
  verify(k not in z[i]and all(x==int(x) and abs(x)<14000000 for x in v))
  z[i][k]=list(zip(map(int,v[:n]),map(int,v[n:])))
  verify(0<k<191 and -Q('.29')<=slope(k)<slope(k+1)<=Q('.29'))
  verify(slope(k+1)-slope(k)<Q('.0101'))
 verify(all(z.values()))
 return z
def fine_axis(P,i,j,k):
    targets={u:[endpoint(j,u,s)for s in (0,1)]for u in P[j]}
    for r,src in P[i].items():
        A,B=endpoint(i,r,0),endpoint(i,r,1)
        proj=[]
        for a,b,c in (A,B):
            x,y=J((a,b),k)
            proj.append((x,y,a,b,c,min(x*m+y*n for m,n in src)))
        for u,target in P[j].items():
            C,D=targets[u]
            same=A[0]*D[1]>=A[1]*D[0]and B[0]*C[1]<=B[1]*C[0]
            for x,y,a,b,c,lo in proj:
                v=2*(max(x*m+y*n for m,n in target)-lo)
                if same:
                    if v*10000>=2*9999*M*c:return False
                else:
                    for m,n,r0 in (C,D):
                        if v*10000*r0>=M*(9999*c*r0+10000*(a*m+b*n+abs(a*n-b*m))):return False
    return True

def axis_check(z,pairs):
 for i,j,k in pairs:
  verify(i<j and i in z and j in z and k in range(4))
  opt={1,2} if (i,j)==(29,31) else {k}
  verify(k in opt)
  for a in range(4):
   if a in opt:continue
   verify(fine_axis(z,i,j,a),'separator',i,j,a)
   verify(fine_axis(z,j,i,(a+2)%4),'separator',j,i,a)
 print('PASS directed axes for',len(pairs),'direction triples.')
@lru_cache(None)
def angles(k):
    vals=[]
    for s in (0,1):
        a,b,r=endpoint(31,k,s)
        N,D=4*b-3*a,4*a+3*b
        verify(a>0 and b>0 and D>0 and 2*abs(N)<D)
        vals.append((N,D,r,a+b))
    gap=Q(vals[1][0],vals[1][1])-Q(vals[0][0],vals[0][1])
    verify(gap>0)
    return vals,gap*gap/16

class Pose:
    def __init__(p,sectors):
        p.sectors=sectors
        p.lo=1;p.hi=-1
        p.ext={}
        for k,points in sectors.items():
            vals,err=angles(k)
            p.lo=min(p.lo,Q(*vals[0][:2]))
            p.hi=max(p.hi,Q(*vals[1][:2]))
            ext=[]
            for a,b in [(4,3),(-3,4)]:
                q=[a*x+b*y for x,y in points]
                ext.append((min(q),max(q)))
            p.ext[k]=ext
        p.cache={}

    def projection(p,k,m):
        if (k,m)in p.cache:return p.cache[k,m]
        high=-20;low=20
        for t,ext in p.ext.items():
            l,h=ext[k%2]
            if k%4>=2:l,h=-h,-l
            for N,D,r,_ in angles(t)[0]:
                high=max(high,Q(2*r*h+M*(m*N-D),10*r*M))
                low=min(low,Q(2*r*l+M*(m*N+D),10*r*M))
        p.cache[k,m]=high,low
        return high,low

    def minimum(p,f):
        if not any(f):return 0
        A,B,C,D,X,Y,W=f
        verify(D>=0 and W>=0)
        result=None
        for k,points in p.sectors.items():
            vals,err=angles(k)
            for n,d,r,z in vals:
                t=Q(n,d)
                a=Q(A*(4*d-3*n)+B*(-3*d-4*n)+5*X*d,5*M*d)
                b=Q(A*(3*d+4*n)+B*(4*d-3*n)+5*Y*d,5*M*d)
                base=C*t+Q(5*D*r,2*d)-D*err+Q(W*z,2*r)
                den=math.lcm(a.denominator,b.denominator)
                x0,y0=int(a*den),int(b*den)
                m=Q(min(x0*x+y0*y for x,y in points),den)
                value=base+m
                if result is None or value<result:result=value
        return result

def upper(p,q,k,part):
    a,b=p.projection(k+1,1)
    u,v=q.projection(k+1,-1)
    c,r=max(a,u),min(b,v)
    l,h=p.lo-q.hi,p.hi-q.lo
    if l>=0:r=c
    elif h<=0:c=r
    if c<=r:return (c,r)[part],0
    slope=(c*h-r*l)/(h-l)
    return slope,(r-slope)*l

def certificate(z,H,case,terms):
    anchor={(26,3):(H-1,1-H),(26,0):(H-1,H-5),(36,0):(H-5,H-1),(30,0):(H-3,H-4)}
    wall={(28,3):H,(40,2):H,(37,2):H,(27,1):H-4,(31,3):H-1}
    verify(case in ('BA','BB') and terms)
    wall[38,0]=H-4
    allowed=set(PAIRS)|{CHOICE['A'+case[1]]}
    co={i:[0]*7 for i in z}
    poses={i:Pose(p)for i,p in z.items()}
    const=0
    for m,tag,i,*rest in terms:
        verify(type(m)==int and m>0 and type(i)==int and i in z and all(type(x)==int for x in rest))
        def face(i,k,s):
            f=co[i]
            f[k%2]+=m if k%4<2 else -m
            f[2]-=m*s
            f[3]+=m
        if tag=='W':
            k,=rest
            co[i][4+k%2]+=m if k<2 else -m
            co[i][6]+=m
            const-=m*wall[i,k]
        elif tag=='C':
            k,=rest
            a,b=relative(anchor[i,k],J(E,k))
            face(i,k,b)
            const-=m*a
        else:
            j,k,part=rest
            verify(tag=='F' and (i,j,k) in allowed and part in (0,1))
            s,b=upper(poses[i],poses[j],k,part)
            const-=m*b
            face(i,k,s);face(j,k+2,-s)
    result=const+sum(p.minimum(co[i])for i,p in poses.items())
    verify(result>0,'nonpositive margin',case,float(result))
    return result/sum(r[0]for r in terms)

# The first 25 triples are necessary on the whole initial enclosure.
# The separate pair 29,31 allows either of the two indicated directions.
PAIRS=[
    (26,27,1),(26,28,2),(27,29,2),(27,30,2),(28,29,1),(29,30,1),
    (30,31,2),(30,32,1),(31,33,1),(32,34,1),(33,35,1),(36,37,2),
    (37,39,3),(38,39,2),(39,40,2),(34,39,1),(35,40,1),
    (26,29,2),(32,33,2),(34,35,2),(34,38,1),(36,38,3),
    (35,39,1),(36,39,3),(37,40,3)
]
CHOICE={'AA':(29,31,2),'AB':(29,31,1)}
NORMALS=frozenset(PAIRS)|set(CHOICE.values())

def corners(z):
    """Compare vertex 1 of j with the two upper-edge endpoints of i."""
    for i,j in [(34,39),(35,40)]:
        verify((i,j,1) in PAIRS)
        p,q=Pose(z[i]),Pose(z[j])
        lo,hi=p.projection(2,1)
        bmax,_=q.projection(2,-1)
        # Min of the lower transverse coordinate of j, projected onto -E.
        bmin=min(Q(-2*max(ext[0])*r+M*(-N-D),10*r*M)
                 for k,ext in q.ext.items() for N,D,r,_ in angles(k)[0])
        verify(lo<bmin<=bmax<hi,'corner strip',i,j)
        print('PASS vertex 1 of',j,'against upper face of',i,
              'with transverse margins in millionths',int((bmin-lo)*10**6),int((hi-bmax)*10**6))

def initial(file):
    bins=checkcaps(file,H)
    verify(bins==list(range(86,92)),'38 B bins',bins)
    print('PASS 38 option B confined to bins',bins)
    z=read(file)
    verify(len({(i,j)for i,j,k in PAIRS})==25 and len(NORMALS)==27)
    axis_check(z,NORMALS)
    corners(z)
    print('PASS initial caps, axes and vertex conditions on both branches.')
    return z,bins

def restricted(z,bins):
    return {**z,38:{k:z[38][k]for k in bins}}

def main(file=ROOT/'united/E.remain',weights=HERE/'B.json'):
    print('Initial enclosure',file.name,'at side',SIDE)
    z,bins=initial(file)
    zb=restricted(z,bins)
    data=json.loads(weights.read_text())
    verify(set(data)=={'BA','BB'})
    for case,terms in data.items():
        margin=certificate(zb,H,case,terms)
        print('PASS',case,len(terms),'weights, margin in billionths',int(margin*10**9))
    print('PASS option B excluded. Remaining alternatives AA and AB.')
    return z

if __name__=='__main__':
    w=time.process_time()
    main()
    print('CPU seconds %.3f'%(time.process_time()-w))
