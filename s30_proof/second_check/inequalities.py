"""Numerical check of the inequalities and identities used in the proof. Needs numpy."""
import sys

import numpy as np, itertools, math
rng=np.random.default_rng(1)
K=math.sqrt(2)-1;b=K/2
h=lambda t:np.sqrt(1+t*t); F=lambda t:h(t)-1
P=lambda p:np.where(p==0,0,np.minimum(np.abs(p),1/np.maximum(np.abs(p),1e-300)))
H=lambda z,p:(np.abs(1+z*p)+np.abs(z-p))/h(z)
B=lambda t:(1+t-h(t))/2; w=lambda t:B(t)/h(t); T_=lambda t:(1-t)/h(t); W_=lambda t:(1+t)/h(t); dd=lambda t:(1-T_(t))/2
g=lambda x:h(x)+(1+x)/h(x)-2-K*x
out=[]
def rep(name,margin,tol=1e-12):
    m=float(np.min(margin)); out.append((name,m,m>-tol)); print(f"{'ok ' if m>-tol else 'BAD'} {m:+.2e}  {name}")
def eq(name,a,c): rep(name+' (identity)',-np.abs(a-c),1e-11)
# --- Rays / SharpRays on a fine product grid of slopes, separators up to 1e3
sl=np.tan(np.linspace(-np.pi/4,np.pi/4,241)); pv=np.unique(np.concatenate([np.tan(np.linspace(-1.5698,1.5698,721)),[0,1,-1]]))
Z,Pp,Q=np.meshgrid(sl,pv,pv,indexing='ij',sparse=True)
C=H(Z,Pp)+H(Z,Q)-2
rep('(1) C>=K(|p-q|+|P(p)-P(q)|)',C-K*(np.abs(Pp-Q)+np.abs(P(Pp)-P(Q))),1e-10)
rep('(A) C>=K|p-q|+|g(P(p))-g(P(q))|',C-K*np.abs(Pp-Q)-np.abs(g(P(Pp))-g(P(Q))),1e-10)
Z2,P2=np.meshgrid(sl,pv,indexing='ij',sparse=True)
rep('(2) H>=h_z+K(|p|-P(p))',H(Z2,P2)-h(Z2)-K*(np.abs(P2)-P(P2)),1e-10)
x=np.linspace(0,1,200001); rep('g increasing',np.diff(g(x))); rep('g>=Kx',g(x)-K*x); rep('g concave',-(g(x[2:])-2*g(x[1:-1])+g(x[:-2])),1e-14)
a=np.concatenate([np.linspace(1,50,400001),np.geomspace(50,1e6,2000)]); rep('g(1/a)+F_a>=K(1+a)',g(1/a)+F(a)-K*(1+a),1e-9)
rep('w increasing to b',np.concatenate([np.diff(w(x)),[b-w(1.)]]),1e-15)
rep('(q-F)w increasing',np.diff((x-F(x))*w(x)),1e-16);rep('(q+F)w increasing',np.diff((x+F(x))*w(x)))
eq('chord radius 1/2-w-2w^2',(1+x)/(2*h(x))-x/h(x)**2,.5-w(x)-2*w(x)**2); rep('chord radius>=b',.5-w(x)-2*w(x)**2-b)
rep('(1+q)/2h increasing',np.diff((1+x)/h(x)));rep('(1-q)/2h decreasing',-np.diff((1-x)/h(x)))
t=x[1:]
rep('h+T>=sqrt2',h(t)+T_(t)-math.sqrt(2)); eq('2w(1-t)+3F-t=2F^2/h',2*w(t)*(1-t)+3*F(t)-t,2*F(t)**2/h(t))
s=t[t<.82]; rep('(2+t)F>=t from .82 on',((2+t)*F(t)-t)[t>=.82]); rep('T>=K(1-t^2) below .82',T_(s)-K*(1-s*s))
rep('1-F-T<=t/h',t/h(t)-(1-F(t)-T_(t)));rep('2F>=t^2/h',2*F(t)-t*t/h(t));rep('W>=1',W_(t)-1)
# --- RankSpan: identity (4)->(5), and the two facts of section 5, on random tiles
n=2_000_000
r=lambda lo,hi:rng.uniform(lo,hi,n); sg=lambda:rng.choice([-1.,1.],n)
qi,qj=r(0,1),r(0,1);si,sj,ai,aj,bi,bj=[sg() for _ in range(6)]
Ui,Uj,Vi,Vj=[r(0,1) for _ in range(4)];k=rng.choice([-1.,0.,1.],n);d=rng.choice([0.,1.],n)
p,z=si*qi,sj*qj
proj=k-ai*Ui-aj*Uj+p*(d-bi*Vi-bj*Vj); half=(h(qi)+H(z,p))/2
# epsilon relation: alpha*eps=beta*sigma, P=U+eps q V-B
Pi=Ui+ai*bi*si*qi*Vi-B(qi);Pj=Uj+aj*bj*sj*qj*Vj-B(qj)
Cc=d-(ai*si+aj*sj)/2;v=bj*Vj
rhs=k-1+Cc*p-(1-ai)/2*F(qi)-(1-aj)/2*F(qj)+(p-z)*(aj*sj/2-v-z/(2*h(qj)))-np.abs(p-z)/(2*h(qj))
eq('(5) is the separation inequality rewritten',rhs-(ai*Pi+aj*Pj),proj-half)
# section 5: B recorded (u,-V) slope -a ; D (x,y)
aa=r(1e-6,1);u=r(0,.21);V=r(0,1);xx=r(0,.6);y=r(0,1);rr=r(0,1)
sepD=lambda pp:(1+u-xx+pp*(1-V-y))-(h(pp)+H(-aa,pp))/2
eq('D supplies, slope -r',sepD(-rr),u-(w(aa)+xx+F(rr)/2+rr*(1-V-y-(1-aa)/(2*h(aa)))+np.maximum(rr-aa,0)/h(aa)))
eq('D supplies, slope p>0',sepD(rr),u-(w(aa)+xx-B(rr)+rr*(y+V-dd(aa))))
rep('d_a>=a/2',dd(t)-t/2); rep('F_r w_r<=r^3/4',t**3/4-F(t)*w(t))
eq('w+F/2=t/2-Fw',w(t)+F(t)/2,t/2-F(t)*w(t))
first=sum(not o[2] for o in out)

import numpy as np, math
rng=np.random.default_rng(2)
h=lambda t:np.sqrt(1+t*t); F=lambda t:h(t)-1
H=lambda z,p:(np.abs(1+z*p)+np.abs(z-p))/h(z)
B=lambda t:(1+t-h(t))/2; w=lambda t:B(t)/h(t); dt=lambda t:(1-(1-t)/h(t))/2
bad=0
def rep(name,m,tol=1e-12):
    global bad; m=float(np.min(m)); ok=m>-tol; bad+=not ok; print(f"{'ok ' if ok else 'BAD'} {m:+.2e}  {name}")
def eq(name,a,c): rep(name+' (identity)',-np.abs(a-c),1e-12)
T=1/9; q=np.linspace(0,T,400001)[1:]; cs=lambda q:((1/h(q)),q/h(q))
c,s=cs(q); D=1-c-s+2*c*s; eq('w',(c+s-1)/2,w(q))
rep('w>=.469q',w(q)-.469*q);rep('w<=q/2',q/2-w(q));rep('d<=cubic',q+.5*q*q-1.475*q**3-D);rep('cubic<=1.05q',1.05*q-(q+.5*q*q-1.475*q**3));rep('d(T)<.1153',.1153-D[-1])
rep('5d-w<.525',.525-(5*D-w(q)));rep('5d-2w<.473',.473-(5*D-2*w(q)));rep('4.5d-w<.467',.467-(4.5*D-w(q)));rep('5d<.577',.577-5*D);rep('1-6d>2.05/9',1-6*D-2.05/9)
eq('d/2-w=(1-c)(1-s)',D/2-w(q),(1-c)*(1-s));rep('d/2-w increasing',np.diff(D/2-w(q)),1e-15);rep('d/2-w<=q^2/2',q*q/2-(D/2-w(q)));rep('d/2+w<=q',q-(D/2+w(q)))
S=np.linspace(-T,T,1201);z,r=np.meshgrid(S,S,indexing='ij')
rep('H-1>=.910|z-r|',H(z,r)-1-.910*np.abs(z-r))
al=math.atan(T);ph=lambda x:np.cos(x)-np.sin(x);rep('saving .809',(ph(al)+ph(2*al))/2/(1+T*T)-.809)
tt=np.concatenate([-q[::-1],q])
rep('|w_t|,|d_t|<=.528|t|',np.minimum(.528*np.abs(tt)-np.abs(w(tt)),.528*np.abs(tt)-np.abs(dt(tt))));rep('.498t^2<=F<=t^2/2',np.minimum(F(tt)-.498*tt**2,tt**2/2-F(tt)));rep('1/h>.993',1/h(tt)-.993)
eq('d+w=t/h',dt(tt)+w(tt),tt/h(tt));eq('B-w=Fw',B(tt)-w(tt),F(tt)*w(tt));eq('F-td=-Fw',F(tt)-tt*dt(tt),-F(tt)*w(tt));eq('w+td=(t+F)/2',w(tt)+tt*dt(tt),(tt+F(tt))/2)
n=3_000_000; a3=np.sort(rng.uniform(0,T,(3,n))*np.exp(-rng.exponential(1.5,n)),axis=0);p,zz,t=a3;v=rng.uniform(-.53,1.05,n)
L=F(zz)+(v-dt(zz))*(zz-p)+(v+w(zz))*(t-zz)
eq('(13) reduced cost',L,(H(zz,p)+H(zz,t)-2)/2+(t-p)*(v-.5))
rep('L>=F_p+(v-F_z/2)(t-p)',L-F(p)-(v-F(zz)/2)*(t-p),1e-15)
eq('adverse at v=-w',F(zz)-zz/h(zz)*(zz-p),(zz*p-F(zz))/h(zz));rep('(15) base',(zz*p-F(zz))/h(zz)-(F(p)-F(zz)+.49*p*p),1e-15);rep('F_t-F_z>=.49(t^2-z^2)',F(t)-F(zz)-.49*(t*t-zz*zz),1e-15)
rep('d_z-w_z<=z^2/2',zz**2/2-(dt(zz)-w(zz)),1e-15)
# steps (5),(6),(7) with s,t signed
s1,t1=rng.uniform(-T,T,(2,n));us,ut=rng.uniform(0,.6,(2,n));vs,vt=rng.uniform(-.53,.53,(2,n));G=lambda own,oth:(h(own)+H(oth,own))/2
Ps=us+s1*vs-B(s1);Pt=ut+t1*vt-B(t1);pos=np.maximum
eq('(5)',(1+ut-us+s1*(vt-vs))-G(s1,t1),Pt-Ps-(F(t1)-(t1-s1)*(dt(t1)-vt)+pos(s1-t1,0)/h(t1)))
eq('(6)',(1+ut-us+t1*(vt-vs))-G(t1,s1),Pt-Ps-(F(t1)+(t1-s1)*(w(s1)+vs)+pos(s1-t1,0)/h(s1)))
eq('(7)',(1-us-ut+s1*(1-vs-vt))-G(s1,t1),-(s1-t1)*(w(t1)+vt)-pos(t1-s1,0)/h(t1)-(Ps+Pt))
# (10): both owners
c56=5/6;psi=lambda z:w(np.abs(z))-c56*pos(-z,0)
for nm,own,oth in (('i',s1,t1),('j',t1,s1)):
    g=G(own,oth)-1; rep('(10a) owner '+nm,g-np.abs(w(np.abs(s1))-w(np.abs(t1))),1e-14);rep('(10b) owner '+nm,g-(psi(t1)-psi(s1)),1e-14)
    rep('(12) r-G owner '+nm,(s1+t1)/2+.045*(np.abs(s1)+np.abs(t1))-(own-g),1e-14)
rep('(12) z part',.031*np.abs(s1)-(s1/2-w(np.abs(s1))+c56*pos(-s1,0)));rep('(12) t part',np.abs(t1)/6-(t1/2+w(np.abs(t1))-c56*pos(t1,0)),1e-15)
# reduction property on random interleaved lists: saving >= .809/2 * lost, for both parts of one ray
def reduce(x):
    b=x[:,-1:];sg=np.where(b<0,-1.,1.);y=x*sg;m=np.minimum.accumulate(y[:,::-1],axis=1)[:,::-1];return np.maximum(m,0)*sg
m=400000;worst=9
for k in (1,2,3,4,5):
    x=np.zeros((m,2*k+1));x[:,1:]=rng.uniform(-T,T,(m,2*k))*np.exp(-rng.exponential(1,(m,1)));y=reduce(x)
    zc=x[:,1::2];zr=y[:,1::2];ri=x[:,0:-1:2];ro=x[:,2::2];rri=y[:,0:-1:2];rro=y[:,2::2]
    W=lambda z,a,b_:((H(z,a)+H(z,b_)-2)/2).sum(1)
    res=np.abs(np.diff(x-y,axis=1)).sum(1);worst=min(worst,(W(zc,ri,ro)-W(zr,rri,rro)-.809/2*res).min())
rep('monotone reduction saves .809/2 per lost length',worst)
print('INEQUALITIES PASS' if first+bad==0 else 'INEQUALITIES FAIL')
sys.exit(first+bad>0)