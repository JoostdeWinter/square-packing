"""Optional numerical replay from the four rows found by the hinged-arm search."""
from rebuild import *
import ctypes as ct
from numpy.ctypeslib import ndpointer

def initialize():
    p,side=source()
    order=np.loadtxt("preserved.txt",dtype=int)-1
    assert set(order)==set(range(306))-set(range(53,66))
    axial=p[order]
    step=.9919329815514174
    A=.33785271357892965
    B=.30444039428866243
    rows=[
        (2,5.4399224312254875,6.797838520497962,A,False),
        (4,3.5147267091779213,7.172841821176803,A,False),
        (5,2.578869103810942,7.895422092033904,A,False),
        (2,5.190136083833837,5.642689729535778,B,True)]
    added=[]
    for count,x,y,t,perpendicular in rows:
        c,s=np.cos(t),np.sin(t)
        dx,dy=(-s,c) if perpendicular else (c,s)
        for j in range(count):
            added.append((x+j*step*dx,y+j*step*dy,t))
    seed=np.vstack([added,axial])
    original=np.loadtxt("seed.txt")
    assert np.max(abs(seed-original))<5e-14
    # Preserve identical binary64 inputs across platforms.
    return original,side

def fit(p,side):
    # g++ -std=c++17 -Ofast -march=native -fPIC -shared faster.cpp -o faster.so
    run=ct.CDLL('./faster.so').run
    vec=ndpointer(np.float64,flags='C_CONTIGUOUS')
    run.argtypes=[vec]+[ct.c_int]*7+[vec,ct.c_int,vec]
    run.restype=ct.c_int
    for lock,steps in [
        (1,[[0,.0007,80,5e-5],[0,.00004,130,6e-6]]),
        (0,[[0,1e-5,250,6e-7],[0,2e-6,500,2e-7]]),
        (0,[[0,8e-7,650,2e-8],[0,4e-8,1200,2e-9]])]:
        t=np.array(steps,float)
        x=np.r_[p.ravel(),side]
        run(x,len(p),len(p),0,0,0,lock,1,t,len(t),np.empty_like(t))
        p=x[:-1].reshape(-1,3)
        p[:,2]=(p[:,2]+np.pi/4)%(np.pi/2)-np.pi/4
    q,L,_=opt(p,side,r=.002,steps=16,early=side+.00006)
    state(q,L,"Bridge")
    return q,L

def follow(p,L):
    p,L,_=opt(p,L,r=.0003,steps=16)
    state(p,L,"First release")
    initial=.00028
    r=initial
    for i in range(140):
        u=solve(p,L,r,.025)
        if u is None:
            if r<.005:
                r*=3
                continue
            break
        q=p+u[:-1].reshape(-1,3)
        s=L+u[-1]
        width,gap,wall=score(q,s)
        error=max(0.,-gap,-wall,width-s)
        step=np.max(np.abs(u[:-1]))
        if s>L+1.e-10 and error>1.e-11 and r>1.e-5:
            r*=.3
            continue
        old=L
        p,L=q,s
        if i%15==14:r=min(r*.18,.000025)
        elif i and i%15==1:r=initial
        elif error>1.e-8 and r>1.e-5:r*=.35
        elif step<r*.3:r=max(1.e-7,step*.6)
        if error<8e-14 and abs(L-old)<8e-15 and step<1.e-6:break
    state(p,L,"Final numerical release")
    np.savetxt("replayed.txt",p,fmt="%.17g")
    return p,L

if __name__ == "__main__":
    import sys
    p,side=initialize()
    if "--fit" in sys.argv:
        p,side=fit(p,side)
    else:
        p=np.loadtxt("bridge.txt")
        side=17.962897956455368
    follow(p,side)
