"""Regenerate the selected four-row profile with the search program."""
import ctypes as ct
from numpy.ctypeslib import ndpointer
from rebuild import *

def reserve(p, deg, horizontal, eps):
    t=np.deg2rad(deg)[:,None]
    x,y,a=p.T
    if horizontal:x,y,a=y,x,-a
    v=y*np.cos(t)-x*np.sin(t)
    r=.5*(abs(np.cos(t-a))+abs(np.sin(t-a)))
    return np.min(v-r,axis=1)+eps*.55

def candidates():
    source_p,side=source()
    keep=np.loadtxt("preserved.txt",dtype=int)-1
    a=source_p[keep[:40]]
    b=source_p[keep[40:94]]
    fixed=source_p[keep[94:]]
    t1=np.array([15.776202665839612,16.96997997226471,18.16375727868981,19.35753458511491,20.55131189154001,21.745089197965108])
    t2=np.array([-22.14609568709177,-20.97035919182859,-19.79462269656541,-18.618886201302228,-17.443149706039048])
    cap=np.array([8.456309496287593,8.796532678699931])
    widths=np.array([7,8],np.int32)
    step=.9919329815514174
    eps=.011284384692662026
    spacing=.07394645442318297
    u=reserve(a,t1,False,eps)
    v=reserve(b,t2,True,eps)
    d=ct.c_double
    i=ct.c_int
    vec=ndpointer(np.float64,flags='C_CONTIGUOUS')
    ivec=ndpointer(np.int32,flags='C_CONTIGUOUS')
    run=ct.CDLL("./cap.so").run
    run.argtypes=[d,d,d,d,vec,ivec,i,i,vec,i,vec,i,vec,i,i,vec,vec,i,vec,vec,vec,vec]
    run.restype=i
    goal=np.loadtxt("seed.txt")[:13]
    allowance=np.array([1.,12.])
    for offset in (0.,-.25,.25,-.5,.5,-.75,.75,-1,1,-1.25,1.25):
        angles=np.linspace(7,83,27)+offset
        meta=np.empty(4+20*5)
        out=np.empty((20,13,3))
        count=run(side,step,eps,spacing,cap,widths,13,len(t1),t1,len(t2),t2,len(angles),angles,len(fixed),49,fixed,meta,20,out,u,v,allowance)
        if count:
            winner=np.argmin(np.max(np.abs(out[:count]-goal),axis=(1,2)))
            deviation=np.max(np.abs(out[winner]-goal))
            if deviation<1e-10:
                print("Recovered thirteen placements. Maximum coordinate or angle error",deviation)
                print("Offset",offset,"split and separator angle",meta[4+5*winner:9+5*winner])
                return out[winner]
    raise RuntimeError("Selected profile absent from this floating-point scan")
if __name__=="__main__":candidates()
