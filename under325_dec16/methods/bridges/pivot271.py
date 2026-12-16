"""Reconstruct the stronger 271-square pinwheel from the geometric trial."""
import os
for var in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[var]='1'
import sys,ctypes,subprocess,tempfile
from pathlib import Path
from qp import opt, score
import numpy as np
from numpy.ctypeslib import ndpointer
HERE=Path(__file__).resolve().parent
def rebuild(source):
    p=np.loadtxt(source)
    if p.shape!=(271,3):raise ValueError('Expected 271 rows')
    with tempfile.TemporaryDirectory() as tmp:
        lib=Path(tmp)/'relax.so'
        subprocess.run(['g++','-std=c++17','-Ofast','-march=native','-shared','-fPIC',str(HERE/'faster.cpp'),'-o',str(lib)],check=True)
        fast=ctypes.CDLL(str(lib)).run
        vec=ndpointer(np.float64,flags='C_CONTIGUOUS')
        fast.argtypes=[vec]+[ctypes.c_int]*7+[vec,ctypes.c_int,vec]
        fast.restype=ctypes.c_int
        steps=np.array([[.004,1e-4,350,2e-5],[.0005,1e-5,500,2e-6],[.00005,1e-6,500,1e-7],[.000005,1e-7,800,3e-8]])
        best=20
        for d in (.12,.08,.04,.16):
            for reset in (True,False):
                a=p.copy()
                if reset:a[257]=[4.5,5.5,0.]
                for i in [78,140]:
                    a[i,2]=-d
                    a[i,0]+=(1 if i==140 else -1)*d*.5
                    a[i,1]-=d*.5
                x=np.r_[a.ravel(),16.947485035]
                fast(x,271,271,0,0,0,0,0,steps,len(steps),np.empty_like(steps))
                z,l,ok=opt(x[:-1].reshape(-1,3),x[-1],r=.012,steps=17,reg=.023)
                width,g,wall=score(z,l)
                print('tilt',-d,'reset',reset,'span',width,'minimum gaps',g,wall)
                if ok and min(g,wall)>-1e-8 and width<best:
                    best=width
                    np.savetxt('pivot271.txt',z,fmt='%.17g')
                    if best<16.945502780451:return
        if best>16.945503:raise ArithmeticError('Could not reproduce the stronger pinwheel')
if __name__=='__main__':
    rebuild(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'start271.txt')
