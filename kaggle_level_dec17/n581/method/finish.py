"""Replay the final connector-angle optimization for the 581-square witness.
The exact verifier does not depend on this numerical script or its dependencies.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name] = '1'
import hashlib
import sys
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import clarabel as cl
import engine

HERE = Path(__file__).resolve().parent
PARENT = '04a69b0182b3d4ca41666c99c597974bc78df9075d6810332eda6f59ae31cd9c'
WITNESS = '60d0e802bb3f12356b0b9c713cb7f66417839b17bafc82ea9bfbcd708f39967d'
SHIFT = 0.0009023289213780019

def step(a, height, radius, weight, angle):
    # Retain nearby constraints including the two alternatives at contact kinks.
    f, columns, derivatives = engine.geom(a,height)
    active = np.flatnonzero(f < 4.6*radius)
    cols = columns[active]
    data = np.asarray(derivatives[active].ravel(),float)
    indices = np.repeat(np.arange(len(active)),6)
    n = 3*len(a)+1
    A = sp.csc_matrix((data,(indices,cols.ravel())),shape=(len(active),n))
    A.eliminate_zeros()
    b = np.asarray(f[active]/radius,float)
    obj = np.zeros(n)
    obj[-1] = 1.
    lo,hi = -np.ones(n),np.ones(n)
    fixed = np.flatnonzero(abs(a[:,2])<1e-10)*3+2
    lo[fixed] = hi[fixed] = 0
    lo[3*480+2] = hi[3*480+2] = (angle-a[480,2])/radius
    keep = np.flatnonzero((lo!=0)|(hi!=0))
    I = sp.eye(len(keep),format='csc')
    B = sp.vstack([A[:,keep],I,-I],format='csc')
    settings = cl.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    settings.max_iter = 47
    settings.tol_feas = settings.tol_gap_abs = settings.tol_gap_rel = 1e-10
    H = sp.diags(np.full(len(keep),weight)*radius,format='csc')
    solver = cl.DefaultSolver(H,obj[keep],B,np.r_[b,hi[keep],-lo[keep]],
                              [cl.NonnegativeConeT(B.shape[0])],settings)
    result = solver.solve()
    if result.status not in (cl.SolverStatus.Solved,cl.SolverStatus.AlmostSolved,
                              cl.SolverStatus.InsufficientProgress):
        raise RuntimeError(result.status)
    x = np.zeros(n)
    x[keep] = np.array(result.x)*radius
    return x

def run(path):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=PARENT:
        raise ValueError('unexpected input digest')
    a = np.array(np.loadtxt(path,skiprows=1,dtype=np.longdouble),float)
    L = float(np.longdouble(path.read_text().splitlines()[0]))
    theta = a[480,2]+SHIFT
    R = max(.0002,1.38*abs(SHIFT))
    for j in range(13):
        x = step(a,L,R,.00021 if j<2 else .0009,theta)
        a += x[:-1].reshape(-1,3)
        L += x[-1]
        g = engine.geom(a,L)[0].min()
        R = max(1e-8,min(R*.5,1.5*max(abs(x))),5*abs(g))
        if abs(x[-1])<1e-14 and g>-1e-13:
            break
    a[abs(a[:,2])<1e-11,2] = 0
    a,L = engine.correct(np.array(a,np.longdouble),np.longdouble(L),2e-10,{})
    n,H,U,rows = engine.pack(a)
    data = (f'{n} {H} {U}\n'+''.join(f'{x} {y} {t}\n' for x,y,t in rows)).encode('ascii')
    h = hashlib.sha256(data).hexdigest()
    print('Output SHA-256',h)
    if h!=WITNESS:
        raise ValueError('numerical replay differs, use verify.py to check the archived witness')
    print('PASS reproduced exact witness')
    return data

if __name__=='__main__':
    data = run(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'parent.flt')
    if len(sys.argv)>2:
        Path(sys.argv[2]).write_bytes(data)
