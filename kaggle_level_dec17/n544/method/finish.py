"""Replay three rounds of contact optimization for the 544-square witness.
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
PARENT = '676e6e1afbdebd5f67b29dcf8ccd828f7391079f3fc10adde4925b66eac5905d'
WITNESS = '87f1990a426cd8105f8c79d5aa08b10d770e99270b58b96fccb1625c303c7e73'


def step(a, height, radius, weight):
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
    # Preserve the three trust-region runs of the successful search.
    for count, R, reg in [(72,.0018,.055), (42,.00013,.006), (13,.00019,.000002)]:
        for j in range(count):
            x = step(a,L,R,reg)
            a += x[:-1].reshape(-1,3)
            L += x[-1]
            g = engine.geom(a,L)[0].min()
            md = max(abs(x))
            if j and np.linalg.norm(x[2::3])>1e-9:
                m = float(prev[2::3]@x[2::3])/(np.linalg.norm(prev[2::3])*np.linalg.norm(x[2::3])+1e-27)
                if m<-.32:
                    reg = min(.44,reg*(2.03 if m<-.8 else 1.26))
                    R *= .7
                if m>.85 and md<R*.8:
                    reg = max(.00008,reg*.72)
            prev = x
            R = max(5e-9,min(.01,R*1.1,1.35*md),abs(g)*4.)
        a[abs(a[:,2])<1e-11,2] = 0
        a,L = engine.correct(np.array(a,np.longdouble),np.longdouble(L),max(2e-10,16*abs(g)),{})
        print('After', count, 'steps', L)
        if count!=13:
            a = np.array(a,float)
            L = float(L)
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
