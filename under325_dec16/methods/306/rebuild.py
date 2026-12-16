"""Recover the 306-square numerical improvement from Evan Daniel's published witness."""
from pathlib import Path
from fractions import Fraction
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from solver import opt, solve, score

def source():
    lines = Path("s306_1213.cert").read_text(encoding="ascii").splitlines()
    n, side = lines[1].split()
    p = np.array([[float(Fraction(t)) for t in row.split()] for row in lines[2:] if row.strip()])
    assert p.shape == (int(n),3)
    p[:,2] = (2*np.arctan(p[:,2])+np.pi/4)%(np.pi/2)-np.pi/4
    return p,float(Fraction(side))

def state(p,side,title):
    width, pair, wall = score(p,side)
    print(f"{title}   side {side:.15f}   extent {width:.15f}   gaps {pair:.3g} {wall:.3g}",flush=True)

def shortcut():
    p,side = source()
    state(p,side,"Daniel input")
    p[39,2] -= .01
    p[46,2] += .0017
    p,side,ok = opt(p,side,r=.0025,steps=20)
    state(p,side,"After rotating squares 40 and 47")
    for r,reg in [(.00025,.0001),(.000005,.00015),(.0000001,.001)]:
        p,side,ok = opt(p,side,r=r,reg=reg,steps=18)
        state(p,side,"After refinement")
    np.savetxt("recovered.txt",p,fmt="%.17g")
    return p,side

if __name__ == "__main__":
    shortcut()
