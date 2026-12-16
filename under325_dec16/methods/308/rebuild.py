"""Regenerate the floating-point 308-square pinwheel from the chosen profile."""
import os
import sys
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import ctypes as C
from pathlib import Path
import numpy as np
from relax import opt, score

N = 308
L = 17.993415893336003
# Each letter gives an integer count from A = 0. The left group determines
# corner column heights and the right group gives the arm column lengths.
PROFILE = (b"308 307.561523 7 7 18.84041 -0.493640 -0.501241 "
           b"KJIIHHBB:GFFEDA JIHHGGBB:GFFEDA JIHGGBB:GFEDAA KJIHHBB:GFEDAA")

def construct(level):
    engine = C.CDLL(str(Path(__file__).with_name("rapid.so").resolve()))
    engine.fit.argtypes = [C.c_char_p, C.c_double, C.c_void_p, C.c_int]
    engine.fit.restype = C.c_double
    coords = np.empty((N, 3), dtype=np.float64)
    loss = engine.fit(PROFILE, L, coords.ctypes.data, level)
    print("Stage", level, "half sum of squared penetrations", loss)
    if not 0 <= loss < 1:
        raise ValueError("unexpected starting profile loss")
    return coords

def main():
    if sys.argv[1:] == ["--checkpoint"]:
        p = np.loadtxt(Path(__file__).with_name("starting-layout.txt"))
        side = 17.99478438100796
    else:
        np.savetxt("initial.txt", construct(-1), fmt="%.17g")
        p = construct(2)
        np.savetxt("relaxed.txt", p, fmt="%.17g")
        p, side, ok = opt(p, L, r=0.067, reg=0.011, steps=12, early=L + 0.014)
        if not ok:
            raise ArithmeticError("initial quadratic program did not converge")
    print("Side before changing contacts", side)
    np.savetxt("intermediate.txt", p, fmt="%.17g")
    # Use supporting lines of the tilted end squares, with a normal along
    # their first axis on the right arm and second axis on the upper arm.
    choices = {(83, 115): 2, (153, 183): 3}
    p, side, ok = opt(p, side, r=0.066, reg=0.018, steps=15, force=choices)
    p, side, ok = opt(p, side, r=0.001, steps=18)
    width, min_pair, min_wall = score(p, side)
    print("Candidate side", side, "actual span", width)
    print("Floating-point gaps", min_pair, min_wall)
    if not ok or side >= L or min(min_pair, min_wall) < -1e-8:
        raise ArithmeticError("could not reproduce the numerical improvement")
    np.savetxt("numerical.txt", p, fmt="%.17g")

if __name__ == "__main__":
    main()
