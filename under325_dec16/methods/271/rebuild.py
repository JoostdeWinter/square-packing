"""Regenerate the floating-point 271-square pinwheel from the chosen profile."""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import ctypes as C
from pathlib import Path
import numpy as np
from relax import opt, score

N = 271
L = 16.947786891163542
# Each letter gives an integer count from A = 0. The left group determines
# corner column heights and the right group gives the arm column lengths.
PROFILE = (b"271 269.842651 6 6 25.29752 -0.518617 -0.433136 "
           b"KJIIIBB:FFFEDA JIHHHGB:FFFEDA JIHHFB:EEDCAA KJIIBB:FEDCAA")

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
    np.savetxt("initial.txt", construct(-1), fmt="%.17g")
    p = construct(2)
    np.savetxt("relaxed.txt", p, fmt="%.17g")
    p, side, ok = opt(p, L, r=0.045, reg=0.011, steps=12, early=L)
    if not ok:
        raise ArithmeticError("initial quadratic program did not converge")
    p, side, ok = opt(p, side, r=0.002, steps=16)
    width, min_pair, min_wall = score(p, side)
    print("Candidate side", side, "actual span", width)
    print("Floating-point gaps", min_pair, min_wall)
    if not ok or side >= L or min(min_pair, min_wall) < -1e-8:
        raise ArithmeticError("could not reproduce the numerical improvement")
    np.savetxt("numerical.txt", p, fmt="%.17g")

if __name__ == "__main__":
    main()
