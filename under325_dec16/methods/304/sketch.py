"""Six angle changes and four translations on Evan Daniel's 304-square input."""
import ctypes as ct
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parent
SIDE = 17.920944093340243


def sketch():
    x = np.loadtxt(ROOT / 'source304.txt')
    if x.shape != (304, 3) or not np.isfinite(x).all():
        raise ValueError('Expected 304 finite rows of x, y and angle')
    x[:, 2] = (x[:, 2] + np.pi/4) % (np.pi/2) - np.pi/4
    h = .5 * (np.abs(np.cos(x[:, 2])) + np.abs(np.sin(x[:, 2])))[:, None]
    mx = (x[:, :2] + h).max(0)
    mn = (x[:, :2] - h).min(0)
    x[:, :2] -= (mx + mn) * .5

    x[[155, 157, 141, 159, 241], 2] = -.4
    x[55, 2] = 0.
    x[155, 1] -= .75
    x[[157, 159], 0] += .25
    x[141, 1] -= .25
    return x


def reconstruct():
    x = sketch()
    with TemporaryDirectory() as work:
        library = str(Path(work) / 'opt.so')
        subprocess.run([
            'g++', '-std=c++20', '-fPIC', '-shared', '-o', library,
            '-ffast-math', '-O3', '-march=native', str(ROOT / 'opt.cpp')
        ], check=True)
        minimize = ct.CDLL(library).opt
        c, p, d = ct.c_int, ct.c_void_p, ct.c_double
        minimize.argtypes = [c, p, d, d, c, d, d, d, p]
        info = np.empty(6, dtype=np.float64)

        def step(side, pressure, niter, tol):
            minimize(len(x), x.ctypes.data, side, pressure, niter, tol,
                     1.5, 1., info.ctypes.data)
            print(f'p={pressure:g}  L={info[0]:.15f}  largest violation={info[2]:.4g}')
            return info[0]

        for _ in range(2):
            step(SIDE - .0003, 0., 1250, 1.e-8)
        side, pressure = SIDE, 1.e-5
        for _ in range(3):
            side = step(side, pressure, 2500, pressure * 1.e-4)
            pressure *= .06
        for pressure in (1.e-8, 1.e-9, 1.e-10):
            side = step(side, pressure, 3000, pressure * .0005)
        x[:, :2] += side/2
        return x


if __name__ == '__main__':
    import sys
    dst = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('sketch304.txt')
    np.savetxt(dst, reconstruct(), fmt='%.17g')
    print('Wrote the numerical starting point', dst)
