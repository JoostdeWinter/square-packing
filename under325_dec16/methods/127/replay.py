"""Reconstruct and relax the 127-square packing. The exact proof is separate."""
import ctypes as ct
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from map127 import initial

ROOT = Path(__file__).resolve().parent


def reconstruct():
    with TemporaryDirectory() as work:
        library = str(Path(work) / 'opt.so')
        subprocess.run([
            'g++', '-std=c++20', '-fPIC', '-shared', '-o', library,
            '-ffast-math', '-O3', '-march=native', str(ROOT / 'opt.cpp')
        ], check=True)
        minimize = ct.CDLL(library).opt
        minimize.argtypes = [
            ct.c_int, ct.c_void_p, ct.c_double, ct.c_double, ct.c_int,
            ct.c_double, ct.c_double, ct.c_double, ct.c_void_p
        ]
        side = 11.798
        x = np.ascontiguousarray(initial(ROOT / 'source127.txt', side))
        assert x.shape == (127, 3) and x.dtype == np.float64
        x[:, :2] -= side/2
        info = np.empty(6, dtype=np.float64)
        for side in (11.798, 11.79823, 11.79823):
            minimize(len(x), x.ctypes.data, side, 0., 5500, 1.e-11, 1.5, 1., info.ctypes.data)
        for pressure in (3.e-5, 1.e-6, 5.e-8, 1.e-9):
            minimize(len(x), x.ctypes.data, side, pressure, 5200,
                     pressure*1.e-4, 1.5, 1., info.ctypes.data)
            side, energy, violation = info[:3]
            print(f'p={pressure:g}  L={side:.15f}  largest violation={violation:.4g}')
        x[:, :2] += side/2
        return x


if __name__ == '__main__':
    import sys
    dst = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('trial127.txt')
    np.savetxt(dst, reconstruct(), fmt='%.17g')
    print('Wrote the numerical starting point', dst)
