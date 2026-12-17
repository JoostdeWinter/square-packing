"""Recompute the complete trajectory from the cited public packing."""
import os
for variable in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[variable] = '1'
from pathlib import Path
from decimal import Decimal as D, getcontext
import io, hashlib, json, sys
import numpy as np
import path549 as path
import integer

getcontext().prec = 95
base = Path(__file__).resolve().parent

def to_float(a, L):
    b = np.asarray(a, float)
    b[abs(b[:, 2]) < 2e-10, 2] = 0
    return b, float(L)

def start():
    meta = json.loads((base/'donor.json').read_text())
    block = (base/'donor.csv').read_bytes().split(b'\n',1)[1]
    if hashlib.sha256(block).hexdigest() != meta['coordinate_block_sha256']:
        raise ValueError('Source block changed')
    raw, L, a = path.measure(path.readblock(549, 1, block))
    print('Public source', meta['source_url'], meta['member'])
    print('Raw span', raw, 'adjusted span', L, flush=True)
    b = np.loadtxt(base/'basis.flt', skiprows=1, dtype=np.longdouble)
    error = np.max(abs(a - b))
    if error > 2e-12:
        raise ValueError('Basis mismatch')
    print('Largest absolute difference from basis', error, flush=True)
    return to_float(a, L)

def packtext(z):
    n, H, Q, rows = z
    return f'{n} {H} {Q}\n' + ''.join(f'{x} {y} {t}\n' for x, y, t in rows)

def replay():
    a, L = start()
    for k, stage in enumerate(json.loads((base/'stages.json').read_text()),1):
        m = stage.pop('method')
        if m == 'kick':
            stage['mode'] = stage.pop('m')
        if m == 'relax':
            stage['mode'] = stage.pop('m')
        trial = getattr(path, m)(a, L, **stage)
        if trial is None:
            raise RuntimeError(f'Stage {k} failed')
        c, H, z, side = path.check(*trial[:2])
        integer.check(*z)
        print(k, m, side, flush=True)
        a, L = to_float(c, H)
    raw = packtext(z)
    print('Witness SHA256', hashlib.sha256(raw.encode()).hexdigest())
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(raw)
    return z

if __name__ == '__main__':
    replay()
