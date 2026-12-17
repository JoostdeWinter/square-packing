"""Recompute a row of screen.csv using a local source file. Requires NumPy and SciPy."""
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
import csv
import gzip
import io
import hashlib
import sys
import zipfile


def digest(b):
    return hashlib.sha256(b).hexdigest()


def measure(a):
    t = a[:,2]
    c, s = np.cos(t), np.sin(t)
    h = (abs(c)+abs(s))/2
    p = a[:,:2]
    i, j = cKDTree(p).query_pairs(1.43,output_type='ndarray').T
    dx, dy = (p[j]-p[i]).T
    proj = np.maximum.reduce([abs(c[k]*dx+s[k]*dy) for k in (i,j)] +
                             [abs(c[k]*dy-s[k]*dx) for k in (i,j)])
    q = a[j,2]-a[i,2]
    f = np.max((1+abs(np.sin(q))+abs(np.cos(q)))/(2*proj))
    if f*1.43 <= np.sqrt(2):
        raise ValueError('distance cutoff insufficient')
    def span(f):
        b = p*f
        return max((b+h[:,None]).max(axis=0)-(b-h[:,None]).min(axis=0))
    return span(1), span(f)


def check(row, data):
    if digest(data) != row['sha256']:
        raise ValueError('wrong file hash')
    n = int(row['n'])
    data = data.replace(b'\r', b'')
    header, rest = data.split(b'\n',1)
    i = header.decode('utf-8-sig').strip().split(',').index('n')
    u = str(n).encode('ascii')
    lines = []
    for line in io.BytesIO(rest):
        cells = line.split(b',',i+1)
        if len(cells)>i and cells[i]==u:
            lines.append(line.rstrip(b'\n')+b'\n')
            if len(lines)==n:
                break
    block = b''.join(lines)
    if len(lines)!=n or digest(block)!=row['coordinate_block_sha256']:
        raise ValueError('row hash or count differs')
    table = np.loadtxt(io.BytesIO(block),delimiter=',',dtype=np.longdouble,
                       usecols=tuple(range(i,i+5)),ndmin=2)
    if not np.all(np.sort(table[:,1])==np.arange(n)):
        raise ValueError('square identifiers')
    raw, adjusted = measure(table[:,2:])
    for name,value in [('raw',raw),('adjusted',adjusted)]:
        if not np.isfinite(value) or abs(value-np.longdouble(row[name]))>5e-12:
            raise ValueError('numerical mismatch for '+name)
    print('PASS', n, row['collection'], row['member'], 'raw', raw, 'adjusted', adjusted)


def main():
    with Path(__file__).with_name('screen.csv').open(encoding='utf-8') as fp:
        rows = list(csv.DictReader(fp))
    count = 0
    for src in sys.argv[1:]:
        p = Path(src)
        if zipfile.is_zipfile(p):
            with zipfile.ZipFile(p) as arc:
                for m in set(r['member'] for r in rows).intersection(arc.namelist()):
                    data = arc.read(m)
                    h = digest(data)
                    row = next((r for r in rows if r['member']==m and r['sha256']==h), None)
                    if row:
                        check(row, data)
                        count += 1
        else:
            data = gzip.open(p,'rb').read() if p.suffix=='.gz' else p.read_bytes()
            h = digest(data)
            row = next((r for r in rows if r['sha256']==h),None)
            if row:
                check(row, data)
                count += 1
    if not count:
        sys.exit('Supply a matching .zip, .csv or .csv.gz listed in screen.csv')


if __name__ == '__main__':
    main()
