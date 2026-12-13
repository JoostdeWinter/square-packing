"""Optional cross-check. Supply the v3 ZIP and 37-case ZIP in that order."""
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
from csv import DictReader
import sys
def require(test,reason):
    if not test:raise ValueError(reason)
def load(path):
    if path.is_file():
        with ZipFile(path) as z:
            def read(name):
                key,=[x for x in z.namelist() if x.rsplit('/',1)[-1]==name]
                return z.read(key)
            return load_pair(read)
    return load_pair(lambda k:(path/k).read_bytes())
def load_pair(read):
    r,p=[read(k+'.txt') for k in ('assignments','proofs')]
    print('assignments',sha256(r).hexdigest(),'proofs',sha256(p).hexdigest())
    rows,proofs=r.decode().splitlines(),p.decode().splitlines()
    require(len(rows)==len(proofs) and all(t.strip() for t in proofs),'missing proofs')
    require(len(set(tuple(t.split()[:-1]) for t in rows))==len(rows),'repeated assignment')
    opens=[t for t,q in zip(rows,proofs,strict=True) if q=='-']
    print('listed',len(rows),'with certificate',len(rows)-len(opens),'open',len(opens))
    return rows,opens
home=Path(__file__).resolve().parent
first,second=map(Path,sys.argv[1:])
r,a=load(first)
s,b=load(second)
t,c=load(home)
require((len(r),len(s),len(t))==(8400,37,11),'unexpected input sizes')
require(a==s and b==t and not c,'handoff mismatch')
for case,line in zip(DictReader((home/'cases.csv').open()),t,strict=True):
    require(r[int(case['original_row'])-1]==line,'original row mismatch')
print('PASS all 8400 listed assignments have a certificate across the three archives.')
print('This comparison checks handoffs and presence only. Replay each archive separately.')
