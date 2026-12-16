"""Audit the chord-length certificates or recheck all positions and angles."""
import argparse,hashlib,os,subprocess,tempfile
from pathlib import Path
from fractions import Fraction as Q
ROOT=Path(__file__).resolve().parent
S,V=10**12,10**8
if not __debug__:
    raise SystemExit('Use Python with assertions enabled.')


def load(path):
    header,z,f,g=path.read_text().splitlines()
    n,L,T,D,N=map(int,header.split())
    k,u=divmod(L,S)
    assert 1<=n<=1000 and 3<=k<=31 and 0<u and 4*u<=S
    assert V//2<=T<=V and 1000<=D<=10**12 and 3<=N<=10000
    z=list(map(int,z.split()))
    assert len(z)==N+1 and z[0]==0 and z[-1]==L
    assert all(x+y==L for x,y in zip(z,z[::-1]))
    assert all(0<b-a<=S for a,b in zip(z,z[1:]))
    def mass(text):
        w=list(map(int,text.split()))
        assert len(w)==N and w==w[::-1] and 0<=min(w) and max(w)<=25*V
        return sum(q*(b-a) for q,a,b in zip(w,z,z[1:]))
    F,G=mass(f),mass(g)
    assert 0<F+G<64*V*S and F*L+G*k*(S-u)<n*T*S*S
    sha,line=path.with_suffix('.log').read_text().splitlines()
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    assert line.startswith(f'PASS slices {n} side {L} threshold {T} intervals ')
    return n,Q(L,S)


def compile_checker(path,sanitize=False):
    flags=['-O3','-std=c++17']
    if sanitize:
        flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
    subprocess.run([os.environ.get('CXX','c++'),*flags,ROOT/'chord.cpp','-o',path],check=True)
    return path


def replay(binary,paths):
    result=subprocess.run([binary,*paths],text=True,stdout=subprocess.PIPE,check=True)
    lines=result.stdout.splitlines()
    assert len(lines)==len(paths)
    for path,line in zip(paths,lines):
        assert line.split(' CPU ')[0]==path.with_suffix('.log').read_text().splitlines()[1].split(' CPU ')[0]
        print(line,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sanitize',action='store_true')
    p.add_argument('--audit',action='store_true')
    a=p.parse_args()
    paths=[l.with_suffix('.txt') for l in sorted((ROOT/'validated').glob('*.log'))]
    assert paths
    for path in paths:
        load(path)
    if a.audit:
        print('Arithmetic and receipts only',len(paths))
    else:
        with tempfile.TemporaryDirectory() as td:
            replay(compile_checker(Path(td)/'chord',a.sanitize),paths)
