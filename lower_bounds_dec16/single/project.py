"""Read and audit one-dimensional coverage certificates, or replay with C++17."""
from fractions import Fraction as Q
import hashlib,subprocess,tempfile,os,argparse
from pathlib import Path
ROOT=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('Run with assertions enabled.')


def load(path):
    header,z,w=path.read_text().splitlines()
    n,L,T,D,N,*extra=map(int,header.split())
    V=10**8
    if n<0:
        n=-n
        S,R=extra
        assert R>=200 and T==V
        assert 10**12<=S<=10**13
    else:
        assert not extra
        S=10**13
    assert 1<=n<=1000 and 3*S<=L<=32*S and 0<T<=2*V and 100<D<=2*10**9
    z=list(map(int,z.split()))
    w=list(map(int,w.split()))
    assert 3<=N==len(w)<=10000 and N+1==len(z) and z[0]==0 and z[N]==L
    assert 0<=min(w) and max(w)<=128*V and w==w[::-1]
    assert all(x+y==L for x,y in zip(z,z[::-1]))
    assert all(0<b-a<=S for a,b in zip(z,z[1:]))
    v=sum(q*(b-a) for q,a,b in zip(w,z,z[1:]))
    ratio=Q(v*L,S*S*T)
    assert ratio>0
    if extra:
        assert ratio==n and L%S!=0
    else:
        assert ratio<n
    sha,record=path.with_suffix('.log').read_text().splitlines()
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    assert record.startswith(f'PASS projection {n} side {L} threshold {T} intervals ')
    return n,Q(L,S)


def compile_checker(path,sanitize=False):
    flags=['-O3','-std=c++17']
    if sanitize:
        flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
    subprocess.run([os.environ.get('CXX','c++'),*flags,ROOT/'projection.cpp','-o',path],check=True)
    return path


def replay(binary,paths):
    result=subprocess.run([binary,*paths],text=True,stdout=subprocess.PIPE,check=True)
    lines=result.stdout.splitlines()
    assert len(lines)==len(paths)
    for path,line in zip(paths,lines):
        assert line.startswith('PASS projection ')
        print(line,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sanitize',action='store_true')
    p.add_argument('--audit',action='store_true')
    a=p.parse_args()
    paths=[l.with_suffix('.txt') for l in sorted((ROOT/'fields').glob('*.log'))]
    assert paths
    for path in paths:
        load(path)
    if a.audit:
        print('Arithmetic and receipts only',len(paths))
    else:
        with tempfile.TemporaryDirectory() as td:
            replay(compile_checker(Path(td)/'projection',a.sanitize),paths)
