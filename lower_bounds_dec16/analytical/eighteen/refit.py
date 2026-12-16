"""Fractional extension using the adjusted 68-by-68 corner."""
import argparse,os,subprocess,tempfile
from pathlib import Path
import fractional,verify
ROOT=Path(__file__).resolve().parent
G=10**9
if not __debug__:
    raise SystemExit("Run with assertions enabled")


def build(A,k):
    assert 15<=k<=31
    grid=verify.make(A,k)
    rows=[[int(z) for z in s.split()] for s in (ROOT/'refit.txt').read_text().splitlines()]
    assert len(rows)==68 and all(len(r)==68 for r in rows)
    for i,row in enumerate(rows):
        for j,w in enumerate(row):
            assert 0<=w<=G
            if i>=60 or j>=60:
                assert w>=grid[i][j]
            for p in {i,10*k-i}:
                for q in {j,10*k-1-j}:
                    grid[p][q]=w
    assert grid==grid[::-1] and all(r==r[::-1] for r in grid)
    assert 2*sum(map(sum,grid))==207174271716+23200002328*(k-15)
    return grid


def actual(A):
    # The cut and its removed column are at least 7.91 from the walls.
    assert 791>680 and 680-75>600 and 680+75<820
    for k,original,decrease in fractional.measures(A):
        B=build(A,k)
        D=verify.make(A,k)
        p=(k//2)*10
        assert B[p]==D[p]
        assert all(r[p-1:p+1]==t[p-1:p+1] for r,t in zip(B,D))
        value=2*sum(map(sum,B))*G+((10*k-116)*(G//10))**2
        assert original-value==231578336*G
        yield k,value,decrease


def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--quick',action='store_true')
    arg.add_argument('--sanitize',action='store_true')
    opts=arg.parse_args()
    A=verify.decode()
    data=fractional.table(A,actual)
    assert (ROOT/'refit.csv').read_text()==data
    grid=build(A,15)
    assert sum(map(sum,grid))==103587135858
    print('PASS arithmetic',len(data.splitlines())-1,'endpoints, axis minimum',verify.check_axis(grid,15),flush=True)
    if opts.quick:
        print('Coverage of positive angles omitted.')
        return
    with tempfile.TemporaryDirectory() as td:
        folder=Path(td)
        (folder/'15').write_text(''.join(' '.join(map(str,r))+'\n' for r in grid))
        flags=['-std=c++17','-O3']
        if opts.sanitize:flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
        subprocess.run([os.environ.get('CXX','c++'),*flags,ROOT/'refit.cpp','-o',folder/'refit'],check=True)
        subprocess.run([folder/'refit',folder/'15'],check=True)
    print('PASS corner refit subject to the integer and fractional checks')


if __name__=='__main__':
    main()
