"""Check the alternative fractional table using fitted corner weights."""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile

import fractional
import verify

ROOT = Path(__file__).resolve().parent
G = 10**9
if not __debug__:
    raise SystemExit("Run with assertions enabled")


def corner(A):
    values = [[int(s) for s in r.split()] for r in (ROOT/"corner.txt").read_text().splitlines()]
    assert len(values)==60 and all(len(r)==60 for r in values)
    assert min(map(min,values))>=0 and max(map(max,values))<=G
    B = [r[:] for r in A]
    for i, row in enumerate(values):
        for j, v in enumerate(row):
            for p in (i,140-i):
                for q in (j,139-j):
                    B[p][q] = v
    assert B == B[::-1] and all(r==r[::-1] for r in B)
    assert B[60:81] == A[60:81]
    assert all(r[60:80] == s[60:80] for r,s in zip(B,A))
    return B


def actual(A):
    B = corner(A)
    for k, original, decrease in fractional.measures(A):
        lines = 2*sum(map(sum,verify.make(B,k)))
        assert lines == 207206409204 + 23200002328*(k-15)
        central = (10*k-116)*(G//10)
        value = lines*G + central**2
        assert original - value == 199440848*G
        yield k, value, decrease


def run():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--quick",action="store_true",help="arithmetic and axes only, hence incomplete")
    arg.add_argument("--sanitize",action="store_true",help="build with UBSan")
    opts = arg.parse_args()
    A = verify.decode()
    data = fractional.table(A,actual)
    assert (ROOT/"stronger.csv").read_text() == data
    print("PASS strict arithmetic margins for",len(data.splitlines())-1,"rows",flush=True)
    B = verify.make(corner(A),15)
    assert sum(map(sum,B)) == 103603204602
    assert 680-75 > 600 and 680+75 < 900
    print("PASS axis minimum",verify.check_axis(B,15),flush=True)
    if opts.quick:
        print("Positive angles not tested.")
        return
    with tempfile.TemporaryDirectory() as d:
        path = Path(d)
        (path/"15").write_text("".join(" ".join(map(str,r))+"\n" for r in B))
        flags = ["-std=c++17", "-O3"]
        if opts.sanitize:
            flags += ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
        compiler = os.environ.get("CXX","c++")
        exe = path/"stronger"
        subprocess.run([compiler, *flags, ROOT/"stronger.cpp", "-o", exe], check=True)
        subprocess.run([exe, path/"15"], check=True)
    print("PASS stronger corner extension assuming both integer and fractional replays passed")


if __name__ == "__main__":
    run()
