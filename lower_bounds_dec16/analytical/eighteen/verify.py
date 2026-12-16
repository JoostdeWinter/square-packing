"""Reconstruct line weights, check all margins, then run all tilt boxes offline."""
from pathlib import Path
import argparse
import hashlib
import os
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
G = 10**9
WALL = 999970000
CORNER = 999475000
POINT = 100000
SOURCESHA = "3b253964687e9abe2e8d7640263b278ee6fbf7f2d25acdbc24bbd7803b346470"
if not __debug__:
    raise SystemExit("Run with assertions enabled")


def decode():
    raw = (ROOT / "FundedData.lean").read_bytes()
    assert hashlib.sha256(raw).hexdigest() == SOURCESHA
    chunks = re.findall(r"def chunk(\d+)[^\[]*\[([^\]]+)\]", raw.decode("utf8"))
    assert [int(i) for i, _ in chunks] == list(range(72))
    seeds = [int(s) for _, body in chunks for s in re.findall("[0-9]+", body)]
    assert len(seeds) == 4549
    A = [[0] * 140 for _ in range(141)]
    for code in seeds:
        code, line = divmod(code, 141)
        code, start = divmod(code, 141)
        w, length = divmod(code, 141)
        assert w > 0 and length > 0 and start + length <= 140
        for y in {line, 140-line}:
            for x in {start, 140-start-length}:
                for j in range(x, x+length):
                    A[y][j] += w
    assert sum(map(sum, A)) == 92046836362
    # Lines 61..79 repeat. On lines 60 and 80 there is also a corner term.
    assert A[61:70] == A[71:80]
    assert all(r[60:70] == r[70:80] for r in A)
    assert all(not any(r[60:80]) for r in A[61:80])
    return A


def make(A, k):
    n = 10*k
    row = [i if i <= 60 else i - n + 140 if i >= n-60 else 70 + i%10
           for i in range(n+1)]
    col = [j if j < 60 else j - n + 140 if j >= n-60 else 70 + j%10
           for j in range(n)]
    B = [[A[p][q] for q in col] for p in row]
    assert B == B[::-1] and all(r == r[::-1] for r in B)
    assert min(map(min, B)) >= 0 and max(map(max, B)) <= G
    if k == 14:
        assert B == A
    return B


def seam12(A):
    patch = {}
    for line in (ROOT / "seam12.txt").read_text().splitlines():
        p, j, w = map(int, line.split())
        assert (p, j) not in patch and 0 <= w <= G
        patch[p, j] = w
    assert set(patch) == {(p,j) for p in range(61) for j in range(60) if max(p,j)>=56}
    assert (56-48)**2*2 > 10**2
    assert max((u-111)**2+(v-11)**2 for u in (110,112) for v in (10,12)) < 10**2
    B = [[patch.get((p,j),A[p][j]) for j in range(60)] for p in range(61)]
    B = [r+r[::-1] for r in B]
    B = B + B[-2::-1]
    assert len(B)==121 and all(len(r)==120 for r in B)
    assert B == B[::-1] and all(r==r[::-1] for r in B)
    return B


def check_axis(B, k):
    # For each cell start, record one directional contribution at each endpoint.
    end = 5*k
    parts = [[sum(sum(B[p][c-5:c+5]) for p in range(i-4, i+6))
              for c in range(end+1)] for i in range(end)]
    w = [max(0, min(c+5,10*k-58)-max(c-5,58)) for c in range(end+1)]
    least = min(parts[j][x] + parts[i][y] + (G//100)*w[x]*w[y]
                for i in range(5, end) for j in range(5, end)
                for x in (i, i+1) for y in (j, j+1))
    assert least >= WALL
    return least


def check_geometry():
    # Corner centers at most 6.75 are covered by the 7.5 corner square.
    # Otherwise the whole projection lies in an open, periodic interval.
    assert 2*75**2 > 100**2
    assert 675-75 == 600 and 675+75 == 750
    assert 620+75 < 700
    assert 700-75 > 600 and 750+75 < 900
    for i, j in ((15,30), (12,25)):
        for u in (i, i+1):
            for v in (j, j+1):
                assert (u-14)**2 + (v-28)**2 < 5**2


def run():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--quick", action="store_true", help="skip positive angles, hence incomplete")
    arg.add_argument("--sanitize", action="store_true", help="build with UBSan")
    opts = arg.parse_args()
    A = decode()
    check_geometry()
    with tempfile.TemporaryDirectory() as d:
        path = Path(d)
        print("k n line_mass patch_mass supplement point_mass margin axis_min")
        for k in range(12, 32):
            B = seam12(A) if k == 12 else make(A, k)
            n = k*k-6
            line = 2*sum(map(sum,B))
            assert line == (137763313388 if k == 12 else 184093672724 + 23200002328*(k-14))
            patch = (10*k-116)**2*(G//100)
            supplement = 0 if k == 12 else (WALL-CORNER)*225  # 4 copies of 7.5 by 7.5
            points = 8*(POINT+(340000 if k==12 else 0))
            threshold = CORNER if k==12 else WALL
            margin = n*threshold - line-patch-supplement-points
            assert margin > 0
            axis = check_axis(B, k)
            print(k,n,line,patch,supplement,points,margin,axis,flush=True)
            if k in (12,13,15):
                (path/str(k)).write_text("".join(" ".join(map(str,r))+"\n" for r in B))
        if opts.quick:
            print("PASS arithmetic and axes only. Positive angles not tested.")
            return
        flags = ["-std=c++17", "-O3"]
        if opts.sanitize:
            flags += ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
        compiler = os.environ.get("CXX","c++")
        exe = path/"check"
        subprocess.run([compiler, *flags, ROOT/"check.cpp", "-o", exe], check=True)
        subprocess.run([exe, path/"15", path/"13", path/"12"], check=True)
    print("PASS s(k^2 - 6) = k for every integer 12 <= k <= 31")


if __name__ == "__main__":
    run()
