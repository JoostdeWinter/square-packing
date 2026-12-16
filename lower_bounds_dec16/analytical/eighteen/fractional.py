"""Reproduce the fractional shift theorem and the table of strict lower endpoints."""
import argparse
import csv
import io
import os
from pathlib import Path
import subprocess
import tempfile

import verify

ROOT = Path(__file__).resolve().parent
G = 10**9
WALL = 999970000
LOW = 16000000
HIGH = 180000000
if not __debug__:
    raise SystemExit("Run with assertions enabled")


def measures(A):
    # At the two walls meeting this seam, the tangential line mass lost
    # per unit of shortening is 10 times the column sum at phase zero.
    assert verify.G == G and verify.WALL == WALL
    assert A == A[::-1] and all(r == r[::-1] for r in A)
    assert all(not any(r[70:80]) for r in A[59:82])
    assert all(not any(r[58:82]) for r in A[70:80])
    assert [r[69] for r in A] == [r[70] for r in A]
    strip = 10 * sum(r[70] for r in A[:59])
    extras = (2+58+32+95) * (G//1000)
    assert strip == 1588349580 and extras == 187000000

    # Uniformly in the shift up to HIGH/G, the seam is at distance
    # at least 7.91 from the closer wall and the deleted interval has
    # radius at most 0.09 in the original coordinates.
    assert 791 > 750 and 791-142 > 600 and 791 > 660+71
    assert 2*71**2 > 100**2 and 142**2 > 2*100**2
    assert 660-71 > 580
    assert HIGH < G//5 and LOW > 0
    for k in range(16, 32):
        B = verify.make(A, k)
        p = 10*(k//2)
        assert min(p, 10*k-p)*G//10 - HIGH//2 >= 791*(G//100)
        assert not any(B[p][p-1:p+1])
        assert sum(r[p] for r in B) == sum(r[p-1] for r in B)
        assert 10*sum(r[p] for r in B) == 2*strip
        lines = 2*sum(map(sum,B))
        assert lines == 184093672724 + 23200002328*(k-14)
        central = (10*k-116)*(G//10)
        supplements = (WALL-verify.CORNER)*225 + 8*verify.POINT
        assert supplements == 112175000
        # The constant coefficient uses 1/G^2 units. The first-order
        # coefficient uses 1/G units and multiplies the integer shift d.
        constant = (lines+supplements)*G + central**2
        decrease = 2*central + 4*(strip-extras)
        assert decrease > 2*HIGH
        yield k, constant, decrease


def table(A, source=measures):
    rows = []
    for k, constant, decrease in source(A):
        for j in range(7, k*k):
            n = k*k-j

            def margin(d):
                return n*WALL*G - constant + d*(decrease-d)

            if margin(HIGH) <= 0:
                break
            lo, hi = LOW, HIGH
            while hi-lo > 1:
                mid = (lo+hi)//2
                if margin(mid) > 0:
                    hi = mid
                else:
                    lo = mid
            assert LOW < hi <= HIGH and margin(hi) > 0
            assert lo == LOW or margin(lo) <= 0
            whole, tail = divmod(k*G-hi, G)
            rows.append((n,f"{whole}.{tail:09d}",k,hi,margin(hi)))
    out = io.StringIO()
    w = csv.writer(out,lineterminator="\n")
    w.writerow(["n","lower","k","shift_1e9","margin_1e18"])
    w.writerows(sorted(rows))
    return out.getvalue()


def run():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--quick",action="store_true",help="arithmetic only, hence incomplete")
    arg.add_argument("--sanitize",action="store_true",help="build with UBSan")
    opts = arg.parse_args()
    A = verify.decode()
    data = table(A)
    assert (ROOT/"fractional.csv").read_text() == data
    print("PASS strict arithmetic margins for",len(data.splitlines())-1,"rows",flush=True)
    if opts.quick:
        print("Positive angles not tested.")
        return
    with tempfile.TemporaryDirectory() as d:
        path = Path(d)
        (path/"reference.txt").write_text("".join(" ".join(map(str,r))+"\n" for r in A))
        flags = ["-std=c++17", "-O3"]
        if opts.sanitize:
            flags += ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
        compiler = os.environ.get("CXX","c++")
        exe = path/"fractional"
        subprocess.run([compiler, *flags, ROOT/"fractional.cpp", "-o", exe], check=True)
        subprocess.run([exe, path/"reference.txt"], check=True)
    print("PASS fractional extension assuming the integer replay passed")


if __name__ == "__main__":
    run()
