"""Optional audit of the n=534 fragment using the original Atlas CSV."""
from io import StringIO
import hashlib
from construct import np, sys, Path, ROOT
from relaxation import lp, geom

INPUT_SHA256 = "3b1fb922dfdfa3be85e19e836f298f5bccb49acc9755a4bd276b626632226c74"
INDICES = [0, 1, 2, 3, 5, 4, 6, 7, 8, 9, 93, 94, 95, 96, 97, 98, 99, 113, 114]


def extract(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != INPUT_SHA256:
        raise ValueError("Expected submission_V54.csv with the recorded SHA-256")
    data = np.loadtxt(path, delimiter=",", skiprows=1, usecols=(1, 3, 4, 5))
    lo, hi = np.searchsorted(data[:, 0], [534, 535])
    a = data[lo:hi, 1:].copy()
    assert len(a) == 534
    a[:, 2] = (a[:, 2] + np.pi/4) % (np.pi/2) - np.pi/4
    c, s = np.cos(a[:, 2]), np.sin(a[:, 2])
    radii = ((abs(c)+abs(s)) * 0.5)[:, None]
    lower = (a[:, :2] - radii).min(axis=0)
    upper = (a[:, :2] + radii).max(axis=0)
    length = max(upper-lower)
    a[:, :2] -= (lower+upper-length)*0.5
    # Reproduce decimal conversion in the original atlas normalization.
    tmp = StringIO()
    np.savetxt(tmp, a)
    tmp.seek(0)
    a = np.loadtxt(tmp, dtype=np.longdouble)
    length = np.longdouble(repr(float(length)))
    a[abs(a[:, 2]) < 2e-12, 2] = 0
    radius = 2e-7
    for _ in range(5):
        result = lp(a, length, 0, 0, radius, freeze=True, pen=0)
        if result is None:
            radius *= 1.6
            continue
        a, length, rate, _ = result
        gap = geom(a, length, 0, 0)[0].min()
        if gap > -1.2e-17 and abs(rate) < .025:
            break
        radius = max(20*abs(gap), radius*min(.1, max(.0002, 2*abs(rate))), 3e-15)
    return a[INDICES]


if __name__ == "__main__":
    fragment = extract(Path(sys.argv[1]))
    text = "".join("\t".join(map(str, row))+"\n" for row in fragment)
    if len(sys.argv) > 2:
        Path(sys.argv[2]).write_text(text)
    if text != (ROOT / "end534.tsv").read_text():
        raise ValueError("Fragment differs from end534.tsv. Check the toolchain.")
    print("All 19 rows match end534.tsv")
