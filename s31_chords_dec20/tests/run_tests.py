"""Extra tests of the chord checker. Run from anywhere: python3 -IB tests/run_tests.py
Python 3.9 or later and g++. Run get_data.py first.

1. Random packings. random_packings.cc builds real packings of disjoint unit squares in the 6 x 6
   container, pushes the squares into near contact and passes them to the update functions of
   check.cc. A true centre must never leave its polygon, and such a state must never be closed.
2. Planted errors. The same test runs on five copies of check.cc with one deliberate error each.
   It has to notice them.
3. Chord depths. The 64 chord depths and wall margins of check.cc are compared with chord lengths
   computed directly with exact fractions.
"""
from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FLAGS = ['-std=c++17', '-O3', '-ffp-contract=off', '-march=native']
PLANTED = {
    'pair distance too large by 0.05%':
        ('mid[k][j]=dot(m.v,norm[k+j])*(D/2)/m.den;',
         '{mid[k][j]=dot(m.v,norm[k+j])*(D/2)/m.den;mid[k][j]+=mid[k][j]/2000;}'),
    'larger of the two endpoint supports':
        ('lam[k][d]=min(support(l),support(r));', 'lam[k][d]=max(support(l),support(r));'),
    'wall margin too large by 0.0003':
        ('radiusMin[k]=lam[k][0]/(B*B);', 'radiusMin[k]=lam[k][0]/(B*B)+300;'),
    'last exit of an edge in place of the first':
        ('if(wide(z)*v<wide(u)*(w+z)){u=z;v=w+z;}', 'if(u==v||wide(z)*v>wide(u)*(w+z)){u=z;v=w+z;}'),
    'chord depth too large by 0.0003':
        ('h[k]=min(depth(l),depth(r));', 'h[k]=max(depth(l),depth(r))+300;'),
}


def build(include, out, extra=()):
    subprocess.run(['g++', *FLAGS, *extra, '-I', str(include), str(HERE / 'random_packings.cc'), '-o', str(out)],
                   check=True, stderr=subprocess.DEVNULL)


def run(exe, count, seed):
    p = subprocess.run([str(exe), str(count), str(seed)], cwd=ROOT / 'data', text=True, stdout=subprocess.PIPE)
    return p.returncode, p.stdout.strip().splitlines()


def random_packings(tmp, count):
    ok = True
    for label, extra, n, seed in (('default build', (), count, 11), ('all planes (-DPLAIN)', ('-DPLAIN',), count // 2, 12)):
        exe = tmp / ('test' + str(seed))
        build(ROOT, exe, extra)
        code, lines = run(exe, n, seed)
        print(label)
        for line in lines:
            print('  ' + line)
        ok &= code == 0
    return ok


def planted(tmp, count):
    source = (ROOT / 'check.cc').read_text()
    found = {}
    for i, (label, (old, new)) in enumerate(PLANTED.items()):
        if source.count(old) != 1:
            raise SystemExit('planted error does not apply: ' + label)
        folder = tmp / ('planted' + str(i))
        folder.mkdir()
        (folder / 'check.cc').write_text(source.replace(old, new))
        build(folder, folder / 'test')
        code, lines = run(folder / 'test', count, 7)
        found[label] = code != 0
        print(f'  {label}: {lines[-1]}')
    return found


def chord_depths(tmp):
    probe = tmp / 'probe.cc'
    probe.write_text('#define main case_entry\n#include "check.cc"\n#undef main\n'
                     'int main(){geom();for(int k=0;k<B;k++)printf("%d %d %d\\n",k,h[k],radiusMin[k]);}\n')
    subprocess.run(['g++', '-std=c++17', '-O1', '-I', str(ROOT), str(probe), '-o', str(tmp / 'probe')],
                   check=True, stderr=subprocess.DEVNULL)
    rows = [tuple(map(int, line.split())) for line in
            subprocess.check_output([str(tmp / 'probe')], text=True).splitlines()]
    D = 10**6

    def frame(t):
        return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)

    def chord(t, d):
        # Exact length of the horizontal line at height d from the centre inside the unit square.
        c, s = frame(t)
        lo = hi = None
        for ax, ay in ((c, s), (-s, c)):
            if ax == 0:
                if abs(d * ay) > F(1, 2):
                    return F(0)
                continue
            a, b = sorted(((-F(1, 2) - d * ay) / ax, (F(1, 2) - d * ay) / ax))
            lo = a if lo is None else max(lo, a)
            hi = b if hi is None else min(hi, b)
        return max(F(0), hi - lo)

    angles = sharp = 0
    for k, h, margin in rows:
        ts = [F(k, 64) + F(j, 64 * 400) for j in range(401)]
        if F(k, 64) ** 2 + 2 * F(k, 64) <= 1 <= F(k + 1, 64) ** 2 + 2 * F(k + 1, 64):   # bin with tan(pi/8)
            ts += [F(k, 64) + F(j, 64 * 10**6) for j in range(505000, 512001, 5)]
            if not (2 * h + D) ** 2 <= 2 * D * D < (2 * (h + 1) + D) ** 2:
                return False
        if min(chord(t, F(h, D)) for t in ts) < 1:
            return False
        if any(margin > D * (abs(frame(t)[0]) + abs(frame(t)[1])) / 2 for t in ts):
            return False
        sharp += min(chord(t, F(h + 2, D)) for t in ts) < 1
        angles += len(ts)
    print(f'  {angles} angles in 64 bins: every chord at depth h[k] has length at least 1')
    print(f'  h[k] + 2 already gives a shorter chord in {sharp} of 64 bins, and no wall margin exceeds the half-width')
    return sharp == 64


def main():
    count = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        print('1. Random packings')
        first = random_packings(tmp, count)
        print('2. Planted errors, 400 packings each (FAIL means the error was noticed)')
        found = planted(tmp, 400)
        print('3. Chord depths')
        third = chord_depths(tmp)
    missed = [label for label, hit in found.items() if not hit]
    print('Random packings:', 'PASS' if first else 'FAIL')
    print('Planted errors noticed:', sum(found.values()), 'of', len(found), '| not noticed:', missed or 'none')
    print('Chord depths:', 'PASS' if third else 'FAIL')
    # The random test rarely puts a square exactly at a chord threshold, so the last planted
    # error is expected to pass it. Step 3 covers the chord depths exactly.
    expected = missed in ([], ['chord depth too large by 0.0003'])
    sys.exit(0 if first and third and expected else 1)


if __name__ == '__main__':
    main()
