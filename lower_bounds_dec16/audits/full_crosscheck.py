"""Compare complete serialized trees using the original and batched generators."""
import json
import sys
import tempfile
from pathlib import Path
from math import floor, ceil

if not __debug__:
    raise SystemExit('Enable assertions.')
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import verify as v
import full_batch

G = v.geo.G
Q = v.Q


def cases():
    # A nonzero rational offset and unusually deep trees.
    info = json.loads((ROOT/'smallalt/deliver/proofs/19.json').read_text())
    yield ('tiny/19', v.replay_small.box(Q(info['frame']), Q(info['side'])),
           [(r[0], r[1]) for r in info['roots']])

    # Ordinary quadrant; exercise every depth on axes and at the fold.
    hi = ceil(G*Q('8.90725')/2)
    def quadrant(span, p, q):
        return floor(span), floor(span), hi, hi
    yield ('quadrant', quadrant, [(j, depth) for j in (0, 40, 83) for depth in range(1, 9)])

    # Mixed lower bounds and upper bounds in all four translated windows.
    data = json.loads((ROOT/'micro/receipts/G963_31.109661.json').read_text())
    high = ceil(G*(Q(data['L'])/2-7))
    for tag in ('b00', 'b01', 'b10', 'b11'):
        def box(span, p, q, name=tag):
            lo = floor(span)
            return (lo if name[1]=='0' else G, lo if name[2]=='0' else G,
                    8*G if name[1]=='0' else high, 8*G if name[2]=='0' else high)
        yield (tag, box, [(j, d) for name, j, d, *rest in data['receipts'] if name==tag])


def main():
    count = 0
    with tempfile.TemporaryDirectory() as work:
        path = Path(work)/'reference'
        for name, box, trees in cases():
            for j, depth in trees:
                v.geo.angle_tree(j, depth, box, path)
                assert path.read_text()==full_batch.expand(j, depth, box), (name, j, depth)
                count += 1
            print('PASS', name, len(trees), 'trees', flush=True)
    assert count == 444
    print('PASS', count, 'tree encodings. This diagnostic checks no pose coverage.')


if __name__ == '__main__':
    main()
