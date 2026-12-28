"""Cross-check the requested radius without using the special near-axis argument."""
from pathlib import Path
from check import HALF_BOARD, HALF_UNIT, read_marks, sweep

marks = read_marks(Path(__file__).with_name('m41.txt'))
counts,strips = sweep(marks,[(0,1)],9888)
print(f'PASS. Direct radius 0.4944 sweep over the full quarter-turn used {sum(counts.values())} intervals and {strips} strips.')

# Two exact counterexamples for perturbed inputs. These are geometric
# witnesses, so neither conclusion depends on the subdivision cap.
for half_board,radius,x in ((HALF_BOARD,9700,0),(70500,9888,60500)):
    y = -51174
    nearest = min(max(abs(x-u),abs(y-v)) for u,v in marks)
    if max(abs(x),abs(y))+HALF_UNIT > half_board or nearest <= radius:
        raise ValueError('bad negative control')
    print(f'PASS. Half-board {half_board}, radius {radius}, centre ({x},{y}) has nearest distance {nearest} in scaled units.')
