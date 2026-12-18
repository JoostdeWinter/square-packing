"""Reproduce the 211-square search seed. The seed contains overlaps.

Output columns are centered x, centered y and orientation in radians. A
nonlinear contact solver is required before this becomes a packing.
"""
from math import cos, sin, radians

def seed():
    k = 15
    a = radians(22)
    c, s = cos(a), sin(a)
    h = (c + s) / 2
    widths = [3, 6, 6, 3]
    counts = [[2, 3, 4, 4, 5, 5], [2, 3, 4, 4, 5, 5],
              [3, 4, 5], [3, 4, 5]]
    arms = []
    offset = []
    for side, (width, rows) in enumerate(zip(widths, counts)):
        cells = []
        for j, count in enumerate(rows):
            y = (1.72 if j == 0 else 1.81) if rows[0] == 2 else 2.04
            y += j / c
            for i in range(count):
                cells.append((width + h + c * i, y - s * i, -a))
        offset.append((width + h - k/2) * s + (y - k/2) * c + 1)
        for j, count in enumerate(rows):
            for i in range(width + count, k):
                cells.append((i + 0.5, j + 0.5, 0))
        for j in range(counts[(side + 1) % 4][0] - 1):
            cells.append((k - 0.5, len(rows) + j + 0.5, 0))
        for x, y, angle in cells:
            for _ in range(side):
                x, y = k - y, x
            arms.append((x, y, angle))
    # Center the tilted 4 by 4 block between opposite arm ends.
    core = []
    for j in range(4):
        for i in range(4):
            u = (offset[3] - offset[1]) / 2 + i - 1.5
            v = (offset[0] - offset[2]) / 2 + j - 1.5
            core.append((k/2 + c*u + s*v, k/2 - s*u + c*v, -a))
    assert len(arms) + len(core) == 211
    return [(x - k/2, y - k/2, t) for x, y, t in core + arms]

if __name__ == '__main__':
    for pose in seed():
        print(' '.join(format(v, '.10g') for v in pose))
