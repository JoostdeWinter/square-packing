"""Set up the 127-square trial in a lower-left coordinate frame."""
import numpy as np


def initial(source, side=11.798):
    base = np.loadtxt(source)
    if base.shape != (127, 3) or not np.isfinite(base).all():
        raise ValueError("Expected 127 finite rows of x, y and angle")

    # Keep the tilted squares, in source order. Numbering starts at zero.
    keep = np.abs(base[:, 2]) > .05
    if keep.sum() != 56 or not keep[110]:
        raise ValueError("Unexpected source layout")
    base[:, 0] -= 1
    base[110] = (.67, 6.12, -.47)
    tilted = base[keep]

    # Each pair counts squares from the left and right walls, respectively.
    lower = [(3, 8), (1, 7), (0, 6), (0, 6), (0, 6), (0, 4), (0, 2), (0, 1)]
    upper = [(5, 6), (3, 4), (2, 3), (2, 0), (1, 0)]
    aligned = []
    for rows, from_bottom in ((lower, True), (upper, False)):
        for j, (left, right) in enumerate(rows):
            y = j + .5 if from_bottom else side - j - .5
            aligned.extend((i + .5, y, 0.) for i in range(left))
            aligned.extend((side - i - .5, y, 0.) for i in range(right))

    return np.vstack([aligned, tilted, [10.27, 8.11, -.58]])
