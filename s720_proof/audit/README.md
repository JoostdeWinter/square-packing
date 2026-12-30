# Separate check of the geometric lower bounds at exact poses

Run `python -IB audit/clip.py` from the main folder. This is an optional diagnostic. It cannot certify coverage of a continuum. The full proof uses `python -IB replay.py --threads 4`.

The script tests 33 locations taken from difficult boxes in the search for the table, 360 reproducible random locations, and 384 placements at or close to the grid, including nearly zero tilt and nearly 45 degrees. The numbers in `stress.txt` are just coordinates. Each pose has a rational bounding-box position and a rational half-angle tangent. Rounding the short decimal inputs to the specified dyadic grid defines the pose exactly.

The small C program includes the unmodified geometric code. It follows boxes containing that pose by cyclic bisection and returns the greatest of the positive lower bounds it encounters, stopping after seven positive values. It verifies containment at each step. The production checker covers both children of a split and never uses this sampling procedure.

For the comparison, Python computes the rotated vertices as rational numbers. The scale includes both edge slope denominators. Every intersection with a mesh line then has integer coordinates in scaled units. The code clips the polygon to cells, takes signed areas by the shoelace formula, checks that their sum is one unit square and separately integrates all chords along the internal integer lines. Exact division and rational comparisons are required. The exact mass at each pose must be at least one and must dominate the largest returned lower bound for that pose.

The [run](clip.log) checked 777 poses and compared the maximum over seven positive bounds at each, 5,439 values in all. Nothing in the main proof assumes this sample is representative. The largest lower bound at a sample may exceed the smallest bound accepted by the full replay because this test continues subdividing.
