# Rebuilding the six-interval 581-square starting layout

The only coordinate input to this stage is `end534.tsv`, a 19-square fragment of a public 534-square layout. The program generates the central strip and surrounds it with horizontal and vertical rows. It uses the Kaggle per-puzzle side for 581 as a numerical target during fitting.

## Replay

Use Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and g++ with C++17 support. This run used Linux x86-64, GCC 14.2.0 and NumPy's 80-bit extended precision. The binary is built in a temporary directory. From this directory run

```sh
python3 construct.py output
```

The output `output/p581-base4.flt` starts with the side length. Each subsequent row gives a center x, center y and rotation in radians for one unit square. With the reference toolchain I obtained side 24.593774921376154072 and SHA-256 `04a69b0182b3d4ca41666c99c597974bc78df9075d6810332eda6f59ae31cd9c`. Processor-specific optimizations and LP solver versions can change the floating-point result.

This file is an intermediate seed. Its side is still roughly 0.00000003959 above the Kaggle target. The subsequent contact optimization and integer verification are separate stages in the submission package.

## Geometry

Use a base rectangle with dimensions 22 + d and 24 + d. Take the same end pattern twice. For the far end, swap the coordinates, negate the angle and rotate the placement 180 degrees about the center of the rectangle.

Use diagonals of the integer grid. Each signed interval specifies the number of diagonal steps and the direction of a unit shift in x − y. In order the intervals are +7, +3, −7, −7, −3 and −7. This advances 16 units in x and 18 units in y between junctions at (3, 2) and (19, 20). The seven-step intervals have five tilted-row spacings each. The three-step intervals have two each. Put four squares in each junction row and three in each intermediate row. Both ends already include a junction row. Fill either side of this strip with grid squares, leaving the fractional margin on opposite sides of the two grids.

The resulting rectangle contains 533 squares, five more than 22 × 24. Fit contact constraints with a smooth overlap objective and successive linear programs. Append two columns of 24 squares each to obtain 581.

The interval lengths were inspired by the repeated four-square rows and shorter transitions in public packings for 228, 534, 790 and 847. The search enumerated compatible sequences and both transverse orientations, then fitted candidates to the target. This replay fixes the selected sequence, so it does not require rerunning the search. The leaderboard team for 581 was Sunstone North Lab. This reconstruction uses no 581-square coordinates from that team.

## Source of the end pattern

The source is [Evgen Dvorkin’s Packing Atlas](https://www.kaggle.com/datasets/evgendvorkin/squares-in-squares-dataset-v1), file `submission_V54.csv`, SHA-256 `3b1fb922dfdfa3be85e19e836f298f5bccb49acc9755a4bd276b626632226c74`. The record for 534 in the leaderboard snapshot was listed under Nevska. An aggregated dataset and a leaderboard entry alone do not establish who first found this arrangement.

The extractor selects n = 534, centers its bounding box, reduces the angles modulo a quarter turn, and makes small corrections by linear programming. It takes square indices 0, 1, 2, 3, 5, 4, 6, 7, 8, 9, 93, 94, 95, 96, 97, 98, 99, 113 and 114 in that order. To audit the fragment from the original file, run

```sh
python3 extract.py /path/to/submission_V54.csv
```

The extraction reproduced all 19 rows of `end534.tsv` byte for byte.
