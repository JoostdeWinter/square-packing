# Packings of 412, 413 and 547 squares

![Packing of 413 squares](figures/n413.png)

| n | Side, rounded up | [Squares Project](https://squaremath.org/atlas.html), 26 December 2026 | Shortest public coordinates, 26 December 2026 | Shorter than the public coordinates by | Best Kaggle score |
|---:|---:|---:|---:|---:|---:|
| 412 | 20.793383094244 | 20.793703983742 | 20.793703983221 | 0.000320 | 20.790594816949 |
| 413 | 20.813406576193 | 20.816982985617 | 20.815945998861 | 0.002539 | 20.813390559534 |
| 547 | 23.855274835657 | 23.857731851065 | 23.857705685729 | 0.002430 | 23.854605714637 |

The exact sides are the ratios in the first line of each certificate. The public coordinates are those of the [union register](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings) of goodpjw2008, which credits JoeGun (jonathan1506) and jazivxt for 412 and 413 and samanyu1808 for 547.

The packing of 413 squares is within 0.000017 of the best score on the [Kaggle per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard). At 412 and 547 the best scores are lower by 0.0028 and 0.0007. Kaggle teams reached these scores first, and I found no public coordinates for them. No optimality or priority claim is made.

New packings in this repository normally reach the best Kaggle score. These three are an exception. Each is shorter than every packing of the same count with public coordinates that I found.

## Construction and credits

Two bands of tilted squares form an L along two walls, and straight squares fill the rest. This shape is known from many public Kaggle packings.

In a band, a row of m squares fits between vertical walls of straight squares, which fixes its angle for a given side. Partway, a band may shift sideways by one column. This rule came from comparing earlier attempts with the tilt angles and row lengths in the public packings of 374, 415 and 456 squares. No public packing served as a starting point. Compared with the public packing of the same count, 324 of 412, 334 of 413 and 507 of 547 centres lie within 0.1 of a centre there.

The search chose the rows and the straight squares together, allowed small overlaps, and then removed the overlaps by moving rows and single squares. A sequence of linear programs made the box smaller.

Claude Opus 5.6 (Anthropic) wrote the search, found the packings and prepared this folder, under the direction of Joost de Winter.

## Check

Run with Python 3 and the standard library:

    python3 verify.py certificates/*.pin
    python3 verify_vertices.py certificates/*.pin

Both use integer arithmetic and test all walls and all pairs. `witnesses` holds the same packings as Witness/v2 files, and `verification` holds passing runs of the Squares Project verifier.

In a `.pin` file the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.

The folder `search` holds the programs of the search (C++17 and Python with numpy and scipy). They run on a clock, so repeated runs differ.
