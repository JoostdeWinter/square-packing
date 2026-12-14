# A local obstruction on five squares

Assume five closed unit squares lie in [0,5]² with positive separation.
Each square contains both points in its row. All five avoid the points
(4,2.5), (4.1,2) and (2.5,2). These conditions are incompatible.

| Square | First point | Second point | Initial bins | Bins after using predecessor |
|---|---|---|---:|---:|
| A | (0.5,1.7) | (0.9,1) | 24 | — |
| B | (1,0.9) | (1.7,1.5) | 22 | 12 |
| C | (2,0.9) | (2.5,1) | 24 | 24 |
| D | (2.5,1.7) | (3.3,1.5) | 24 | 23 |
| E | (3.5,1.7) | (3.3,2.5) | 24 | 0 |

Run `python3 -IB five.py`. The two Python files five.py and spot.py
suffice. This proof uses neither the original verifier nor the 8,400 rows.

The three points to avoid belong to other tiles in each full assignment
where the obstruction is used. Each of the five tiles must also avoid
the other four tiles' anchors. The initial construction uses six subintervals
per bin, as described in PROOF.md. Apply the separating-axis contraction
once from A to B, then B to C, C to D and D to E. Step two can shrink
polygons even when all 24 orientations remain possible at bin resolution.
The final tile has no possible orientation. Removing any one extra point
leaves this four-step test inconclusive. This does not imply feasibility.

## Link to the larger computation

The original 24-bin calculation uses tiles 0, 2, 7, 9 and 14 on row 4320.
The full certificate on that row uses its own grid and additional
constraints. This small example needs no nearest-mark assumption.

Run `python3 -IB locate.py` to test all eight board symmetries against the
assignment table. Fourteen rows contain the pattern, including the three
points on other tiles. All fourteen already have certificates in proofs.txt.
They do not increase the count of verified eliminations.
