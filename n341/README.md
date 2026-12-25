# A packing of 341 squares

![Packing of 341 squares](n341.png)

**s(341) ≤ 18.936435544052** (rounded up at 12 places). The exact side is 591763610751613/31250000000000 = 18.936435544051616.

| Source | Side | Reduction |
|---|---|---|
| [Squares Project value, 25 December 2026](https://squaremath.org/cases/341.html) | 18.94185735896365 | 0.00542181 |
| [Best public coordinates found](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings) (jazivxt), 25 December 2026 | 18.94174010237644 | 0.00530456 |
| [Kaggle per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=387587130), version 106, 24 December 2026 | 18.936435544048 | tie, within 4 × 10⁻¹² |

Kaggle teams reached this score first, and their coordinates are not public. No optimality or priority claim is made.

## Construction and credits

The packing starts from the packing of 304 squares by Nevska (Jeoffrey Dewever), which equals the best Kaggle score for 304. One row of 37 squares was added, running from wall to wall. All positions and angles were then optimized again. This gave side 18.93643968. A search around the bottom left corner, where the two tilted groups meet, and at the ends of these groups removed the remaining 4 × 10⁻⁶.

Gemini Neon (Google) made the packing and its certificate, using the optimization code of this repository. Claude Opus 5.6 (Anthropic) checked it with a separately written exact program and prepared this folder. Both worked under the direction of Joost de Winter. [notices](notices/) lists the sources and licences.

## Check

Run with Python 3 and the standard library:

    python3 verify.py n341.pin
    python3 verify_vertices.py n341.pin

Both use integer arithmetic and test all walls and all 57,970 pairs. `n341.yaml` holds the same packing as a Witness/v2 file, and `verification.log` holds a passing run of the Squares Project verifier.

In `n341.pin` the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.
