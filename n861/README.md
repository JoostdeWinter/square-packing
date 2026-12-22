# A packing of 861 squares

![Packing of 861 squares](n861.png)

**s(861) ≤ 29.795414630711** (rounded up at 12 places). The exact side is 29.79541463071034583…

| Source | Side | Reduction |
|---|---|---|
| [Squares Project value, 22 December 2026](https://squaremath.org/cases/861.html) | 29.79613087702604 | 0.00071625 |
| Best public coordinates found (cosmorin) | 29.79588092270505 | 0.00046629 |
| [Kaggle per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=385943355), version 385943355, Max Gridnev | 29.795414630711 | tie at 12 places |

The Kaggle team reached this score first, and its coordinates are not public. No optimality or priority claim is made.

## Construction and credits

The packing starts from cosmorin's public packing of 861 squares, which its credit line traces to jazivxt. It was read from Cosm0rder's [Squares in Squares Database](https://github.com/Cosm0rder/squares-in-squares-database) (21 December 2026, CC BY 4.0). A search tried small pieces of other known packings at the places that fix the side, and then optimized all positions and angles again. Eighteen squares moved by more than 0.05.

The search and the certificate were produced with Claude Opus 5.6 (Anthropic) under the direction of Joost de Winter. [notices](notices/) lists the sources and licences.

## Check

Run with Python 3 and the standard library:

    python3 verify.py n861.pin
    python3 verify_vertices.py n861.pin

Both use integer arithmetic and test all walls and all 370,230 pairs. `n861.yaml` holds the same packing as a Witness/v2 file, and `verification.log` holds a passing run of the Squares Project verifier.

In `n861.pin` the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.
