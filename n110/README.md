# A packing of 110 squares

![Packing of 110 squares](n110.png)

**s(110) ≤ 10.994566127503** (rounded up at 12 places). The exact side is 10.99456612750232205…

| Source | Side | Reduction |
|---|---|---|
| [Squares Project value, 22 December 2026](https://squaremath.org/cases/110.html) (Couzo, Daniel, PingYou Ltd) | 10.9967833966315916 | 0.00221727 |
| Best public coordinates found | 10.996783396631592 | 0.00221727 |
| [Kaggle per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=386542042), version 386542042, 22 December 2026 (bbarclay6) | 10.994566127505 | tie, within 3 × 10⁻¹² |

bbarclay6 reached this score first, on 21 December 2026, and the coordinates are not public. No optimality or priority claim is made.

## Construction and credits

The packing has 46 tilted squares in a bent band along two walls and 64 upright squares. The tilted squares lean by 23.9 to 27.3 degrees.

It starts from the public packing of 156 squares found by Doğa Özden and improved by Mishapolk. That packing was read from Cosm0rder's [Squares in Squares Database](https://github.com/Cosm0rder/squares-in-squares-database) (21 December 2026), which lists it under Apache 2.0. Two layers of squares were removed in each direction, which brings the box from 13 to 11. A search then exchanged, turned or moved small groups of squares where the overlap was largest. All positions and angles were optimized together with linear programs. The contact equations of the result were solved to high precision and rounded to exact fractions.

The search and the certificate were produced with Claude Opus 5.6 (Anthropic) under the direction of Joost de Winter. [notices](notices/) lists the sources and licences.

## Check

Run with Python 3 and the standard library:

    python3 verify.py n110.pin
    python3 verify_vertices.py n110.pin

Both use integer arithmetic and test all walls and all 5,995 pairs. `n110.yaml` holds the same packing as a Witness/v2 file, and `verification.log` holds a passing run of the Squares Project verifier.

In `n110.pin` the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.
