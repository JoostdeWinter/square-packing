# A packing of 932 squares

![Packing of 932 squares](n932.png)

**s(932) ≤ 30.932447667953** (rounded up at 12 places). The exact side is 30.93244766795299624…

| Source | Side | Reduction |
|---|---|---|
| [Squares Project value, 22 December 2026](https://squaremath.org/cases/932.html) | 30.93446154106614 | 0.00201387 |
| Best public coordinates found (akibshaikh07) | 30.932666725150504 | 0.00021905 |
| [Kaggle per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=386542042), version 386542042, 22 December 2026 | 30.932447667954 | tie, within 2 × 10⁻¹² |

Kaggle teams reached this score first, and their coordinates are not public. No optimality or priority claim is made.

## Construction and credits

The packing starts from akibshaikh07's public packing of 932 squares. It was read from Cosm0rder's [Squares in Squares Database](https://github.com/Cosm0rder/squares-in-squares-database) (21 December 2026), which lists it under Apache 2.0. Most of the reduction below the Squares Project value is the work of the public author. A search held the box at the target side and exchanged or rearranged small groups of squares where the overlap was largest. All positions and angles were then optimized again, with one shared angle for squares of the same tilt. Twenty-one squares moved by more than 0.05.

The search and the certificate were produced with Claude Opus 5.6 (Anthropic) under the direction of Joost de Winter. [notices](notices/) lists the sources and licences.

## Check

Run with Python 3 and the standard library:

    python3 verify.py n932.pin
    python3 verify_vertices.py n932.pin

Both use integer arithmetic and test all walls and all 433,846 pairs. `n932.yaml` holds the same packing as a Witness/v2 file, and `verification.log` holds a passing run of the Squares Project verifier.

In `n932.pin` the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.
