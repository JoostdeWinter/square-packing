# A packing of 862 squares

![Packing of 862 squares](n862.png)

**s(862) ≤ 29.812086455883** (rounded up at 12 places). The exact side is 29.81208645588271925…

| Source | Side | Reduction |
|---|---|---|
| [Squares Project value, 22 December 2026](https://squaremath.org/cases/862.html) | 29.82207525339093 | 0.00998879 |
| Best public coordinates found (alessandrodaldossi) | 29.812333113640822 | 0.00024665 |
| [Kaggle per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=386542042), version 386542042, 22 December 2026 | 29.812086455884 | tie, within 2 × 10⁻¹² |

Kaggle teams reached this score first, and their coordinates are not public. No optimality or priority claim is made.

## Construction and credits

The packing starts from alessandrodaldossi's public packing of 862 squares. It was read from Cosm0rder's [Squares in Squares Database](https://github.com/Cosm0rder/squares-in-squares-database) (21 December 2026, CC BY 4.0). Most of the reduction below the Squares Project value is the work of the public author. A search held the box at the target side and exchanged or rearranged small groups of squares where the overlap was largest. All positions and angles were then optimized again, with one shared angle for squares of the same tilt. Sixty-two squares moved by more than 0.05.

The search and the certificate were produced with Claude Opus 5.6 (Anthropic) under the direction of Joost de Winter. [notices](notices/) lists the sources and licences.

## Check

Run with Python 3 and the standard library:

    python3 verify.py n862.pin
    python3 verify_vertices.py n862.pin

Both use integer arithmetic and test all walls and all 371,091 pairs. `n862.yaml` holds the same packing as a Witness/v2 file, and `verification.log` holds a passing run of the Squares Project verifier.

In `n862.pin` the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.
