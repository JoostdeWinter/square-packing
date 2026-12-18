# An exact upper bound for 533 unit squares

![Packing of 533 squares](n533.png)

**s(533) ≤ 23.583382363902** (rounded upward at 12 places). The exact side is 23.5833823639015421604161145315403426021884817. This is a numerical tie with Max Gridnev’s earlier score on the Kaggle per-puzzle leaderboard. The certificate proves feasibility. Priority and optimality remain open.

## Comparisons

| Source | Side | Reduction in side |
| --- | ---: | ---: |
| [Squares Project value, 18 December 2026](https://squaremath.org/cases/533.html) (Kirill Tymchishin) | 23.58378219441639 | 0.00039983 |
| Best public coordinates found, [Evgen Dvorkin’s Packing Atlas v57](https://www.kaggle.com/datasets/evgendvorkin/squares-in-squares-dataset-v1/versions/57) | ≈ 23.58378219015189 | ≈ 0.00039983 |
| [Kaggle per-puzzle leaderboard, run 384491173](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=384491173) · Max Gridnev | 23.5833823639020441546… | 5.0e-13 |

The last difference is too small to treat as a competitive win. The Kaggle team's coordinates are not public.

## Construction and credits

The packing has a diagonal band of tilted squares with 33 steps, framed by two copies of a 19-square end pattern. That end pattern comes from the 534-square packing in [Evgen Dvorkin’s Packing Atlas v55](https://www.kaggle.com/datasets/evgendvorkin/squares-in-squares-dataset-v1/versions/55), which the public register credits to JoeGun (jonathan1506). One final row of 23 squares closes the board.

The search, construction and certificates were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. The [notices](notices/) keep the licences and credits of the sources used.

## Verify the geometry

Run `python3 -I -S -B verify.py` from this folder. The check uses the standard library only. It tests every corner against the walls and all 141,778 pairs with integer arithmetic, and checks the bound against [scores.csv](scores.csv).

`python3 -B check_witnesses.py` (needs PyYAML) checks that the Squares Project witness in [witnesses/](witnesses/) describes the same squares as the [integer certificate](certificates/). The [verification log](verification/) records a run of the Squares Project verifier.

In the certificate the header gives n, H and D. The board is [0, H/D]². Each line x, y, t gives the center (x/D, y/D). With a = D² − t², b = 2Dt and d = D² + t², the vectors (a, b)/d and (−b, a)/d give the square's orientation exactly.
