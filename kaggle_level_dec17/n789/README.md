# An exact upper bound for 789 unit squares

![Packing of 789 squares](n789.png)

**s(789) ≤ 28.583388862841** (rounded upward at 12 places). The exact side is 28.5833888628407760746902956187294432207182405. This is a numerical tie with Tyler Vigen’s earlier score on the Kaggle per-puzzle leaderboard. The certificate proves feasibility. Priority and optimality remain open.

## Comparisons

| Source | Side | Reduction in side |
| --- | ---: | ---: |
| [Squares Project value, 18 December 2026](https://squaremath.org/cases/789.html) (Sergio Fernández Rubio (GeiserX)) | 28.59001643983735 | 0.00662758 |
| Best public coordinates found, [cosmorin’s Squares in Squares database v13](https://www.kaggle.com/datasets/cosmorin/squares-in-squares-database/versions/13) | ≈ 28.589053943331177 | ≈ 0.00566508 |
| [Kaggle per-puzzle leaderboard, run 384491173](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=384491173) · Tyler Vigen | 28.5833888628409301812… | 1.5e-13 |

The last difference is too small to treat as a competitive win. The Kaggle team's coordinates are not public.

## Construction and credits

The packing has a diagonal band of tilted squares with 43 steps, framed by two copies of the same 19-square end pattern from the 534-square packing in [Evgen Dvorkin’s Packing Atlas v55](https://www.kaggle.com/datasets/evgendvorkin/squares-in-squares-dataset-v1/versions/55), which the public register credits to JoeGun (jonathan1506). A fitted corner from an auxiliary 327-square strip settled the tilted band. One final row of 28 squares closes the board.

The search, construction and certificates were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. The [notices](notices/) keep the licences and credits of the sources used.

## Verify the geometry

Run `python3 -I -S -B verify.py` from this folder. The check uses the standard library only. It tests every corner against the walls and all 310,866 pairs with integer arithmetic, and checks the bound against [scores.csv](scores.csv).

`python3 -B check_witnesses.py` (needs PyYAML) checks that the Squares Project witness in [witnesses/](witnesses/) describes the same squares as the [integer certificate](certificates/). The [verification log](verification/) records a run of the Squares Project verifier.

In the certificate the header gives n, H and D. The board is [0, H/D]². Each line x, y, t gives the center (x/D, y/D). With a = D² − t², b = 2Dt and d = D² + t², the vectors (a, b)/d and (−b, a)/d give the square's orientation exactly.
