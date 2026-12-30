# A packing of 327 squares with an exact side

A box of side 18.58089876587407 holds 327 unit squares. The exact side is 18 + f, where f ≈ 0.580898765874068 is the only positive root of

41f⁷ + 523f⁶ + 2024f⁵ + 2302f⁴ + 468f³ + 1220f² + 965f − 1481 = 0.

So **s(327) ≤ 18 + f**, where s(n) is the side of the smallest square that holds n unit squares.

![The packing of 327 squares and the second example](figures/shared_angle.svg)

| Packing of [327 squares](figures/n327.png) | Side | The packing here is shorter by |
|---|---|---|
| here (rounded up) | 18.58089876587407 | |
| Squares Project, 30 December 2026 | 18.58378219436039 | 0.002883 |
| best public coordinates found, 30 December 2026 | 18.58328670771048 | 0.002388 |
| best Kaggle score, by Tyler Vigen | equal in all 50 published decimals | |

Tyler Vigen's score on the [Kaggle "Squares in Squares" per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard) dates from 24 December 2026 and came first. No public coordinates behind that score were found, and none were used.

## 580 squares: first published by Nevska

The best packing of 580 squares belongs to Nevska (Jeoffrey Dewever). It has side 24.58089876587407, with the same decimals as the side for 327. Nevska reached this score on 9 December 2026 and published the coordinates on 24 December 2026 in [Squares in Squares Explorer files](https://www.kaggle.com/datasets/nevska/squares-in-squares-explorer-files), which credits the arrangement to Sergio Fernández Rubio. The equal decimals in Nevska's and Tyler Vigen's scores gave the idea to look for a corner that fits both boxes.

This folder also holds a packing of 580 squares with the exact side 24 + f, in which the tilted squares lie in other places. It is a second example of the same formula. It is not a new record, and the credit for the side belongs to Nevska.

## Construction and credits

Both packings here are built from the ends of public packings in goodpjw2008's [Union Register](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings/versions/339), version 339. The arrangement of the tilted squares in the corners is the work of the authors of those packings.

| n | Taken from | Listed author | Earlier work by | New here |
|---|---|---|---|---|
| 327 | both ends: public packing of 580 | jazivxt | JoeGun (jonathan1506) | nine layers of three tilted squares in the middle |
| 580 | lower left end: public packing of 487 | malyshev | JoeGun (jonathan1506), Malyshev Danil | 22 layers of three tilted squares in the middle |
| 580 | upper right end: public packing of 580 | jazivxt | JoeGun (jonathan1506) | |

[credits.csv](credits.csv) gives the full credit line of each source. The [notices](notices/) keep the licences.

[comparison_327.svg](figures/comparison_327.svg) shows the earlier public packing of 327 squares next to this one. [Geometry-327.md](algebraic/Geometry-327.md) derives the formula from the contacts between the squares, and [Geometry-580.md](algebraic/Geometry-580.md) describes the packing of 580.

GPT-6.3 Astra (OpenAI) made the new layers, the exact formula and the certificates under the direction of Joost de Winter. Claude Opus 5.6 (Anthropic) checked them and prepared this folder. No optimality or priority claim is made.

## Check

There are two kinds of certificate. The files in `algebraic` place the squares at exactly the sides 18 + f and 24 + f. The files in `certificates` use ordinary fractions, and their sides are larger by about 1.5 × 10⁻⁵³ for 327 and 2.5 × 10⁻⁶² for 580.

    python3 verify.py certificates/*.pin
    python3 verify_vertices.py certificates/*.pin
    python3 algebraic/check327.py
    python3 algebraic/vertices327.py
    python3 algebraic/check580.py
    python3 algebraic/vertices580.py

All six use integer arithmetic only and test all walls and all pairs of squares (53,301 and 167,910). Of each pair of programs, one compares the squares along their edge directions and the other works from the corner points. [Proof.md](algebraic/Proof.md) explains the exact version. `witnesses` holds the fractions as Witness/v2 files, and `verification` holds a passing run of the Squares Project's independent checker for each.

In each file in `certificates` the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.
