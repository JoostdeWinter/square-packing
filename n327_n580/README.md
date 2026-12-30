# Packings of 327 and 580 squares with the same fractional side

A box of side 18.58089876587407 holds 327 unit squares, and a box of side 24.58089876587407 holds 580. The digits after the decimal point are the same, because both packings use the same group of tilted squares near a corner. That gives an exact formula for both sides. With f ≈ 0.580898765874068 the only positive root of

41f⁷ + 523f⁶ + 2024f⁵ + 2302f⁴ + 468f³ + 1220f² + 965f − 1481 = 0,

the packings prove **s(327) ≤ 18 + f** and **s(580) ≤ 24 + f**, where s(n) is the side of the smallest square that holds n unit squares.

![The two packings](figures/shared_angle.svg)

| n | Side (rounded up) | Squares Project value, 30 December 2026 | Below it by | Best public coordinates, 30 December 2026 | Below them by | Best Kaggle score |
|---|---|---|---|---|---|---|
| [327](figures/n327.png) | 18.58089876587407 | 18.58378219436039 | 0.002883 | 18.58328670771048 | 0.002388 | the same, by Tyler Vigen |
| [580](figures/n580.png) | 24.58089876587407 | 24.58089876705798 | 0.0000000012 | 24.58089876587421 | 0.00000000000014 | the same, by Nevska (Jeoffrey Dewever) |

The main result is the packing of 327 squares. The packing of 580 squares is hardly shorter than the public one. It is included because it uses the same angle in a different layout.

The scores of Tyler Vigen (24 December 2026) and Nevska (9 December 2026) on the [Kaggle "Squares in Squares" per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard) came first. Both packings here equal those scores in all 50 published decimals. The coordinates behind the two scores are not public and were not used. The equal decimals of the two scores gave the idea to look for a corner that fits both boxes.

## Construction and credits

The packings are built from the ends of public packings in goodpjw2008's [Union Register](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings/versions/339), version 339. The arrangement of the tilted squares in the corners is the work of the authors of those packings.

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
