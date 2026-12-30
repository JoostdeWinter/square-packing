# A packing of 327 squares with an exact side

A box of side 18.58089876587407 holds 327 unit squares. The exact side is 18 + f, where f ≈ 0.580898765874068 is the only positive root of

41f⁷ + 523f⁶ + 2024f⁵ + 2302f⁴ + 468f³ + 1220f² + 965f − 1481 = 0.

So **s(327) ≤ 18 + f**, where s(n) is the side of the smallest square that holds n unit squares.

The work was done by GPT-6.3 Astra (OpenAI), under the direction of Joost de Winter. It had the idea for the construction, found the packing, derived the exact formula, and wrote the certificates and the programs that check them.

<a href="figures/n327.png"><img src="figures/n327.png" alt="Packing of 327 squares" width="420"></a>

| Packing of 327 squares | Side | The packing here is shorter by |
|---|---|---|
| here (rounded up) | 18.58089876587407 | |
| Squares Project, 30 December 2026 | 18.58378219436039 | 0.002883 |
| best public coordinates found, 30 December 2026 | 18.58328670771048 | 0.002388 |
| best Kaggle score, by Tyler Vigen | equal in all 50 published decimals | |

Tyler Vigen's score on the [Kaggle "Squares in Squares" per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard) dates from 24 December 2026 and came first. No public coordinates behind that score were found, and none were used.

## Construction and credits

- **Both ends of the diagonal band** come from a public packing of 580 squares in goodpjw2008's [Union Register](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings/versions/339), version 339. The register lists jazivxt as its author and credits JoeGun (jonathan1506). The arrangement of the tilted squares in the two corners is their work.
- **The idea** came from the scores of Tyler Vigen for 327 squares and Nevska (Jeoffrey Dewever) for 580 squares, which have the same decimals. This suggested looking for a corner that fits both boxes. Nevska published the packing of 580 squares with that side on 24 December 2026 in [Squares in Squares Explorer files](https://www.kaggle.com/datasets/nevska/squares-in-squares-explorer-files).
- **New here** are the nine layers of three tilted squares in the middle and the exact formula.

[credits.csv](credits.csv) gives the full credit line of each source. The [notices](notices/) keep the licences.

[comparison.svg](figures/comparison.svg) shows the earlier public packing of 327 squares next to this one. [Geometry-327.md](algebraic/Geometry-327.md) derives the formula from the contacts between the squares.

Claude Opus 5.6 (Anthropic) checked the packing once more. No optimality or priority claim is made.

## Check

There are two kinds of certificate. The files in `algebraic` place the squares at exactly the side 18 + f. The file in `certificates` uses ordinary fractions, and its side is larger by about 1.5 × 10⁻⁵³.

    python3 verify.py certificates/n327.pin
    python3 verify_vertices.py certificates/n327.pin
    python3 algebraic/check327.py
    python3 algebraic/vertices327.py

All four use integer arithmetic only and test all walls and all 53,301 pairs of squares. Of each pair of programs, one compares the squares along their edge directions and the other works from the corner points. [Proof.md](algebraic/Proof.md) explains the exact version. `witnesses` holds the fractions as a Witness/v2 file, and `verification` holds a passing run of the Squares Project's independent checker.

In the file in `certificates` the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.
