# Packings of 704, 759 and 966 squares

Each packing has a side below the value listed by the [Squares Project](https://squaremath.org/frontier.html) and below the best public coordinates found for that count on 25 December 2026. The [Kaggle "Squares in Squares" per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard) lists a shorter side at all three counts. Those coordinates are not public.

| n | New side (rounded up) | Squares Project value, 25 December 2026 | Below it by | Below best public coordinates by | Above best Kaggle score by | Kaggle team |
|---|---|---|---|---|---|---|
| [704](figures/n704.png) | 26.955486382570 | 26.95817957498179 | 0.00269319 | 0.00164471 | 0.00077451 | VitalyR |
| [759](figures/n759.png) | 27.964516325992 | 27.96996092424815 | 0.00544460 | 0.00124263 | 0.00217356 | Cats and boxes |
| [966](figures/n966.png) | 31.563159365002 | 31.56635242493761 | 0.00319306 | 0.00319306 | 0.00127722 | Cats and boxes |

The public comparison uses the Squares Project value, the sides in its open issues and goodpjw2008's [Union Register](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings) on Kaggle (25 December 2026). The packing of 759 replaces the longer one in [seventeen_packings_dec24](../seventeen_packings_dec24/).

## Construction and credits

| n | Starts from | Change |
|---|---|---|
| 704 | 759 of this folder | one layer of 55 squares removed |
| 759 | public packing of 704 (prvsiyan, after JoeGun and emanuelemiranda) | one layer of 55 squares inserted |
| 966 | public packing of 904 (samanyu1808, improved by several others) | one layer of 62 squares inserted |

A layer is a chain of squares from wall to wall that follows the tilted squares. In each case the squares near the gaps were then rearranged by a search, and all positions and angles were optimized again. In the packing of 966, 330 of the 358 tilted squares lie at a position of the public packing of 904, within 0.12 after alignment.

The names above are the authors listed for each starting packing. [credits.csv](credits.csv) gives the full credit line of each source. A shorter side here does not change who made the starting packings.

Claude Opus 5.6 (Anthropic) wrote the search, found the packings and made the certificates under the direction of Joost de Winter. The [notices](notices/) keep the licences of the sources. No optimality or priority claim is made.

## Check

Run with Python 3 and the standard library:

    python3 verify.py certificates/*.pin
    python3 verify_vertices.py certificates/*.pin

Both use integer arithmetic and test all walls and all 1,001,212 pairs. The first compares the squares along their edge directions. The second works from the corner points. `witnesses` holds the same packings as Witness/v2 files, and `verification` holds a passing run of the Squares Project verifier for each.

In each certificate the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.

## Figures

Squares tilted by more than 1 degree are orange and the others are blue. Click a figure to enlarge it.

<a href="figures/n704.png"><img src="figures/n704.png" alt="Packing of 704 squares" width="260"></a>
<a href="figures/n759.png"><img src="figures/n759.png" alt="Packing of 759 squares" width="260"></a>
<a href="figures/n966.png"><img src="figures/n966.png" alt="Packing of 966 squares" width="260"></a>
