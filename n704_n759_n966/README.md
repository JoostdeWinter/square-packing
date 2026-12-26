# Packings of 704, 759 and 966 squares

Each packing has a side below the value listed by the [Squares Project](https://squaremath.org/frontier.html). At 759 and 966 the side is also below the best public coordinates found on 26 December 2026. At 704 it equals them to within 1e-11. The [Kaggle "Squares in Squares" per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard) lists a shorter side at all three counts. Those coordinates are not public.

| n | New side (rounded up) | Squares Project value, 26 December 2026 | Below it by | Below best public coordinates by | Above best Kaggle score by | Kaggle team |
|---|---|---|---|---|---|---|
| [704](figures/n704.png) | 26.954730210327 | 26.95817957 | 0.003449 | same side | 0.00001834 | Sunstone North Lab |
| [759](figures/n759.png) | 27.964510886106 | 27.96996092 | 0.005450 | 0.00000203 | 0.00216812 | Tyler Vigen |
| [966](figures/n966.png) | 31.562661445573 | 31.56635242 | 0.003691 | 0.00035636 | 0.00078087 | Cats and boxes |

The public comparison uses goodpjw2008's [Union Register](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings) on Kaggle (26 December 2026), whose packings of these three counts were improved by jazivxt on that day. At 704 the arrangement there is nearly the same as here.

The packings of 26 December replace the longer ones of 25 December in this folder, with sides 26.955486382570, 27.964516325992 and 31.563159365002. Those are kept in [commit 5ccd72b](https://github.com/JoostdeWinter/square-packing/tree/5ccd72b/n704_n759_n966). The packing of 759 also replaces the one in [seventeen_packings_dec24](../seventeen_packings_dec24/).

## Construction and credits

| n | Starts from | Change |
|---|---|---|
| 704 | 759 of this folder | one layer of 55 squares removed |
| 759 | public packing of 704 (prvsiyan, after JoeGun and emanuelemiranda) | one layer of 55 squares inserted |
| 966 | public packing of 904 (samanyu1808, improved by several others) | one layer of 62 squares inserted |

A layer is a chain of squares from wall to wall that follows the tilted squares. In each case the squares near the gaps were then rearranged by a search, and all positions and angles were optimized again. In the packing of 966, 339 of the 360 tilted squares lie within 0.12 of a tilted square of the public packing of 904 after alignment.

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
