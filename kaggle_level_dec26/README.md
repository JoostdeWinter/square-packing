# Packings of 342, 457, 553, 602, 653 and 802 squares

Each packing has a side below the value listed by the [Squares Project](https://squaremath.org/frontier.html) and below the best public coordinates found for that count on 26 December 2026. Each side equals the best score on the [Kaggle "Squares in Squares" per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard) to within 1e-10. The coordinates behind those scores are not public.

| n | New side (rounded up) | Squares Project value, 26 December 2026 | Below it by | Below best public coordinates by | Best Kaggle score | Kaggle team |
|---|---|---|---|---|---|---|
| [342](figures/n342.png) | 18.962240682144 | 18.96430086 | 0.002060 | 0.0000033 | 18.962240682142 | Tyler Vigen |
| [457](figures/n457.png) | 21.854274404573 | 21.85971112 | 0.005437 | 0.0000152 | 21.854274404573 | Nevska |
| [553](figures/n553.png) | 23.957096285922 | 23.96147529 | 0.004379 | 0.0008521 | 23.957096285919 | Nevska |
| [602](figures/n602.png) | 24.964324311014 | 24.97089686 | 0.006573 | 0.0065717 | 24.964324311012 | Nevska |
| [653](figures/n653.png) | 25.973730679394 | 25.97930007 | 0.005569 | 0.0047554 | 25.973730679332 | Tyler Vigen |
| [802](figures/n802.png) | 28.787912603866 | 28.79101529 | 0.003103 | 0.0000005 | 28.787912603866 | Electric Weasle |

The public comparison uses goodpjw2008's [Union Register](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings) on Kaggle and the [Squares-Feeder](https://github.com/AHFE0924/Squares-Feeder) collection of 26 December 2026. The packings of 342 and 553 replace the longer ones in [seventeen_packings_dec24](../seventeen_packings_dec24/).

## Construction and credits

| n | Starts from | Change |
|---|---|---|
| 342 | 342 in [seventeen_packings_dec24](../seventeen_packings_dec24/) | a few contacts changed, then optimized again |
| 457 | public packing of 457 (prvsiyan) | one contact changed, then optimized again |
| 553 | 653 of this folder | two layers of squares removed, 100 squares together |
| 602 | 653 of this folder | one layer of 51 squares removed |
| 653 | public packings of 816, 760 and 378 | the parts joined in a smaller box |
| 802 | public packing of 802 (akibshaikh07) | contacts changed, then optimized again |

A layer is a chain of squares from wall to wall that follows the tilted squares. The packing of 653 owes most to the public packing of 816: 261 of its 266 tilted squares lie within 0.12 of a tilted square there after alignment. The register lists that packing of 816 as its own, found with Ross Wade's hopper, with later improvements by jazivxt, emanuelemiranda and prvsiyan. It lists JoeGun as the first author of the packings of 760 and 378.

[credits.csv](credits.csv) gives the full credit line of each source. A shorter side here does not change who made the starting packings.

Claude Opus 5.6 (Anthropic) wrote the search and found the packings of 342, 553, 602 and 653. GPT-6.3 Astra (OpenAI) found those of 457 and 802 with a solver that contains code by Evan Daniel (MIT License). Both worked under the direction of Joost de Winter. The [notices](notices/) keep the licences of the sources. No optimality or priority claim is made.

## Check

Run with Python 3 and the standard library:

    python3 verify.py certificates/*.pin
    python3 verify_vertices.py certificates/*.pin

Both use integer arithmetic and test all walls and all 1,030,115 pairs. The first compares the squares along their edge directions. The second works from the corner points. `witnesses` holds the same packings as Witness/v2 files, and `verification` holds a passing run of the Squares Project verifier for each.

In each certificate the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.

## Figures

Squares tilted by more than 1 degree are orange and the others are blue. Click a figure to enlarge it.

<a href="figures/n342.png"><img src="figures/n342.png" alt="Packing of 342 squares" width="260"></a>
<a href="figures/n457.png"><img src="figures/n457.png" alt="Packing of 457 squares" width="260"></a>
<a href="figures/n553.png"><img src="figures/n553.png" alt="Packing of 553 squares" width="260"></a>
<a href="figures/n602.png"><img src="figures/n602.png" alt="Packing of 602 squares" width="260"></a>
<a href="figures/n653.png"><img src="figures/n653.png" alt="Packing of 653 squares" width="260"></a>
<a href="figures/n802.png"><img src="figures/n802.png" alt="Packing of 802 squares" width="260"></a>
