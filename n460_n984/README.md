# Packings of 460 and 984 squares

Each packing has a side below the value listed by the [Squares Project](https://squaremath.org/frontier.html) and below the best public coordinates found for that count on 27 December 2026. Each side equals the best score on the [Kaggle "Squares in Squares" per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard) to within 1e-12. The coordinates behind those scores are not public.

| n | New side (rounded up) | Squares Project value, 27 December 2026 | Below it by | Below best public coordinates by | Best Kaggle score |
|---|---|---|---|---|---|
| [460](figures/n460.png) | 21.911600046159 | 21.91701603 | 0.005416 | 0.0000018 | 21.911600046158 |
| [984](figures/n984.png) | 31.820292861801 | 31.82278551 | 0.002493 | 0.0000638 | 31.820292861800 |

The public comparison uses goodpjw2008's [Union Register](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings) on Kaggle.

## Construction and credits

Both packings are refinements of public packings, and most of the credit belongs to the authors of those packings.

- 460: a row of nine straight squares was moved about 0.04 to the left, which changed the contacts at the end of a tilted band. All positions and angles were then optimized again.
- 984: a small gap was opened between two squares in the tilted region and two neighbouring squares were realigned. All positions and angles were then optimized again.

| n | Starts from | Listed author | Earlier work by |
|---|---|---|---|
| 460 | public packing of 460 | Alessandro Daldossi and his team | |
| 984 | public packing of 984 | jazivxt | JoeGun, samanyu1808, Sargis Khachatryan, seddiktrk, katsudonchan, akibshaikh07, goodpjw2008 |

[credits.csv](credits.csv) gives the full credit line of each source.

GPT-6.3 Astra (OpenAI) wrote the search, found the packings and made the certificates under the direction of Joost de Winter. Claude Opus 5.6 (Anthropic) checked them and prepared this folder. The [notices](notices/) keep the licences of the sources. No optimality or priority claim is made.

## Check

    python3 verify.py certificates/*.pin
    python3 verify_vertices.py certificates/*.pin

Both use integer arithmetic and test all walls and all 589,206 pairs. The first compares the squares along their edge directions. The second works from the corner points. `witnesses` holds the same packings as Witness/v2 files, and `verification` holds a passing run of the Squares Project verifier for each.

In each certificate the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.

## Figures

Squares tilted by more than 1 degree are orange and the others are blue. Click a figure to enlarge it.

<a href="figures/n460.png"><img src="figures/n460.png" alt="Packing of 460 squares" width="320"></a>
<a href="figures/n984.png"><img src="figures/n984.png" alt="Packing of 984 squares" width="320"></a>
