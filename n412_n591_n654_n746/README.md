# Packings of 412, 591, 654 and 746 squares

Each packing has a side below the value listed by the [Squares Project](https://squaremath.org/frontier.html) and below the best public coordinates found for that count on 27 December 2026.

| n | New side (rounded up) | Squares Project value, 27 December 2026 | Below it by | Below best public coordinates by | Best Kaggle score |
|---|---|---|---|---|---|
| [412](figures/n412.png) | 20.793111958969 | 20.79370398 | 0.000592 | 0.0002711 | 20.790594816949 |
| [591](figures/n591.png) | 24.788663281588 | 24.79489596 | 0.006233 | 0.0000373 | 24.788663281587 |
| [654](figures/n654.png) | 25.986104279277 | 25.98749193 | 0.001388 | 0.0000181 | 25.986104279277 |
| [746](figures/n746.png) | 27.781828985531 | 27.78969079 | 0.007862 | 0.0000029 | 27.781828985531 |

At 591, 654 and 746 the side equals the best score on the [Kaggle "Squares in Squares" per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard) to within 1e-10. At 412 the leaderboard lists a shorter side. The coordinates behind those four scores are not public.

The packing of 412 replaces the longer one in [n412_n413_n547](../n412_n413_n547/), with side 20.793383094244.

The public comparison uses goodpjw2008's [Union Register](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings) on Kaggle and the [Squares-Feeder](https://github.com/AHFE0924/Squares-Feeder) collection of 27 December 2026.

## Construction and credits

The packings of 591, 654 and 746 are refinements of public packings, and nearly all of the credit belongs to the authors of those packings. The packing of 412 is a refinement of the one in [n412_n413_n547](../n412_n413_n547/). A search changed some of the contacts between squares, and all positions and angles were then optimized again.

| n | Starts from | Listed author | Earlier work by |
|---|---|---|---|
| 412 | packing of 412 in this repository | Joost de Winter with Claude Opus 5.6 | |
| 591 | public packing of 591 | prvsiyan | Areeb Ali, jazivxt |
| 654 | public packing of 654 | goodpjw2008's register, with Ross Wade's hopper | samanyu1808, jazivxt, prvsiyan, seddiktrk |
| 746 | public packing of 746 | prvsiyan | Kaliden Aiarys, Malyshev Danil |

[credits.csv](credits.csv) gives the full credit line of each source.

GPT-6.3 Astra (OpenAI) wrote the search, found the packings and made the certificates under the direction of Joost de Winter. Claude Opus 5.6 (Anthropic) checked them and prepared this folder. The [notices](notices/) keep the licences of the sources. No optimality or priority claim is made.

## Check

    python3 verify.py certificates/*.pin
    python3 verify_vertices.py certificates/*.pin

Both use integer arithmetic and test all walls and all 750,427 pairs. The first compares the squares along their edge directions. The second works from the corner points. `witnesses` holds the same packings as Witness/v2 files, and `verification` holds a passing run of the Squares Project verifier for each.

In each certificate the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.

## Figures

Squares tilted by more than 1 degree are orange and the others are blue. Click a figure to enlarge it.

<a href="figures/n412.png"><img src="figures/n412.png" alt="Packing of 412 squares" width="260"></a>
<a href="figures/n591.png"><img src="figures/n591.png" alt="Packing of 591 squares" width="260"></a>
<a href="figures/n654.png"><img src="figures/n654.png" alt="Packing of 654 squares" width="260"></a>
<a href="figures/n746.png"><img src="figures/n746.png" alt="Packing of 746 squares" width="260"></a>
