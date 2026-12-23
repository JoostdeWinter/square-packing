# Packings of 464, 509 and 817 squares

Each packing has a side below the Squares Project value and below the best public coordinates found for that count. The [Kaggle "Squares in Squares" per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=385943355) (version 385943355, 21 December 2026) has practically the same sides. These are numerical ties. The teams named below reached the scores first, and their coordinates are not public.

| n | New side (rounded up) | Squares Project value, 22 December 2026 | Below it by | Below best public coordinates by | New side minus Kaggle score | Kaggle team |
|---|---|---|---|---|---|---|
| 464 | 21.976800836198 | 21.97984240610038 | 0.00304157 | 0.00232680 | −8.8 × 10⁻¹¹ | Cats and boxes |
| 509 | 22.985368650718 | 22.98740803508432 | 0.00203938 | 0.00073981 | −1.4 × 10⁻¹² | htnhtn |
| 817 | 28.983614747965 | 28.98380725622472 | 0.00019251 | 0.00019251 | below 10⁻³² | P = NP |

The leaderboard prints 12 decimal places. For 817 an earlier version lists the score of P = NP to 50 decimal places, and the last column uses that value.

## Construction and credits

- 464 and 509 are pinwheels: a tilted core with four arms, surrounded by upright squares. With 421 and 556 in [pinwheels_dec16](../pinwheels_dec16/) they give four consecutive cases of n = k² − 20, for k = 21 to 24. The pinwheel design comes from others. The earliest pinwheels found are the packings of 109 squares by Guilherme Dias da Fonseca (6 November 2026) and Samanyu-dev (7 November 2026). These two also follow Evan Daniel's pinwheels of December 2026. The best public packings of 464 and 509 have two arms.
- 817 refines the public packing in prvsiyan's [A Square Deal](https://www.kaggle.com/code/prvsiyan/a-square-deal-research-to-verified-packings) (Apache 2.0), which builds on work by JoeGun (jonathan1506), Ross Wade and avazaku. Sixteen squares moved by more than 0.05.

A search with GPT-6.3 Astra (OpenAI) first reached the sides 21.976813148, 22.985369457 and 28.983617894. A second search with Claude Opus 5.6 (Anthropic) rearranged small groups of squares, mostly near the ends of the arms, and optimized all positions and angles again. It also produced the certificates. Both searches were done under the direction of Joost de Winter. The public packings were read from Cosm0rder's [Squares in Squares Database](https://github.com/Cosm0rder/squares-in-squares-database) (21 December 2026). The [notices](notices/) keep the licences of the sources. No optimality or priority claim is made.

## Check

Run with Python 3 and the standard library:

    python3 verify.py certificates/*.pin
    python3 verify_vertices.py certificates/*.pin

Both use integer arithmetic and test all walls and all 570,038 pairs. The first compares the squares along their edge directions. The second works from the corner points. `witnesses` holds the same packings as Witness/v2 files, and `verification` holds a passing run of the Squares Project verifier for each.

In each certificate the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.

## Figures

Tilted squares are orange and upright squares are blue. Click a figure to enlarge it.

<a href="figures/n464.png"><img src="figures/n464.png" alt="Packing of 464 squares" width="280"></a>
<a href="figures/n509.png"><img src="figures/n509.png" alt="Packing of 509 squares" width="280"></a>
<a href="figures/n817.png"><img src="figures/n817.png" alt="Packing of 817 squares" width="280"></a>
