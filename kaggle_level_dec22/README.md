# Packings of 593, 735, 924 and 925 squares at the Kaggle level

Each packing has a side below the Squares Project value and below the best public coordinates found for that count. On the Kaggle "Squares in Squares" per-puzzle leaderboard ([version 385943355](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=385943355), 21 December 2026), each side agrees with the best score to within 3 × 10⁻¹¹. These are numerical ties. The teams named below reached the scores first, and their coordinates are not public.

| n | New side (rounded up) | Squares Project value, 22 December 2026 | Below it by | Below best public coordinates by | New side minus Kaggle score | Kaggle team |
|---|---|---|---|---|---|---|
| 593 | 24.815407554092 | 24.81755742895241 | 0.00214987 | 0.00053829 | −5.9 × 10⁻¹³ | Max Gridnev |
| 735 | 27.596043116632 | 27.60024228531471 | 0.00419917 | 0.00266675 | −1.0 × 10⁻¹³ | Sunstone North Lab |
| 924 | 30.841618468929 | 30.84765846623297 | 0.00604000 | 0.00008810 | +2.6 × 10⁻¹¹ | htnhtn |
| 925 | 30.854303993129 | 30.86037473876967 | 0.00607075 | 0.00050542 | −5.0 × 10⁻¹³ | Max Gridnev |

## Construction and credits

The starting layouts and exchanged pieces come from the [Squares in Squares Database](https://github.com/Cosm0rder/squares-in-squares-database) of Cosm0rder (version 41, 21 December 2026), which collects public Kaggle packings and lists the source of each count.

- 593 starts from the public packing in prvsiyan's A Square Deal (Apache 2.0). A small region near one end of a tilted block fixed its side. A piece from the public 335-square packing (JoeGun, CC BY 4.0), mirrored and turned, opened that region. 49 squares changed position.
- 735 starts from the 735-square packing in folder [n735_n912_n978](../n735_n912_n978/) of this repository, whose README gives the earlier credits. Both ends of the diagonal band now follow the end pattern of the public 534-square packing (JoeGun, CC BY 4.0), and the middle of the band was rebuilt with pieces from other public packings. 55 squares changed position.
- 924 starts from the public packing in goodpjw2008's Union and Register Packings (CC BY 4.0). 13 squares changed position. Most of the reduction below the Squares Project value is the work of the public authors.
- 925 starts from the public packing of cosmorin (CC BY 4.0). 75 squares changed position. Most of the reduction below the Squares Project value is the work of the public authors.

The search and the certificates were produced with Claude Opus 5.6 (Anthropic) under the direction of Joost de Winter. The [notices](notices/) keep the licences of the sources. No optimality or priority claim is made.

## Check

`python3 -I -S -B verify.py` checks all walls and all 1,299,049 pairs with integer arithmetic, using the standard library only. The checker follows the one in [kaggle_level_dec21](../kaggle_level_dec21/). `witnesses` holds the same packings as Witness/v2 files, `python3 -B check_witnesses.py` (needs PyYAML) confirms that they describe the same squares, and `verification` holds a passing run of the Squares Project verifier for each. `scores.csv` lists the exact sides and all comparisons.

In each certificate the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.

## Figures

Tilted squares are orange and upright squares are blue. Click a figure to enlarge it.

<a href="figures/n593.png"><img src="figures/n593.png" alt="Packing of 593 squares" width="280"></a>
<a href="figures/n735.png"><img src="figures/n735.png" alt="Packing of 735 squares" width="280"></a>
<a href="figures/n924.png"><img src="figures/n924.png" alt="Packing of 924 squares" width="280"></a>
<a href="figures/n925.png"><img src="figures/n925.png" alt="Packing of 925 squares" width="280"></a>
