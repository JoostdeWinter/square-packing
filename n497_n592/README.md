# s(497) and s(592): smaller certified upper bounds

Two exact rational packings that improve the SquareMath upper bounds for 497 and 592 unit squares in a square.

| n | SquareMath bound (15 Dec 2026) | New certified side | Decrease |
|---:|---:|---:|---:|
| 497 | 22.780307202466908 | 22.780287243614347 | 0.000019958852561 |
| 592 | 24.799033590678764 | 24.796759942812403 | 0.002273647866361 |

The exact sides are rational numbers, given in full in the witness files. On the Kaggle per-puzzle leaderboard of 15 December 2026, Nevska holds both counts with essentially the same side. At 497 the new side is 3.9 × 10⁻⁵¹ longer, and at 592 it is 1.3 × 10⁻¹⁷ shorter. These differences are at the level of rounding. Nevska's coordinates are not public, and they were not used. The packings here are the first public coordinates at these sides.

## Construction

The 592 packing combines two tilted sections, from the published packings of [areebbb](https://www.kaggle.com/code/areebbb/sis-how-tight-can-1-000-packings-get) (747 squares) and [avazaku](https://www.kaggle.com/code/avazaku/squares-in-squares-contact-residual-search) (544 squares). Both occupy 7 × 17 grid footprints. One section is transposed so that the two lie along adjacent walls. The remaining rectangles are filled with aligned squares, which gives 441 aligned and 151 tilted squares. A local optimization of positions and angles followed, then a high-precision refinement. See [n592.md](n592.md).

The 497 packing refines the published packing of [prvsiyan](https://www.kaggle.com/code/prvsiyan/a-square-deal-research-to-verified-packings). The search changed which edges separate several nearby pairs of squares, then refined all positions and angles at high precision. See [n497.md](n497.md).

The starting coordinates for both came from [Evan Daniel's atlas](https://evand.github.io/square-packing/frontier.html). Its MIT notice is included, as is the Apache 2.0 licence of the Kaggle notebooks. Global optimality is open for both counts.

## Verification

Each square is given by its centre (x, y) and a unit edge direction (c, d), with c² + d² = 1 exactly. Run `python3 check.py` with Python 3.9 or later. It uses exact rational arithmetic and only the standard library. It checks that every corner lies in the closed container and that every pair of nearby squares is separated along an edge direction of one of the two squares. Contact is allowed.

The files in witnesses/ hold the same data in the Squares Project Witness/v2 format. They also pass the project's own exact verifier.

## Credits

The refinements and the combination were made with GPT-6.3 Astra. Please keep the credits to areebbb, avazaku and prvsiyan for the starting layouts, and to Evan Daniel for the atlas.

## Figures

Tilted squares are orange and upright squares are blue. Click a figure to enlarge it.

<a href="figures/n497.png"><img src="figures/n497.png" alt="Packing of 497 squares" width="280"></a>
<a href="figures/n592.png"><img src="figures/n592.png" alt="Packing of 592 squares" width="280"></a>
