# A packing of 544 unit squares

![Packing of 544 squares](n544.png)

The rational coordinates in this archive prove

**s(544) ≤ 23.7941295452996529005056.**

A convenient upward rounding is **23.7941295452997**. Sunstone North Lab reported an effectively matching Kaggle score on 13 December 2026. The contribution here is an explicit construction that shortens the best public coordinates in the accompanying survey. No claim of priority, global optimality or official acceptance is made.

![Proposed arrangement and a closer view of the altered joint](comparison.svg)

## How the joint changed

The starting arrangement combines **75** squares from a public packing for 542 with **469** from a public packing for 544. A weighted cut of a bipartite graph selects which squares to keep. Each edge penalizes a clash between two squares from different parents. The selection favors the 542-square parent near the joint between the two inclined bands. Most of the substitution occurs in a regular grid. The useful changes are local.

For example, a square near (6.56, 6.57) in the 544-square parent leaned approximately 1.81° clockwise. Its replacement near (6.51, 6.68) leans 1.29° counterclockwise. Four centres in the original 544-square parent move by more than 0.1 unit when matched to the nearest new centres in the same frame. These are descriptive measurements of the change. The proof of the bound uses the full set of rational positions.

The [source notes](SOURCES.md) and [reconstruction](method/rebuild/README.md) credit the two parents. The [selection table](method/selected.csv) gives the zero-based row of each selected square within its parent count. After the cut, the search refitted the contacts, optimized the side and certified the resulting coordinates.

## Comparisons

| Benchmark on 16 December 2026 | Side | Amount saved |
|---|---:|---:|
| SquareMath reference from avazaku | 23.7957047220507566 | 0.0015751767511036994944 |
| Same reference after uniform centre contraction | ≈ 23.795704722045823 | > 0.00157517674617 |
| Best public estimate in this survey | 23.794231132662776668 | 0.0001015873631237674944 |
| Sunstone North Lab on Kaggle | 23.794129545299754019… | ≈ 1.01 × 10⁻¹³ |

The last figure is too small to establish a meaningful advantage. Both results round up to 23.794129545300 at 12 decimal places. The survey comprises 126 distinct file hashes in 64 public collections. It cannot exclude unexamined sources.

There is also a simple exact distinction from the older SquareMath arrangement. It has **143** squares whose edges deviate from the nearest axis by more than 15°. The new packing has **155**. For a unit edge (c,s), this is the test |2cs| > 1/2. The count is invariant under box symmetry, relabelling and uniform centre contraction. It compares the two archived witnesses only. No coordinates from Sunstone North Lab were needed.

## Verify without installing anything

From the extracted folder, use Python 3.9 or later.

```sh
python3 verify.py
```

This offline check uses only the Python standard library. It verifies all four walls, all 147,696 pairs in each packing, equality of the two new coordinate formats and the numerical comparisons. It also recomputes the contraction threshold of the old packing. The included audit rows document the public-file survey separately.

- [witnesses/n-0544.yaml](witnesses/n-0544.yaml) contains the Witness/v2 rational corners in JSON-compatible YAML.
- [witnesses/n-0544.txt](witnesses/n-0544.txt) is the compact integer certificate. The header is n, H and D. Each row x, y, t specifies the centre (x/D, y/D) and a unit edge ((D²−t²)/(D²+t²), 2Dt/(D²+t²)). The box is [0,H/D]².
- [receipts/project](receipts/project) records local results from the two project verification routes. Both accept the proposed Witness/v2 file. The [replay notes](REPLAY.md) give the commands to recreate the certificates.

GPT-6.3 Astra (OpenAI) performed the search, reconstruction, numerical optimization and checks.
