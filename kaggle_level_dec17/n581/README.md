# An explicit packing of 581 unit squares

![Packing of 581 squares](n581.png)

The enclosed rational coordinates prove the upper bound

**s(581) ≤ 24.5937748817863849602048 = 240173582829945165627 / 9765625000000000000.**

The shorter upward rounding **24.5937748817864** is also valid. This is an effective match to Sunstone North Lab’s earlier score. The contribution for review is an explicit arrangement that improves the publicly available coordinates surveyed here. This package makes no claim of global optimality, first discovery or official acceptance.

![Comparison of the diagonal strips in the two packings](comparison.svg)

## Why this packing is different

The construction starts with a 19-square end pattern taken from a public 534-square packing. It uses that end twice, with a reflection at the far end. Between them, the strip shifts across the grid in six sections. Their signed lengths are **+7, +3, −7, −7, −3, −7**. The magnitudes count grid diagonals. Each sign chooses which way to shift across the strip. Four squares fit at the junctions and three in the intermediate rows. The [construction notes](method/rebuild/README.md) give the indexing and the origin of the end pattern.

Let d be the fractional part of the side. The initial rectangle has dimensions 22 + d and 24 + d. It holds 533 squares, five more than its 22 × 24 grid. Two more columns contribute 48 squares. A final optimization adjusts the connector at square 481 (one-based) and refits the contacts. Only the score for 581 was used as a target. The program never takes a 581-square reference packing as input.

The old and new arrangements cannot coincide after relabelling, translating, uniformly contracting the centres or applying a symmetry of the box. For a unit edge (c,s), classify a square by whether |2cs| exceeds 0.96. The old arrangement has **93** such squares and the new one **94**. In both packings all remaining squares have |2cs| below 0.03. The verifier proves these counts exactly. They do not determine whether Sunstone North Lab used this same geometry.

## Comparisons

| Reference | Side | Reduction in the proposed side |
|---|---:|---:|
| [SquareMath](https://squaremath.org/cases/581.html) on 16 December 2026 | 24.5960431177971122 | 0.0022682360107272397952 |
| Same coordinates contracted to first contact | ≈ 24.596043117089284 | > 0.00226823530289 |
| Best estimate in the sampled public files | 24.596043116631751847 | 0.0022682348453668867952 |
| [Kaggle](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=383697876) · Sunstone North Lab | 24.59377488178651707292144384885118582521640615186371 | ≈ 1.32 × 10⁻¹³ |

The last gap is too small to claim a meaningful advantage over the Kaggle team. Its displayed side and the new bound both round **up** to 24.593774881787 at 12 decimal places. The public-file comparison is a numerical survey of 120 distinct file hashes across 62 collections. It cannot exclude unexamined public or private packings. See [sources and attribution](SOURCES.md).

## Verify without installing anything

From the extracted folder, use Python 3.9 or later.

```sh
python3 verify.py
```

This offline check uses only the Python standard library. It verifies all four walls, all 168,490 pairs in each packing, equality of the two new coordinate formats and the numerical comparisons. It also recomputes the contraction threshold of the old packing. The included audit rows document the public-file survey separately.

- [witnesses/n-0581.yaml](witnesses/n-0581.yaml) contains the Witness/v2 rational corners in JSON-compatible YAML.
- [witnesses/n-0581.txt](witnesses/n-0581.txt) is the compact integer certificate. The header is n, H and D. Each row x, y, t specifies the centre (x/D, y/D) and a unit edge ((D²−t²)/(D²+t²), 2Dt/(D²+t²)). The box is [0,H/D]².
- [receipts/project](receipts/project) records local results from the two project verification routes. Both accept the proposed Witness/v2 file. The [replay notes](REPLAY.md) give the commands to recreate the certificates.

GPT-6.3 Astra (OpenAI) performed the search, reconstruction, numerical optimization and checks.
