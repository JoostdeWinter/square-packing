# An exact upper bound for 847 unit squares

![Packing of 847 squares](n847.png)

**s(847) ≤ 29.5917693484302277517312**. The rational side is **36122765317907992861/1220703125000000000**. This is a numerical tie with Max Gridnev’s earlier per-puzzle score. The certificate proves feasibility. Priority and optimality remain open.

![Reference and proposed coordinates](comparison.svg)

## Comparisons

| Source | Side | Reduction in side |
| --- | ---: | ---: |
| [SquareMath verified](https://squaremath.org/cases/847.html) | 29.5960431180681916 | 0.0042737696379638482688 |
| Same reference after uniform contraction of centers | ≥ 29.5960431166321560343373 | ≥ 0.0042737682019282826061 |
| Best numerical estimate from the public files screened | ≈ 29.596043116631776466 | ≈ 0.0042737682015487142688 |
| [Kaggle](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=384130835) · Max Gridnev | 29.59176934843050010942538913878734892360604252886882 | 2.7236E-13 |

The last difference is too small to treat as a competitive win. The project’s 12-place upper bound, rounded upward, is **29.591769348431**. The comparison above uses the full recorded decimal.

## Construction and credits

The 29 × 27 core contains 789 squares. Two rows of 29 upright squares complete the packing. The signed steps are 7, 3, 7, 7, 3, 4, −3, −3, −7. The two ends use a 19-square pattern from the 534 packing in [Evgen Dvorkin’s Packing Atlas v55](https://www.kaggle.com/datasets/evgendvorkin/squares-in-squares-dataset-v1/versions/55). The public register associates that packing with JoeGun (jonathan1506). The search used the target score and the 534 fragment to generate this arrangement.

The number of squares tilted more than 15° from the nearest axis changes from **104** in the SquareMath reference to **117** in the new witness. Relabeling, reflecting, rotating the entire box, translating or uniformly scaling just the centers preserves this count. Those operations alone cannot produce the new witness from the old one.

## Verify the geometry

Run `python3 verify.py` from this directory. The offline check uses the standard library only. It checks all four walls and every one of the 358,281 pairs in both packings. It also checks that the two proposed witness encodings describe the same squares and that the improvement survives contraction of the old packing.

- [Compact certificate](witnesses/n-0847.txt) and [rational corners](witnesses/n-0847.yaml)
- [Numerical construction](method/README.md) and [replay instructions](REPLAY.md)
- [Exact check output](receipts/check.txt) and [local SquareMath checker results](receipts/project)
- [Provenance and comparison scope](SOURCES.md)

Computed with GPT-6.3 Astra (OpenAI). No project acceptance or credit assignment is implied.
