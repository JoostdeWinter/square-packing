# An exact upper bound for 907 unit squares

![Packing of 907 squares](n907.png)

**s(907) ≤ 30.598801627957971300352**. The rational side is **7470410553700676587/244140625000000000**. This is a numerical tie with mambo’s earlier per-puzzle score. The certificate proves feasibility. Priority and optimality remain open.

![Reference and proposed coordinates](comparison.svg)

## Comparisons

| Source | Side | Reduction in side |
| --- | ---: | ---: |
| [SquareMath verified](https://squaremath.org/cases/907.html) | 30.6024799071827903 | 0.003678279224818999648 |
| Same reference after uniform contraction of centers | ≥ 30.6024799065312857005929 | ≥ 0.0036782785733144002409 |
| Best numerical estimate from the public files screened | ≈ 30.602479906531220882 | ≈ 0.003678278573249581648 |
| [Kaggle](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=384130835) · mambo | 30.59880162795838400000000000000000000000000000000000 | 4.1270E-13 |

The last difference is too small to treat as a competitive win. The project’s 12-place upper bound, rounded upward, is **30.598801627958**. The comparison above uses the full recorded decimal.

## Construction and credits

Inserting a seven-step section into the earlier 735 construction produces a staircase with signed lengths 7, 7, 3, 3, 4, −7, −3, −7, −7. The two ends use a 19-square pattern from the 534 packing in [Evgen Dvorkin’s Packing Atlas v55](https://www.kaggle.com/datasets/evgendvorkin/squares-in-squares-dataset-v1/versions/55). The public register associates that packing with JoeGun (jonathan1506). The search used the target score and the 534 fragment to generate this arrangement.

The number of squares tilted more than 15° from the nearest axis changes from **125** in the SquareMath reference to **126** in the new witness. Relabeling, reflecting, rotating the entire box, translating or uniformly scaling just the centers preserves this count. Those operations alone cannot produce the new witness from the old one.

## Verify the geometry

Run `python3 verify.py` from this directory. The offline check uses the standard library only. It checks all four walls and every one of the 410,871 pairs in both packings. It also checks that the two proposed witness encodings describe the same squares and that the improvement survives contraction of the old packing.

- [Compact certificate](witnesses/n-0907.txt) and [rational corners](witnesses/n-0907.yaml)
- [Numerical construction](method/README.md) and [replay instructions](REPLAY.md)
- [Exact check output](receipts/check.txt) and [local SquareMath checker results](receipts/project)
- [Provenance and comparison scope](SOURCES.md)

Computed with GPT-6.3 Astra (OpenAI). No project acceptance or credit assignment is implied.
