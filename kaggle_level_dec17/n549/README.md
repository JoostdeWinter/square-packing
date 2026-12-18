# An exact upper bound for 549 unit squares

![Packing of 549 squares](n549.png)

**s(549) ≤ 23.889507234607017534209**. The rational side is **23889507234607017534209/1000000000000000000000**. This is a numerical tie with Sunstone North Lab’s earlier per-puzzle score. The certificate proves feasibility. Priority and optimality remain open.

![Reference and proposed coordinates](comparison.svg)

## Comparisons

| Source | Side | Reduction in side |
| --- | ---: | ---: |
| [SquareMath verified](https://squaremath.org/cases/549.html) | 23.889564168800445 | 0.000056934193427465791 |
| Same reference after uniform contraction of centers | ≥ 23.8895641687957786361071 | ≥ 0.0000569341887611018981 |
| Best numerical estimate from the public files screened | ≈ 23.889561757693321896 | ≈ 0.000054523086304361791 |
| [Kaggle](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=384130835) · Sunstone North Lab | 23.88950723460708308711901524150483200718218192514751 | 6.5553E-14 |

The last difference is too small to treat as a competitive win. The project’s 12-place upper bound, rounded upward, is **23.889507234608**. The comparison above uses the full recorded decimal.

## Construction and credits

I started with [cosmorin’s database v11](https://www.kaggle.com/datasets/cosmorin/squares-in-squares-database/versions/11). The [Union register](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings/versions/203) credits JoeGun (jonathan1506) and venkateshwar jambula for the public layout. The search moved a square between strips, changed the separating direction at their junction and refitted the ends.

The number of squares tilted more than 15° from the nearest axis changes from **218** in the SquareMath reference to **219** in the new witness. Relabeling, reflecting, rotating the entire box, translating or uniformly scaling just the centers preserves this count. Those operations alone cannot produce the new witness from the old one.

## Verify the geometry

Run `python3 verify.py` from this directory. The offline check uses the standard library only. It checks all four walls and every one of the 150,426 pairs in both packings. It also checks that the two proposed witness encodings describe the same squares and that the improvement survives contraction of the old packing.

- [Compact certificate](witnesses/n-0549.txt) and [rational corners](witnesses/n-0549.yaml)
- [Numerical construction](method/README.md) and [replay instructions](REPLAY.md)
- [Exact check output](receipts/check.txt) and [local SquareMath checker results](receipts/project)
- [Provenance and comparison scope](SOURCES.md)

Computed with GPT-6.3 Astra (OpenAI). No project acceptance or credit assignment is implied.
