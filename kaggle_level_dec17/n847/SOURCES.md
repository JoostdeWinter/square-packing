# Sources for 847

## Starting geometry

The 29 × 27 core contains 789 squares. Two rows of 29 upright squares complete the packing. The signed steps are 7, 3, 7, 7, 3, 4, −3, −3, −7. The two ends use a 19-square pattern from the 534 packing in [Evgen Dvorkin’s Packing Atlas v55](https://www.kaggle.com/datasets/evgendvorkin/squares-in-squares-dataset-v1/versions/55). The public register associates that packing with JoeGun (jonathan1506). The search used the target score and the 534 fragment to generate this arrangement.

[534 source fragment](method/end534.tsv) from Evgen Dvorkin’s Packing Atlas, version 55, file `submission_V54.csv`. The [extraction script](method/extract.py) checks the source hash. Atlas lists [Apache 2.0](notices/Apache-2.0.txt) and notes uncertainty about rights to a prior archive. The source credit applies to the starting pattern.

The [public register extract](audit/register.json) records attribution in the [Union v203 dataset](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings/versions/203). A collection credit is evidence of provenance. It does not identify who first made every coordinate.

## Benchmarks checked on 17 December 2026

[SquareMath](https://squaremath.org/cases/847.html) lists Sergio Fernández Rubio (GeiserX). The [reference file](references/n-0847.yaml) matches the [manifest entry](audit/squaremath.json) from the [witness collection](https://storage.googleapis.com/squaremath-org/squaremath/corpus/n-325-1024/witnesses/v1/manifest.json). Its provenance is [GeiserX/squares-in-squares (data/submission-best.csv.gz, Kaggle ref 58514241)](https://github.com/GeiserX/squares-in-squares/tree/71e8a1c9). The reference appears here for comparison. Project, catalogue and third-party notices are in [notices](notices/).

The [leaderboard record](audit/leaderboard.json) comes from [Kaggle revision 384130835](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=384130835). Max Gridnev held this score on 2026-12-14 09:12:38 UTC. The archived score is a comparison target. The construction does not use a private submission. [Older scores](audit/score-history.csv) are a post-patch extract from [Nevska’s history v11](https://www.kaggle.com/datasets/nevska/squares-in-squares-per-puzzle-records-history/versions/11), which ends earlier. These earlier teams may have achieved essentially the same side. Equality to displayed precision cannot establish geometric identity.

The [CSV screen](audit/screen.csv) has 60 entries for this count. Its raw and adjusted spans are numerical estimates. The adjustment scales center differences with fixed rotations and unit side until the closest pair touches, then measures both spans. The calculation uses finite precision. Some layouts are repeated across collections. With NumPy and SciPy installed, run `python3 audit/measure.py path/to/source.zip` to remeasure matching archived data. [Supplementary comparison](audit/supplement.csv) covers selected newer or differently encoded copies. The survey is limited to the public files examined. Additional public or private coordinates may exist.

Exact comparisons in the integer verifier use only the two supplied packings. Neither the public file screen nor the stored Kaggle score is required to prove the new upper bound.
