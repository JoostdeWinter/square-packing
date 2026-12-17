# Sources for 549

## Starting geometry

I started with [cosmorin’s database v11](https://www.kaggle.com/datasets/cosmorin/squares-in-squares-database/versions/11). The [Union register](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings/versions/203) credits JoeGun (jonathan1506) and venkateshwar jambula for the public layout. The search moved a square between strips, changed the separating direction at their junction and refitted the ends.

The [549 source rows](method/donor.csv) are from cosmorin’s Squares in Squares Database v11, `chimera_submission.csv`, listed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Source hashes](method/donor.json) identify the public file. The [method](method/README.md) describes changes to the layout.

The [public register extract](audit/register.json) records attribution in the [Union v203 dataset](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings/versions/203). A collection credit is evidence of provenance. It does not identify who first made every coordinate.

## Benchmarks checked on 17 December 2026

[SquareMath](https://squaremath.org/cases/549.html) lists prvsiyan. The [reference file](references/n-0549.yaml) matches the [manifest entry](audit/squaremath.json) from the [witness collection](https://storage.googleapis.com/squaremath-org/squaremath/corpus/n-325-1024/witnesses/v1/manifest.json). Its provenance is [Kaggle competition notebook](https://www.kaggle.com/code/prvsiyan/a-square-deal-research-to-verified-packings). The reference appears here for comparison. Project, catalogue and third-party notices are in [notices](notices/).

The [leaderboard record](audit/leaderboard.json) comes from [Kaggle revision 384130835](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=384130835). Sunstone North Lab held this score on 2026-12-08 23:50:40 UTC. The archived score is a comparison target. The construction does not use a private submission. [Older scores](audit/score-history.csv) are a post-patch extract from [Nevska’s history v11](https://www.kaggle.com/datasets/nevska/squares-in-squares-per-puzzle-records-history/versions/11), which ends earlier. These earlier teams may have achieved essentially the same side. Equality to displayed precision cannot establish geometric identity.

The [CSV screen](audit/screen.csv) has 60 entries for this count. Its raw and adjusted spans are numerical estimates. The adjustment scales center differences with fixed rotations and unit side until the closest pair touches, then measures both spans. The calculation uses finite precision. Some layouts are repeated across collections. With NumPy and SciPy installed, run `python3 audit/measure.py path/to/source.zip` to remeasure matching archived data. [Supplementary comparison](audit/supplement.csv) covers selected newer or differently encoded copies. The survey is limited to the public files examined. Additional public or private coordinates may exist.

Exact comparisons in the integer verifier use only the two supplied packings. Neither the public file screen nor the stored Kaggle score is required to prove the new upper bound.
