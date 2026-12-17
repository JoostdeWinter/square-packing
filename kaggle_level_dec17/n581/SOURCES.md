# Sources and attribution for 581

## Earlier score

[Sunstone North Lab’s score](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=383697876) is dated 7 December 2026 at 15:47:30 UTC. The included [row](audit/leaderboard.json) uses the full decimal reported in version 383697876 of inversion’s per-puzzle notebook. The score informed the search. No coordinates supplied by that team for this count were used. The team retains priority for the earlier matching numerical score.

## Geometric input

The end of the strip is adapted from the public 534-square layout in [Evgen Dvorkin’s Packing Atlas v55](https://www.kaggle.com/datasets/evgendvorkin/squares-in-squares-dataset-v1/versions/55), file `submission_V54.csv`. The [extractor](method/rebuild/extract.py) checks its SHA-256 and reproduces the 19-square fragment. The program refits the positions to a new interior. The public register associates the 534-square case with JoeGun (jonathan1506). The earlier per-puzzle score for 534 belongs to Nevska. These are distinct sources of credit. The precise originator of every coordinate cannot be inferred from a leaderboard.

[Atlas v55 metadata](https://www.kaggle.com/datasets/evgendvorkin/squares-in-squares-dataset-v1/versions/55) lists [Apache 2.0](notices/Apache-2.0.txt). The version’s verification report notes uncertainty about rights to an upstream archive. Third-party materials retain their own terms. The new work consists of the interval search, construction, refit and certification.

## Reference packing

The [SquareMath case](https://squaremath.org/cases/581.html) and [manifest](https://storage.googleapis.com/squaremath-org/squaremath/corpus/n-325-1024/witnesses/v1/manifest.json) supply the [earlier witness](https://storage.googleapis.com/squaremath-org/squaremath/corpus/n-325-1024/witnesses/v1/n-0581.yaml). The [manifest entry](audit/squaremath.json) credits Sergio Fernández Rubio ([GeiserX](https://github.com/GeiserX/squares-in-squares), [Kaggle](https://www.kaggle.com/sergiofernndezrubio)). The comparison uses that witness unchanged, subject to its [notice](notices/GeiserX-NOTICE.txt) and [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The prior reference in Evan Daniel’s catalogue points to prvsiyan. These materials were used for evaluation.

The local project checks use Joshua Levy’s [Squares Project](https://github.com/jlevy/squares/tree/95cef1654a567b5ace2ffef36370c3ec4dba0223) and its contributors’ work. See the [project terms](notices/Squares-Project-LICENSE.txt) and [Evan Daniel’s notice](notices/Evan-Daniel-LICENSE.txt).

## Public coordinate comparison

[The screening table](audit/screen.csv) contains 127 observations from 62 public collections. Some observations are mirrors or repeated files. There are 120 unique whole-file hashes. The raw field measures the span implied by the public coordinates. The adjusted field takes account of first-contact scaling. These numerical estimates help compare inputs and do not serve as exact certificates. The best adjusted side in this sample came from [Packing Atlas v52](https://www.kaggle.com/datasets/evgendvorkin/squares-in-squares-dataset-v1/versions/52). The [summary](audit/best.csv) and [earlier screening snapshot](audit/effective.csv) preserve both checks.

The project verifier results are local. Nothing has been posted or submitted on behalf of the user.
