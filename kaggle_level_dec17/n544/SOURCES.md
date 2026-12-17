# Sources and credit for 544

## Earlier score

[Sunstone North Lab](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=383697876) recorded the matching score on 13 December 2026 at 09:19:44 UTC. The [full decimal](audit/leaderboard.json) comes from version 383697876 of inversion’s per-puzzle notebook. It guided the search. The team retains credit for that earlier numerical result. Its coordinates cannot be inferred from the score alone.

## Public parents

- The 542-square input comes from goodpjw2008’s [Union Register v179](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings/versions/179), member `submission.csv`. The register credits samanyu1808, windnict, JoeGun for the margins and its own search and contact refinements.
- The 544-square input comes from jinusun’s [Bank Merge + Hopper v77](https://www.kaggle.com/datasets/jinusun/squares-in-squares-bank-merge-hopper/versions/77), member `submission.csv`. The bank’s source table refers to [jonathan1506’s notebook](https://www.kaggle.com/code/jonathan1506/91-top-3-4-22-08330-fault-dp-fq-stretch). The register also records related work by Malyshev Danil, Daksh Bhalala and prvsiyan for a similar side. The reconstruction uses the bank’s file.

The two dataset listings give [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The files were adapted by orienting and fitting the parent packings, selecting squares with a graph cut, changing the joint, reoptimizing positions and angles, and producing a rational witness. The full datasets remain with their publishers. The [replay script](method/rebuild/replay.py) identifies the input files by SHA-256. The [diagram](comparison.svg) compares the new packing with selected positions of the numerically tightened 544-square parent.

## SquareMath and the public survey

The [SquareMath case](https://squaremath.org/cases/544.html) and [manifest](https://storage.googleapis.com/squaremath-org/squaremath/corpus/n-325-1024/witnesses/v1/manifest.json) identify the [earlier witness](https://storage.googleapis.com/squaremath-org/squaremath/corpus/n-325-1024/witnesses/v1/n-0544.yaml) as a packing by [avazaku](https://www.kaggle.com/code/avazaku/squares-in-squares-contact-residual-search) via Evan Daniel’s catalogue. The original reference is included for verification. A superior public result was already flagged in [issue 1279](https://github.com/jlevy/squares/issues/1279). Only the difference beyond that public result is attributable to the new work here.

The [survey](audit/screen.csv) contains 133 observations over 64 collections and 126 distinct whole-file hashes. The raw field measures the span implied by the public coordinates. The adjusted field takes account of first-contact scaling. These values are numerical estimates. The smallest adjusted value came from [Bank Merge + Hopper v77](https://www.kaggle.com/datasets/jinusun/squares-in-squares-bank-merge-hopper/versions/77). See the [summary](audit/best.csv) and [related comparison](audit/effective.csv).

The project checks use Joshua Levy’s [Squares Project](https://github.com/jlevy/squares/tree/95cef1654a567b5ace2ffef36370c3ec4dba0223). See the [project terms](notices/Squares-Project-LICENSE.txt) and [Evan Daniel’s notice](notices/Evan-Daniel-LICENSE.txt). The checks ran locally. Nothing was posted or submitted.
