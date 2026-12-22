# Second check

Claude Opus 5.6 (Anthropic) wrote these programs and ran them on 22 December 2026. All checks passed.

## The group-width result

The proof of s(30) = 6 uses this result. In a strict packing of thirty unit squares in the open board of side six, sort the centers by x and by y and split each list into six groups of five. At least one of the twelve groups is wider than sqrt(2) - 1.

The programs below check that result. They were written separately from the text of its proof in [rays](../proof/rays), [slope](../proof/slope) and [rank](../proof/rank). They share the rules in that text. They use none of its code.

    python3 check.py --jobs 4      # Linux, g++ with C++17
    python3 inequalities.py        # needs numpy

| File | What it does |
| --- | --- |
| `check.py` | Enumerates all 720 vacancy patterns without using symmetry, then runs the programs below. |
| `small_tilt.cc` | Excludes every remaining case when all slopes are at most 1/9. |
| `groups.cc`, `groups.h` | Excludes every remaining case at arbitrary angles, using the first program for slopes up to 1/9. |
| `pairs.cc` | Random separated pairs of tiles. The pair rule must keep the true position. |
| `rows.cc` | Random rows of one to five disjoint tiles at a wall. Tries to break the displacement and record claims. |
| `inequalities.py` | Evaluates the inequalities and identities of the proof on fine grids and random values. |

The exclusions use double precision with every computed bound loosened by 1e-10. The random and grid tests can find errors. They do not prove the rules.

A run of `check.py` takes about 4 minutes on two cores and ends in `SECOND CHECK PASS`.

## The search programs

    python3 search_test/run.py --jobs 2

This makes random strict packings of 22 to 29 unit squares in the open board of side six, confirms them in integer arithmetic, and follows the branches of the search that contain each packing. No rule may remove the true center of a tile. The test covers the eleven combinations of angle intervals and rules used in the proof. The group-width rule is switched off because it needs thirty squares. A run takes about 4 minutes on two cores and ends in `SEARCH TEST PASS`.

This test has limits. Of five errors placed in the programs on purpose, it found four. The fifth changed a bound by 0.2% and went unnoticed.
