# Review package for the proposed s(20) = 5 proof

[Issue 1227](https://github.com/jlevy/squares/issues/1227) · [Stage 4 review](https://github.com/jlevy/squares/blob/main/docs/project/reviews/review-2026-12-13-de-winter-1227-s20-optimality.md#held-work) · [Original submission](https://github.com/JoostdeWinter/square-packing/tree/97eaa74bf7f18730136682ca3f39b1ca7aecb27d/s20_proof)

This folder combines the contents of three W1 archives, with the original
files and checksums preserved under v3, 37-cases and 11-cases. It adds a
separate calculation of the grid inequalities, a pilot for one mask pair,
and an optional implementation that reuses common projections. The
top-level comment is a suggested issue reply. The earlier comment in
11-cases is specific to that archive.

## Choose a check

Run commands from this directory. The quick checks require Python 3.10+
with its standard library. Geometric checks also require Linux and GNU
C++17 with OpenMP. All checks run offline.

| Command | What it checks |
|---|---|
| `python3 -IB quick.py` | 99 original file digests, the exact transfer of open rows, four enclosure hashes and the arithmetic for 289 new grid certificates |
| `python3 -IB rows/compare.py` | Optional comparison of the full row digest using the original grid implementation on the same inputs |
| `python3 -IB pilot.py` | The 29 cover checks and 13 listed certificates for mask pair 2097119_3145725, using the original v3 checker |
| `python3 -IB fast/run.py --jobs 8` | Optional. Complete geometry replay with shared calculations, including the comparison of the five exported enclosures with their reference digests |

The pilot corresponds to original rows 5056 through 5068. Of the 13,
eleven were screened in the first stage of the submission, one in the
second, and one later. This checks the listed cases. Independently deriving
those 13 from the marks and comparing the resulting branches would take
additional work.

## Reference implementation

To use the three original checkers, run the commands below. Each one
creates a temporary build. Worker counts are configurable.

```sh
python3 -IB v3/verify.py --jobs 8
python3 -IB 37-cases/verify.py --jobs 8
python3 -IB 11-cases/verify.py --jobs 8
```

The previous runs are recorded in the receipts folders. The three
checkers cover 8,363, 26 and 11 assignments respectively. The 37-case
archive's remaining 11 all appear in the final folder.

## New grid calculation

[Grid-rows.md](rows/Grid-rows.md) specifies how to reconstruct the
inequalities. The quick route uses poses.py and grid_rows.py adapted
from the [A4 supplement](https://github.com/jlevy/squares/issues/1227#issuecomment-7668781684).
It reads only the new Q extrema in rows/data and the four JSON lists
in 11-cases/grid. It uses exact fractions and integers. The optional
comparison separately imports grid.py and localLP.py. The receipts in
[rows/receipt.txt](rows/receipt.txt) include the complete ordered row
digest. The digest includes unused rows.

| Row | Selections | Inequalities |
|---|---:|---:|
| 1608 | 64 | 16,812 |
| 2079 | 96 | 28,718 |
| 3353 | 48 | 12,992 |
| 6420 | 81 | 18,084 |
| Total | 289 | 76,606 |

The original grid proof checked selection 17 twice on row 1608, once
on each side of the split at 27/8. The new lower half ends in an empty
domain. Only the upper half needs the 208 inequalities for this selection.
This accounts for both differences from the original 290 combinations
and 76,814 rows. The two sets of systems use different enclosures.

The quick check is conditional on the supplied extrema. It does not derive
the geometry. Its inputs are bound by SHA-256 to outputs from the 11-case
geometric checker. The full optimized replay recalculates those bounds
from the assigned marks and demands identical hashes.

See [the optimization notes](fast/README.md) for the integer equivalence checks and measured CPU and wall times.

## Review boundary

The point sets, original arguments and C++ source were available during
development. This is author-side work assisted by OpenAI Codex. The
second row calculation avoids importing the submitted grid generator,
but its author knew the original conventions. The code is not a blind
reimplementation. The analytic proofs still require mathematical review.

The 8,400 rows are a list derived from the submitted matching calculation.
This package and the coverage comparison do not establish that the list contains
every compatible bijection. The package gives an alternative route from each
listed assignment to a contradiction. It does not reproduce the original
62 branches or 65 enclosures and does not decide the project's W1 or
registration status.
