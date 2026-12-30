# Five and a half square units of unused area

Read [PROOF.md](PROOF.md) for the theorem and its proof. For every integer $7\le k\le31$ the grid attains the exact capacity $P(L)=k^2$ throughout $k\le L\le\sqrt{k^2+13/2}$. The stronger unused-area theorem applies to all 950 nonsquare counts from 49 through 1,023. It uses the prerequisites identified in the proof.

## What to check first

Extract to a short path. All commands are offline, using Python 3.10 or later. Geometry needs a 64-bit C++17 compiler with signed 128-bit integers such as GCC. For Windows use 64-bit MinGW-w64 g++ on PATH. Use `py -3` in place of `python` if necessary. The double-click launcher tests the inputs and replays the additional 21 tables. The computations were run on Linux.

| Goal | Command |
|---|---|
| Hashes, integer or rational arithmetic, dependencies and comparisons | `python -IB check.py` |
| Rejection tests and positive controls | `python -IB tests.py` |
| New side-7.45 proof only | `python -IB check50.py --threads 4 --trap` |
| Extra certificates since #1501 | `python -IB check.py --mode update --threads 4 --trap` |
| Twelve capacity rows using 12 direct area tables | `python -IB capacity.py --threads 4 --trap` |
| Family tables including those reused from #1501 | `python -IB check.py --mode family --threads 4 --trap` |
| The 15 periodic extensions for 1,001 through 1,015 only | `python -IB check.py --mode above1000 --threads 4 --trap` |
| Also replay the earlier periodic witnesses and the #1344 input for 731 | `python -IB check.py --mode everything --threads 4 --trap` |

The first two commands skip the continuous geometry. Full runs can take hours. The switches `--plain` and `--portable` select the ungrouped area checker and omit machine-specific compiler flags, respectively. The `--trap` option enables GCC traps on signed overflow and shifts. A completed check of one part does not establish a result that needs additional parts. Previously saved logs never supply a pass.

The separate `capacity.py` path checks 3,528 starting regions for $k=7$ and $21\le k\le31$. It uses no earlier numerical premises. The rest of the exact interval theorem uses #1325 and #1344 for $8\le k\le20$. The `--mode everything` command checks the supplied certificates, not every theorem cited as background. For a fresh geometry check of the earlier 731 result only use `python -IB prior731/check731.py --threads 4 --trap`. The subset under `prior731` is for this command only. Its SHA256SUMS file is the original full-release manifest.

## Evidence and comparisons

* [update-files.csv](update-files.csv) identifies the 21 additional certificates relative to #1501. [update-counts.csv](update-counts.csv) gives the 24 new deductions needed for the stronger threshold.
* [family.csv](family.csv) gives the complete ledger. Select the rows with $49\le n\le1000$ for the requested 927 nonsquares. The extra rows complete the grid of side 31 and retain comparisons at $k=6$.
* [prices.csv](prices.csv) gives exact masses and [family-files.csv](family-files.csv) identifies the tables for the family replay.
* [improvements.csv](improvements.csv) compares endpoints with the frozen published and submitted results through #1501. Some gains are incidental to the family proof. The internal search drafts have been excluded.
* [pending.csv](pending.csv) accounts for all 457 original entries of #1434. The 17 surviving values from the earlier comparison were already superseded by #1501. No new credit is claimed for them.
* [logs](logs) contains the matching geometry transcripts. The n=50 board has both grouped and ungrouped replays. The #1461 curvature calculation is replaced by [directed integer arithmetic](engine/periodic/INTEGER.md). The side-7.45 board adds two levels of angular refinement at the near-horizontal root. See [the proof](PROOF.md) for the arithmetic ranges.

## Coverage of the completed replays

These counts come from the supplied integer checks. Each proof table is counted once. The second test of the 50-tile board is excluded from the totals.

| Data set | Tables | Starting regions | Subdivision boxes visited |
|---|---:|---:|---:|
| Area grids for this family | 22 | 6,888 | 565,107,400 |
| Additional periodic covers | 10 | 3,936,417 | 57,499,004 |
| Earlier periodic profiles | 62 | 23,787,216 | 266,634,914 |

All 62 older profiles were replayed with the revised integer curvature check. The ledger uses 60 of them. The 16 tapered interpolation deductions use six of those 60. The command with `--mode everything` selects the 60 that enter the proof. [Historical logs](logs/earlier-profiles) also include the two unused profiles. An additional [replay for 731](logs/earlier-731.log) using the separate #1344 checker covered 84 angle intervals and 16,479,778 leaves.

The area logs for the other boards precede the larger direction-denominator guard used at side 7.45. They ran with the narrower guard and the same acceptance tests. The geometry at the other sides never needed the extended range.

## Checks by a second AI model

Claude Opus 5.6 (Anthropic) repeated the geometry of the 21 additional tables on 30 December 2026 on two cores with the integer traps. All 21 passed in 16 minutes, with the same counts as in [logs](logs). The output is in [repeat.log](logs/repeat.log). Claude also rebuilt the deductions for all nonsquares from 50 to 1,023 with separate code and found no gap. A separately written program searched the 21 tables for unit squares with mass below 1. It tested about 10 million squares and found none. The lowest mass was 1 + 2.4 · 10⁻⁵, in the periodic table at side 21.1763. This search uses ordinary floating-point numbers. It supports the program and is not part of the proof. The earlier theorems that the proof cites were not repeated.

## Provenance

The original geometry engines and lower-bound tables come from [Joost de Winter's repository at 591f56d](https://github.com/JoostdeWinter/square-packing/tree/591f56ddbdb416f62257b5b25cbd105a5f668aa9). See [#1290](https://github.com/jlevy/squares/issues/1290) and [#1461](https://github.com/jlevy/squares/issues/1461). The [earlier area note](https://github.com/JoostdeWinter/square-packing/blob/591f56ddbdb416f62257b5b25cbd105a5f668aa9/lower_bounds_dec16/ref/SquarePacking.pdf) gives geometric background. The historical collection is the 62 periodic profiles distributed with [Karakuş's calculator](https://github.com/Hakkush-07/square-packing/tree/67b915fc4a47e7d2af7c763e2f30c10cb22c62d8/verification/external/interpolation). 60 enter the present deductions. Earlier authors and licenses are preserved.

The individual comparison uses the [project intake](https://github.com/jlevy/squares/tree/dcbc2b22dbf85e4b328dc9200e44265d773f4a4b/packing/resources/web/karakus-1494-1446-intake-2026-12-29), the reported endpoints in the input CSVs, [#1434](https://github.com/jlevy/squares/issues/1434), [#1494](https://github.com/jlevy/squares/issues/1494) and later fixed-deficit submissions through [#1498](https://github.com/jlevy/squares/issues/1498). The website's [Finite Frontier](https://squaremath.org/frontier.html) explicitly flags omissions for larger n. The 29 December 2026 snapshot in `baseline/frontier.csv` is included for orientation. Displayed values above 324 can be truncated. The comparison uses the stronger numerical submissions and formulas. Formula square roots are enclosed from above to 30 places. No claim is made to have audited every prior proof or unpublished result.

The [#1501 baseline](https://github.com/JoostdeWinter/square-packing/tree/c94cd7679ba1e71d93152e3f64fc8ed097516d4b/five_units_dec29) uses its 22 submitted endpoints, the family bound and the original witness hashes. The extra proof for 731 comes from [#1344 at 2b8a0ac](https://github.com/JoostdeWinter/square-packing/tree/2b8a0ac8d28a4c70e0114b2bccb360b3d5e08ad4/lower_bounds_dec19_area). The two unmodified Python modules under `taper` are Hakan Karakuş’s [interpolation code](https://github.com/Hakkush-07/square-packing/tree/67b915fc4a47e7d2af7c763e2f30c10cb22c62d8/verification/external/interpolation). The local wrapper supplies the raw profiles and the selected trials. Use the commands above instead of invoking these modules as standalone programs.

Joost de Winter, Hakan Karakuş and the Squares Project contributors retain credit for the prior results. Project data are included under CC BY 4.0 with the original notices in `baseline` and `engine`. The new work was carried out by GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter.
