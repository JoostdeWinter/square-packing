# SquareMath | Faster checks for 40 lower bounds

Version 2 · 19 December 2026

**Results.** For every integer k from 19 to 33, s(k² − 7) = k. These are 15 exact values, from s(354) = 19 to s(1082) = 33. The package also raises the lower bound for 25 further counts between 30 and 833. **Lower-bounds.csv** lists all 40 results. Everything needed to check them is included.

## Start here

Extract the outer ZIP once. Leave the three inner ZIPs closed. On Windows with Python on PATH, double-click **Audit.cmd**. On any platform with Python 3.11 or later run the following command in this folder.

    python -B check40.py

The audit verifies the hashes, recomputes exact budgets, compares the 40 endpoints and checks the stored records. It needs no compiler. **AUDIT ONLY** means the program did not rerun geometry. To compare the new arithmetic with the original routines as well, use `python -B check40.py --compare`.

## Measured changes

| Test on the same Linux machine | Previous CPU seconds | Version 2 CPU seconds | Reduction |
| --- | ---: | ---: | ---: |
| Main checkers, 12 matched parts on 6 boards | 20.93 | 15.15 | 28% |
| Second equality checker, 6 matched parts on 3 boards | 61.46 | 26.35 | 57% |
| Audit of all 40, median of three runs | 2.10 | 0.83 | 60% |

The two geometry rows sum process CPU times on the specified samples, excluding compilation. Both versions used GCC 14.2 on an AMD EPYC 9V74 with AVX-512. These are sample measurements. They do not predict the elapsed time for every board or computer. The audit timing includes Python startup and precedes the final addition of the version 2 log checks.

**Full version 2 tests passed** for the main checker at 137, 189 and 354 and for the second checker at 354. Both the 8-part and 17-part second runs produced 259,200 starting regions, 12,687,534 visits and maximum depth 37. A separate sample passed for all 36 line and grid cases and all 15 secondary equality cases. Full geometric runs for the other boards remain the ones from the earlier archives.

## Segment order

Each row of weights is split into segments, and a checker visits them in sorted order. The grid checkers in **checkers/line.cpp** and **checkers/repeat.cpp** now sort the segments by left end and then by right end, as **checkers/replay.cpp** already did. No two segments of a row share both ends, so the order is fully determined and is the same with every C++ standard library. Before this change, the order of segments with equal left ends was left to the library.

The order only affects how the search subdivides, so some visit counts changed slightly. All 40 results, thresholds, costs, margins, starting counts and maximum depths are unchanged. **expected.json** keeps the archived counts under `cover` and gives the counts of the current grid checkers under `ordered`. **evidence/ordered-36.txt** holds the 288 raw PASS lines from the full rerun of the 36 grid counts with the new order. The programs inside the three ZIPs are unchanged and keep the earlier sort, so a run with --original is compared with `cover` and can differ in visit counts on another standard library.

The original 40-row evidence is in **SquareMath-40-log.txt**. The complete results table is **Lower-bounds.csv**. It contains 15 equalities, 23 non-strict lower bounds and 2 strict lower bounds. The table uses the historical comparison dates from the archive.

## Optional geometric replays

Use a 64-bit C++17 compiler with signed 128-bit integer support, such as x86-64 g++. Linux with GCC 14.2 was used for the fresh run. The commands below are alternatives. Choose the scope needed. On systems where Python is named python3, substitute that name.

| Goal | Command |
| --- | --- |
| Check all 40 strongest certificates once from scratch | `python -B check40.py --run all --jobs 8 --fresh` |
| Replay the 21 repeating and shortened boards | `python -B check40.py --run remaining --jobs 8` |
| Run the primary checks of the 15 equalities | `python -B check40.py --run exact --jobs 8` |
| Run only 30, 38, 43 and 58 | `python -B check40.py --run four --jobs 8` |
| Run all 17 available second checks on the selected certificates | `python -B check40.py --run second --jobs 8` |
| Check particular counts with the archived source | `python -B check40.py --n 137 189 354 --original --jobs 8` |
| Run only the 15 second equality checks | `python -B check40.py --run exact --cross --jobs 8` |
| Run only the second check of 58 | `python -B check40.py --n 58 --cross --jobs 8` |
| Try a small part of each main checker | `python -B check40.py --smoke --portable` |

A smoke test covers only one part in 64 for 30, 137 and 354. With --cross, it covers 30 and 354. A second check of an equality uses the other geometry implementation derived from Turbo on the same weights. Replaying a different set of weights from the integer archive is a separate task.

**Resuming a run.** Repeat the command without --fresh. The program validates each saved part again, skips compilation for fully cached counts and rebuilds the checker if any part is missing. In the 137 test, deleting just one saved part led to seven reused parts and one new run. The cache stores output and build identifiers, with no executable files. Use only a trusted local cache. A new copy of this ZIP contains no cache. Use --fresh to force a new computation.

**Workers and partitions.** The worker count can change between runs. Keep the same partition count to resume. Primary runs default to eight parts, and second checks to 17. This prime does not divide any of the 15 secondary grid widths, which helps distribute the work across columns. Add --parts 8 to use the previous split for a second check. Area programs always check all 84 angles together. The driver starts counts with many recorded visits first to reduce idle time near the end. See work for each run's progress.txt and raw output.

**Windows.** The previous Windows failure remains unexplained. No Windows machine was available for validation. A successful Linux run cannot identify the cause. The Windows build path targets 64-bit MinGW-w64 g++, requests a larger stack and static linking, and reports the child process exit code in hexadecimal. The --portable option disables host tuning and, on Windows, automatic vectorization. If compilation fails, the diagnostic includes the command and compiler message. Failed or incomplete parts cannot yield COMPLETE.

## Where the records are

- **evidence/v2/** contains the new full logs, sample output, performance comparisons and restart tests. See **checkers/NOTES.md** for the arithmetic and test design. The previous checker sources in evidence/v2 are for comparison only.
- **evidence/ordered-36.txt** holds 288 raw PASS lines of the current grid checkers. The records in evidence/v2 and evidence/remaining-21.txt were made before the segment order was fixed and agree with the archived counts.
- **evidence/remaining-21.txt** holds 168 raw PASS lines from version 1. **evidence/run-21.log** is the version 1 run timeline. The CPU column there is cumulative for completed parts across overlapping jobs.
- **evidence/Integers-30-58.txt** and **evidence/FiveBounds-replay.txt** come from the earlier discovery ZIP. Only 38 and 43 use the latter as their strongest bound.
- Within **Turbo-packing-extended.zip**, the first 14 equalities are in seven/proofs/logs. Side 33 is in repair33/direct/logs. Each equality has a first and a second log.
- **expected.json** records starting counts, visits and maximum depths in that order. For the 36 grid counts, `cover` holds the archived counts and `ordered` the counts of the current checkers. The area entries record only the number of angular regions. **SHA256SUMS** covers the distributed files except the manifest itself.

The three original ZIPs are unchanged. Their proofs, attribution, source files, alternative certificates and weaker results remain available. GPT-6.3 Astra did the work.
