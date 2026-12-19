# Verification measurements

Eight workers replayed the 57 direct certificates and checked the three deletion implications in **410.38 elapsed seconds**, or **2,874.20 CPU-seconds** summed over the parent and child processes. This includes checking the files, preparing the inputs and compiling the verifier. The direct claims all have positive margins. A separate single-worker run for 731 produced the same 84 root records and debit lines byte for byte.

| Scope | Original CPU-hours, estimated | Fast CPU-hours, measured | Fast elapsed time | Workers |
| --- | ---: | ---: | ---: | ---: |
| 731 alone | 0.259 | 0.07164 | 4 min 51 s | 1 |
| 731 alone | 0.259 | 0.07023 | 45.21 s | 8 |
| All 60 improvements | 1.36 | 0.79839 | 6 min 50 s | 8 |
| 32 previous area proofs | 0.53 | 0.42713 | 3 min 39 s | 8 |
| Seven supporting line proofs | 0.20 | 0.08691 | 0 min 47 s | 8 |
| Combined bundled checks | 2.09 | 1.31243 | 11 min 17 s | 8 |

Both 731 measurements are separate checks of a result already included in the 60 improvements. The total is the sum of the three disjoint runs, excluding both separate 731 tests. Each run has its own startup. The combined interval arithmetic also passed in a separate audit. The 180 older results and three equalities cited as external premises are outside this timing.

The 60 improvements used about **41% less CPU time** than the estimate for the original package. The original scheduling model gives about 22.3 minutes on eight workers for its geometric phase alone. The fast run took about one third of that elapsed time. The larger gain in elapsed time comes from sharing large boards across workers. They no longer hold up the end of the run on separate cores.

## What was measured

The machine exposed nine logical processors on an AMD EPYC 9V74 running 64-bit Debian 13. The checker used GCC 14.2, C++17 with assertions enabled and Python 3.12.16. Standard fast runs used `-O3 -march=native`. CPU time is user plus system time summed using the Python process clock and resource usage of completed children. Elapsed time comes from a monotonic clock. CPU frequency, scheduling and other activity affect timings. There were occasional concurrent development tests and the single-worker measurement overlapped the eight-worker verification.

The 57-board measurement used the original rational input preparation and the final fast C++ verifier. The packaged driver includes a subsequent integer preparation improvement. On the full 89 boards the C++ input streams and rational masses matched exactly. The complete arithmetic audit went from 20.61 to 2.68 CPU-seconds. The 57-board measurement above retains the full original preparation cost. There is no subtraction for the later improvement. Progress reporting and sharing the original Python validation functions were also added. Both separate replays of 731 and the 32 earlier boards used the revised driver. The eight-worker run for 731 used a clean extraction of the archive and matched every record of the one-worker run.

## The original baseline

The original time is an estimate from **554 timed angular roots** involving 517 distinct board and root pairs. The sample covers all 89 area boards. All sampled visit counts matched the original receipts. The original area verifier used its default `-O3` build and an extra call to the process clock at either end of each timed root. The full original suite was not rerun for timing.

For each board, consecutive roots were grouped into three blocks with roughly equal total recorded visits, or eight blocks for 628 and 731. Within each block two roots were drawn with replacement in proportion to visit count with Python seed 8781. For each draw the CPU time per visit was multiplied by the number of visits in the entire block. The mean of the two estimates gives the block contribution. Summing them gives 4,877.03 seconds for the 57 new boards and 1,906.97 seconds for the previous 32. The two replicate estimates for the 57 new boards were 1.351 and 1.358 CPU-hours before startup. The original elapsed estimate assigns boards in ascending order to the first free worker with eight workers, as in the original scheduler. Per-board original times in the table cover geometry only.

The aggregate original estimates also use the observed Python audit and compilation costs. The original line estimate uses the 718.83 CPU-seconds recorded in the existing line receipts. Those line measurements are historical and hardware dependent. The line implementation was retained. No speedup is claimed for its mathematics.

## What changed in the search

| Scope | Original regions visited | Fast regions visited |
| --- | ---: | ---: |
| 628 | 120,563,480 | 24,671,988 |
| 731 | 199,287,978 | 49,754,451 |
| 57 direct boards | 932,188,947 | 551,404,036 |
| 32 earlier boards | 396,621,579 | 326,569,769 |

A visit is a recursive geometric test. A single visit can cover multiple translations. Visit counts measure work in the traversal. Their ratios need not match runtime ratios. On some boards the new test can cost more. The lowest remaining margin for the 57 direct boards was approximately 0.00137261678 at 362. The charged amounts may differ from the original because the subdivisions differ. Each driver applies the same strict aggregate inequality to its own calculation.

## Reproduce the checks

1. Run `python3 -B benchmark/summarize.py` to recompute the original geometry estimates from [the timed sample](benchmark/original.csv) and audit the new receipts in `benchmark/fast`. These files contain the 84 root records and any debit lines per board. The original records remain in `logs`.
2. Run `python3 -B fast.py --new --jobs 8` or `python3 -B fast.py --jobs 8` for fresh geometry. Use `verify.py` with the same selection for an original traversal. The latter has a different default compiler target. For a common target add `--portable` to the fast command or `--native` to the reference command.
3. See the transcripts from [the direct proofs](benchmark/fresh.txt), [731 on one worker](benchmark/single731.txt), [731 on eight workers](benchmark/parallel731.txt), [the earlier proofs](benchmark/previous.txt), [the line proofs](benchmark/supporting.txt) and [the regression tests](benchmark/selftest.txt). The repeated timing line in the direct transcript reports the same cumulative run twice.
4. On Linux with GCC, `python3 -B selftest.py --sanitize` runs the rational clipping tests with undefined-behavior checks in the C++ harness. A separate [smoke test](benchmark/sanity.txt) exercised four actual roots, including 628 and 731, under the same checks. Reproduce it with `python3 -B tests/smoke.py`. That test also rejects a one-cell input with zero mass credit. The smoke test compares exact traversal records, which can depend on compiler choices even when both geometric replays pass.

