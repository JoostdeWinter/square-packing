# Verification cost

All costs below are CPU time. Two workers can reduce waiting time on an idle machine, but they do not halve the CPU charge. Set `--workers 1` for a serial check. The search is never rerun.

## Choosing a table

| Option | What the verifier recomputes | Certificates | CPU seconds |
|---|---|---:|---:|
| `--replay standalone` | An improvement on all 220 counts using full-board geometry | 120 | 2,817.0 |
| `--replay best --whole` | Every strongest endpoint with complete geometry | 219 | 7,635.6 |
| `--replay best` | Every strongest endpoint using earlier coverage when available | 219 | 7,374.4 |
| `--replay economy` | An improvement at all 220 counts with earlier premises | 119 | 2,153.0 |

The standalone figure comes from a separate [timed batch run](logs/standalone.txt) of the complete selection. It includes compilation and the geometric checks. Fourteen processes handled different boards with one worker each, using quick.cpp. Each of the 120 boards passed all 84 angle roots. The offline audit checked the deductions for all 220 counts separately. The normal command uses two workers unless you request another count.

## Continuing after standalone

Run `python3 verify.py --replay remaining --workers 2` after a successful standalone replay of this same release. It selects the 166 proofs in the strongest list that are absent from the standalone list. Of the 120 standalone certificates, 53 are shared with the strongest list. Those shared checks consumed 1,625.3 CPU seconds in the timed batch. Continuing this way saves about 27 CPU minutes compared with replaying all the strongest certificates again.

The [second timed batch](logs/remaining.txt) checked all 166 additional proofs from scratch in 5,912.8 CPU seconds including compilation. The two batches together checked the union of the two selections in 145.5 CPU minutes. Each batch handled different boards in parallel. The estimate for a direct strongest-only check in the table above uses the catalog timings.

The estimated totals add the timings of distinct certificates under the selected engines. The search, compilation, one-time arithmetic audit and some Python setup time are excluded. For some grid runs, only the child checker CPU time was available. Timed retries were retained where applicable. Joining six fields takes exact arithmetic after the earlier local coverage lemmas are accepted. That arithmetic is included in the initial audit and adds zero geometric time to the incremental sum.

The timings use Linux x86-64, an AMD EPYC 9V74 host, GCC 14.2 and C++17 at -O3. The machine was shared with other work. Elapsed times in the logs can be many times the CPU cost. Choice of compiler, processor, load and optional diagnostics can change the times.

For manual scheduling, [review-plan.csv](review-plan.csv) lists each board once in its first required phase. To check only the strongest claims, select rows whose strongest_counts column is nonempty. To check only the standalone set, select phase 1. Each row includes a full-board command. Running many separate commands repeats compilation and the arithmetic audit, so use the batch options when checking an entire table.

## Seventeen improvements in one replay

The single proof G291_17.212 took 44.4724 CPU seconds in its [timed replay](receipts/G291_17.212_whole_quick.txt). Apply the border rule on page 2 to this source. For 171 tiles, for example, 171 + 17² − 13² = 291. Adding a border of width four to a hypothetical packing of side 13.212 would contradict the checked exclusion at 17.212. Deletion covers 172 and 173 as well.

| Counts | Strict lower endpoint | Border width |
|---|---:|---:|
| 171–173 | 13.212 | 4 |
| 198–200 | 14.212 | 3 |
| 227–229 | 15.212 | 2 |
| 258–261 | 16.212 | 1 |
| 291–294 | 17.212 | 0 |

Use `python3 verify.py --replay history --certificate G291_17.212` for this example. Some of these endpoints are superseded in results.csv.

## Where time is saved

1. **Whole cells.** Once a rectangle is certified to lie inside every tile of a region, transfer its rounded mass to the descendants and remove it from the unresolved list.
2. **One active cut.** Most boundary cells can use the positive-part formula on page 4. The other cases integrate directed edges of a small lattice octagon.
3. **Repeated vertices.** Cache the exact square-root bound at a shared centre. Each cache hit checks the rectangle, direction and centre coordinates.
4. **Depth hints.** The receipts can save failed coarse attempts. Each selected proof starts from the full set of angle roots even when a hint is present.
5. **Shared deductions.** Compute the strongest result implied by each proof for each count. Select a set of proofs that covers all targets under the required comparison. Solve a binary covering problem with measured CPU costs. A small tie-breaking charge was assigned to the six joins. The verifier checks coverage of the selected set directly. Minimality of the chosen costs is unnecessary, and no claim of global minimality is made.

## One controlled comparison

The witness **G130_11.615** has a 69 by 69 mesh. Each of the following checks covered the entire board over all 84 starting angle bins. The speed ratio is specific to this example.

| Method | CPU seconds | Record |
|---|---:|---|
| Original coverage.cpp | 51.678 | [Reference](logs/reference130.txt) |
| Single-cut shortcut and convex hull | 25.2855 | [Hull replay](receipts/G130_11.615_whole_previous.txt) |
| Single-cut shortcut and lattice octagon | 9.4522 | [Octagon replay](receipts/G130_11.615_whole_quick.txt) |

To time one choice, use one of these commands. The per-command report may include compilation and setup.

```sh
python3 verify.py --replay history --certificate G130_11.615 --workers 1 --reference
python3 verify.py --replay history --certificate G130_11.615 --workers 1 --hull
python3 verify.py --replay history --certificate G130_11.615 --workers 1 --quick
```

## Interpreting the records

The `replay_cpu_s` column describes the incremental choice. The `whole_cpu_s` column describes a complete board check when one is recorded. Blank whole-board costs for some historical proofs mean that no separate full cost was used. The history includes earlier versions that are unnecessary for the strongest or standalone tables. A complete replay of every superseded proof is not part of the recommended review.

The `quick` engine is quick.cpp. The `hull` engine is hull.cpp. Earlier raw logs use the label `engine quick` for the hull prototype, and `p4` and `stripfast` for its whole-board and strip builds. `engine lattice` and the receipts naming the SHA-256 of quick.cpp identify the octagon routine. The catalog is the authoritative link between a proof, the selected build and the measured receipt. The smallest leaf value in a geometric log is in units of 2⁻⁴⁸. It bounds the captured mass.

## Checking the three largest gains

For 126, 149 and 173 squares the [original C++ coverage implementation](upstream/coverage.cpp) also passed all 84 angle roots of each strongest witness. The [record of this test](logs/leading-reference.txt) comes from a clean extraction. These checks use the same mathematical reduction and Python input generator, so they provide a consistency check within this project. They are not independent review by the survey.

```sh
python3 verify.py --replay best --whole --case 126 149 173 --reference --workers 4
```
