# Verification and CPU costs

**On Windows, start with [Verify-Windows.cmd](Verify-Windows.cmd) and the [Windows instructions](WINDOWS.md).** Use `python` for the commands below if `python3` opens the Microsoft Store. The Windows menu checks the file manifest without needing sha256sum. The launcher uses the compiler's runtime directory first, avoids Unix-only timing imports and uses fatal sanitizer traps for the mesh-16 wall checker. The preflight tests the wall code before any long job requiring it.

Use a 64-bit system with Python 3.10 or later, a C++17 compiler supporting `__int128`, and an executable temporary directory. The measurements used Linux with Python 3.12.16 and GCC 14.2.0. Keep assertions enabled. Do not use Python `-O`, `PYTHONOPTIMIZE`, C++ `-DNDEBUG` or fast-math flags.

## Complete runs on this version

| Independent replay | Proof jobs | CPU seconds | CPU hours | Workers | Elapsed seconds |
|---|---:|---:|---:|---:|---:|
| [Strongest results](timings/accelerated.log) | 310 | 3,502.48 | 0.9729 | 8 | 592.40 |
| [Standalone Step 4](timings/accelerated-standalone.log) | 174 | 1,126.61 | 0.3129 | 3 | 547.69 |

Both verified all 817 rows independently, including 21 exact improvements. The strongest run used **22.3% less CPU time** than the [first accelerated run](timings/first-accelerated.log) and **55.7% less** than the [original](timings/best.log). Step 4 saved 19.9% from the [first accelerated Step 4](timings/first-accelerated-standalone.log). The two new runs overlapped on a shared Linux host. The original, first accelerated and new strongest runs used 20, 6 and 8 workers respectively. CPU time adds user and system time across processes. Elapsed time includes any waits and parallelism. Changes in hardware load and scheduling also affect these measurements.

Run one command in the extracted folder. These commands start fresh and do not read progress files.

```sh
python3 -B verify.py --replay best --fast --jobs 8
python3 -B verify.py --replay standalone --fast --jobs 3
```

A successful run ends with `PASS 310 shared certificates` for the strongest table or `PASS 174 shared certificates` for Step 4 and exit status zero. You can reduce the worker count. To reproduce the historical strongest subdivision counters, run `python3 -B verify.py --replay best --whole --match --jobs 4` separately. The new traversal cannot be combined with `--match`.

### Where the time went

| Proof family | Jobs | Original CPU s | First accelerated CPU s | Current CPU s |
|---|---:|---:|---:|---:|
| Micro grids and large windows | 81 | 3,462.08 | 1,344.50 | 857.27 |
| Grids | 35 | 1,119.66 | 389.42 | 269.48 |
| Midrange grids | 69 | 1,063.53 | 749.60 | 533.90 |
| Small boards | 40 | 586.69 | 544.68 | 531.01 |
| Periodic fields | 68 | 1,371.14 | 1,091.46 | 1,092.72 |
| Other methods and prerequisites | 17 | 292.28 | 381.82 | 214.69 |

These subtotals use rounded [per-job measurements](timings/accelerated.csv) and exclude shared setup. The original and previous measurements are in [best.csv](timings/best.csv) and [first-accelerated.csv](timings/first-accelerated.csv) under timings. The main changes are [sharing translated cells](accelerated/TRANSLATIONS.md) even at the upper edges and [factoring out a uniform corner density](accelerated/MESH.md). Each position still gets an independent mass test. The mesh proof rechecks both walls and the G70 supplement. The strict job includes endpoint arithmetic and therefore takes longer than its isolated geometry test.

A [paired test](audit-logs/paired-roots.log) of 27 identical roots took 18.629 CPU seconds with the original checker and 3.456 seconds with the current one. This sample favors repeated grids and excludes Python setup and compiler time. Use the complete runs above for overall costs.

### Divide the work among reviewers

```sh
python3 -B plan.py --parts 32
python3 -B plan.py --parts 32 --part 1 --list
python3 -B plan.py --parts 32 --part 1 --replay --jobs 4
```

The [planner](plan.py) joins proofs that share prerequisites, places the heaviest groups first and assigns each to the lightest part. It checks that each row and each proof occurs exactly once overall. Use the same ZIP, table and part count for everyone. One reviewer may take more than one part. Agree on assignments before starting. Check every part for success. Splitting the work reduces the burden per reviewer and repeats setup. The single full command has the least setup.

| Table | Parts | Measured proof subtotal in CPU seconds per part |
|---|---:|---:|
| Strongest | 4 | 874.7–874.8 |
| Strongest | 8 | 435.4–438.6 |
| Strongest, menu 7 | 32 | 106.3–110.6 |
| Standalone, menu 3 | 16 | 68.2–71.1 |

Use `--table standalone --parts 16` to divide Step 4. The [assignment list](review-parts.csv) shows both menu plans. The individual cost includes the row's prerequisites. The part cost includes each required job once. Each cost can appear in many rows. Do not sum those repeated values.

### Continue after an interruption or a prior Step 4

Add `--resume` to an accelerated strongest or standalone command to save completed proofs. This option is separate from the benchmark switch `--timing`. A [local journal](progress.py) is keyed to the manifest, exact case selection, table, mode and proof identifiers. It checks the hashes of all files in the manifest and detects accidental edits to the journal. Only a successful worker result reaches the journal. The driver replaces it atomically after each completed job and clears it on success. A changed manifest or selection starts a different review. Progress lives under `%LOCALAPPDATA%\.squaremath-817` on Windows, or `~/.squaremath-817` if LOCALAPPDATA is unset. Use only a journal created by your own earlier session on a trusted machine. The journal is no substitute for an independent reviewer.

If you finished the complete original Step 4, see [continuation instructions](CONTINUE.md). The 21 reusable jobs account for 269.61 CPU seconds of this run. The remaining 289 jobs account for 3,229.46 CPU seconds before setup and repeated arithmetic. Running Step 4 just to use this option costs more than a fresh strongest run.

### Maximize the number of strongest results within a CPU budget

```sh
python3 -B plan.py --seconds 300 --list
python3 -B plan.py --seconds 300 --replay --jobs 4
```

The planner reserves all 21 exact improvements. For each attainable number of rows it finds the minimum recorded cost of a union of whole proof groups. These targets exclude common setup. A plan without `--replay` verifies no geometry.

| Target CPU s | Strongest rows | Proofs | Recorded CPU s |
|---:|---:|---:|---:|
| 120 | 118 | 16 | 117.22 |
| 300 | 295 | 28 | 299.41 |
| 550 | 439 | 44 | 549.53 |
| 900 | 538 | 75 | 897.53 |
| 1,800 | 682 | 192 | 1,796.77 |

### Earlier conditional option

`python3 -B verify.py --replay economy --compact --match --jobs 3` checks new geometry and deductions on top of T-403, T-422 and T-395. The [earlier run](timings/quick.log) used 175.45 CPU seconds. These are smaller improvements than the strongest ones except on the 21 exact rows. This run does not meet the prerequisite for the Step 4 continuation.

### Audit the accelerated release

```sh
python3 -B audits/check_release.py
python3 -B audits/full_crosscheck.py
python3 -B audits/accelerated.py
python3 -B audits/translated_controls.py --sanitize
python3 -B audits/test_progress.py
```

The first command compares the original manifest with this release, checks the recorded timings against the ledger, and tests the planner. The second matches the serialized angle trees. The next two run selected roots and negative tests. The last simulates an interruption after a real proof and checks that progress is isolated by selection. Use `python3 -B audits/test_continue.py PATH_TO_ORIGINAL` to exercise the continuation checks on temporary copies. That test replaces the launch of the long replay with a stub. None of these diagnostics replaces the full check. The original ZIP SHA-256 was `8f9ddef2390a59c47373cb107d16cd377129b9dee43971c4276493625b2cb8f2`. Its [original checksum list](accelerated/original.sha256) is preserved. Changes to existing files are limited to the README, this guide, the offline index, the main driver and five Python scripts for timing or launching the corner and wall programs. Every original witness, C++ source, CSV and receipt is unchanged.

## Comparison with previous review choices

| What you want to check | Counts | Proof jobs | CPU seconds | CPU hours | Timed jobs setting |
|---|---:|---:|---:|---:|---:|
| [Short conditional review](timings/quick.log) | 817 | 230 | 175.45 | 0.0487 | 3 |
| [First accelerated standalone Step 4](timings/first-accelerated-standalone.log) | 817 | 174 | 1,406.34 | 0.3906 | 4 |
| [First accelerated strongest results](timings/first-accelerated.log) | 817 | 310 | 4,505.95 | 1.2517 | 6 |
| [All exact improvements](timings/exact.log) | 21 | 3 | 44.87 | 0.0125 | 3 |
| [Quick improvements with inherited geometry](timings/fast.log) | 817 | 230 | 152.77 | 0.0424 | 4 |
| [325–1,000 only, from scratch](timings/large.log) | 598 | 19 | 161.92 | 0.0450 | 3 |
| [All improvements from scratch](timings/standalone.log) | 817 | 174 | 2,041.37 | 0.5670 | 7 |
| [All strongest results from scratch](timings/best.log) | 817 | 310 | 7,898.87 | 2.1941 | 20 |

The standalone check also passed from a [clean extraction](timings/recheck.log) of the verification bundle in **1,948.42 CPU seconds**, about 32.5 CPU minutes on the second run. The rows describe alternative review paths. Choose just one. The historical log named `fast.log` refers only to the conditional economy mode. The accelerated full replay is recorded in `accelerated.log`. The [standalone table](standalone.csv) matches 66 strongest results. The [economy table](economy.csv) matches 21. Both give smaller gains on the remaining counts. All three tables retain the same 21 exact improvements. Use the strongest table for reporting. Use the cheaper tables if the goal is to verify at least one improvement per open count.

## Original review commands and timings

The commands below retain their original meaning. Use the Windows menu for native verification. The historical subarchive and optional historical diagnostics may require Unix tools. Their cost estimates use the archived traversal.

### Exact results and priority range

```sh
python3 -B review.py exact --jobs 3
python3 -B review.py large --jobs 3
```

The first command runs all three exact proofs including all 19 new cases from the common side-12-to-31 calculation. The second selects only n ≥ 325 in the economy table and forces full geometry. It checks every improvement in that range without relying on earlier local coverage.

### Check a subset at full strength

```sh
python3 -B shortlist.py --seconds 300
python3 -B shortlist.py --replay --jobs 4
```

[shortlist.py](shortlist.py) groups counts by the proof they share in the strongest table. It reserves all 21 exact improvements. Then it uses integer knapsack optimization to maximize the number of additional strongest results within a target for the **recorded task subtotal**. It checks that the remaining groups have disjoint costs, charging for the prerequisites of the reduced-density argument. It uses the individual tasks in [best.csv under timings](timings/best.csv), rounded to hundredths of a second. It does not impose a time limit. Compilation, planning, machine speed and load can change actual costs.

| Target CPU seconds | Strongest results selected | Recorded task subtotal in CPU seconds |
|---:|---:|---:|
| 120 | 129 | 118.36 |
| 300 | 294 | 297.66 |
| 550 (default) | 427 | 549.76 |
| 900 | 502 | 899.43 |
| 1,800 | 601 | 1,787.94 |

Without `--replay` the script prints the selected counts only. With it, the script checks the selected entries from scratch using the same full verifier as the strongest replay. The [default replay](timings/shortlist.log) passed all 43 checks in 575.88 CPU seconds using five jobs. This measures the verifier, excluding the selection step. The default selection includes 17 counts below 325 and 410 above 324. This favors large groups that share proofs. Use `review.py small` to cover all 219 open counts below 325 at standalone strength.

### Full tables

```sh
python3 -B verify.py --replay economy --compact --match --jobs 4
python3 -B verify.py --replay standalone --match --jobs 4
python3 -B verify.py --replay best --whole --match --jobs 4
```

The first command reuses de Winter’s T-403, Gold14526’s T-422 and Karakuş’s T-395 coverage where applicable. It checks the new strips, joins, arithmetic and all newly required geometry. Add `--whole` to recheck all earlier domains on those same witnesses. The [full economy replay](timings/whole-economy.log) passed all 230 checks with `python3 -B verify.py --replay economy --whole --match --jobs 8` in 3,232.60 CPU seconds. The separately selected **standalone** set also checks the geometry from scratch. It used 37% less CPU time on the first run for the same counts, with different endpoints on some rows.

The strongest table uses its own full-board, line, chord and periodic checks. It has 308 identifiers plus two additional prerequisites. An individual `--case` replay automatically includes any geometrical prerequisites of that case. For several counts in one command, proofs shared by those counts run once.

### Estimate costs, then choose individual counts

```sh
python3 -B cpu.py --case 94 115 138 325 326 954 1000 --list
python3 -B verify.py --replay best --whole --match --case 325 326 --jobs 2
python3 -B review.py small --jobs 4
python3 -B review.py sample --stock --jobs 3
```

The [proof index](proof-index.csv) links identifiers to their principal inputs and logs. A timing with no direct counts means the proof served as a prerequisite. The extra strip column indicates an available supplement. Its use depends on the requested side. The cost planner sums measured per-proof CPU times and prints commands. It checks no geometry. The sample includes 19, 75, 94, 115, 138, 325, 326, 355 and 1,000. The `--stock` switch uses the original de Winter area engine for compatible grids. The line and selector methods retain their own checkers. It does not provide a second implementation for every proof technique.

### Historical continuation after a full standalone run

Only after a successful, **unfiltered full standalone replay of the same archive** may you run

```sh
python3 -B verify.py --replay best --after-standalone --match --jobs 4
```

The driver checks the strongest table's deductions again. It assumes previously checked geometry for identical inputs. There are 19 shared proof identifiers plus the two prerequisites for the reduced-density argument. Their recorded costs in the strongest run sum to about 373 CPU seconds before the repeated arithmetic. The program announces each reuse. It does not authenticate that the user performed the earlier run.

To test all three tables together from scratch, `python3 -B verify.py --replay all --jobs 4 --match` deduplicates common jobs without assuming a previous run. This union is larger than the strongest table alone.

## Arithmetic and diagnostics

```sh
sha256sum --quiet -c SHA256SUMS
python3 -B comparison.py
python3 -B proof_index.py
python3 -B audits/timings.py
python3 -B verify.py --jobs 3
python3 -B series.py
python3 -B audits/kminus.py --audit --family
python3 -B audits/period.py
python3 -B frontier/wedge/check_integral.py best.csv
python3 -B frontier/strict/band.py
```

Without `--replay`, the main driver checks source hashes, receipt structure, proof arithmetic, comparisons, family membership and implications. The [ledger audit](audit-logs/ledger.log) covered 561 jobs across the three tables. It does **not** retest continuous pose coverage. The family checks assume the corresponding geometric results. The [band check](audit-logs/band.log) combines the table with the symbolic argument in [the strict proof](frontier/strict/README.md).

For optional robustness tests run

```sh
python3 -B audits/alternate.py --sanitize
python3 -B audits/negative.py --sanitize
python3 -B audits/strip_crosscheck.py 3
python3 -B frontier/check_chord.py
```

The second implementation rechecks the tilted geometry of the integer family and separately checks axes at 94 and 115. The negative controls perturb grids and pass a deliberately deficient root after good roots. The strip check compares all 35,112 expanded trees and the integer traversal statistics. The chord spot check is supplemental to the complete interval calculation. See [the audit logs](audit-logs). The [alternate integer run](audit-logs/alternate.log) passed with undefined-behavior checks enabled in 149.27 CPU seconds. The [nine-count stock sample](timings/stock.log) passed in 166.34 CPU seconds. The timing audit cross-checks identifiers, row counts, completion summaries and recorded timings against the tables. It does not execute geometry.

## Interpreting the measurements

* The `timings/` logs give total CPU and wall seconds. Corresponding CSVs give each task's user and system CPU time including child processes, wall time and number of directly dependent rows. Shared setup and compilation fall outside some individual task timers. Parent-only prerequisites can have zero direct rows. Times are rounded and vary on shared machines.
* The full standalone and strongest measurements were separate runs on frozen inputs. The strongest run used 20 parallel tasks on a busy shared host. That setting is not a hardware requirement. Start with one to four jobs. `--jobs` distributes independent proofs. `--workers` distributes angle bins within some proofs. Both default to one. Raising both can oversubscribe the machine.
* The ordinary economy run took [155.24 CPU seconds](timings/ab.log). The optional compact encoding took [152.77](timings/fast.log). The 209 strip tasks account for the relevant comparison. See [compact encoding](smallhigh/speedup/COMPACT.md), [batching](smallhigh/BATCH.md) and [corner cache](smallhigh/speedup/INHERIT.md). The default whole-board checker uses the split cache. The guard added for the compact entry point leaves its preprocessed C++ unchanged.
* The checks use fixed rational witnesses and no numerical search. `--match` also compares historical traversal statistics where the domain and checker support that comparison. Complete coverage of an enlarged board can have different counters from a strip-only check. Under `--verbose`, the small-board driver prints whether historical receipts matched. A successful coverage test itself still requires all roots and the required minimum.
* To save new measurements, add `--timing /path/to/new.csv` outside the archive. A failure or an interrupted log establishes no result for uncompleted jobs. Check the process exit code and final PASS summary.
