# Timing evidence

A complete replay of all 2,751 classes passed on 21 December 2026 with two workers in 23 minutes. No five-minute full replay has been measured. The other figures below are sample measurements on a shared Linux host. The Windows command file has not been run on the target laptop. Its Bash launcher was exercised on Linux.

## Complete replay

`bash run.sh` with two workers on an Intel Xeon processor at 2.30 GHz, Python 3.13.18 and g++ 13.3.0, on 21 December 2026. The run recomputed all 2,751 classes and matched the archived integer records of every class: 314,078 nodes, 1,902,504 terminal states, no stalls and no failures. It reported `FULL PASS 2751 classes. s(30) >= 299/50 (5.98)` after 1,368 seconds including setup, with 2,675.6 CPU-seconds of search. [full-2751.log](full-2751.log) is the launcher log with temporary paths shortened, and [full-2751.csv](full-2751.csv) holds the output row of every class. On the same machine the 64-case benchmark took 56.7 CPU-seconds and predicted 21.5 minutes.

## Measurements on the same 64 cases

Nine workers, Intel Xeon Platinum 8573C virtual CPUs, Python 3.12.16 and g++ 14.2.0. All runs used the 5.98-only schedule. The sample contains 60 classes on 56 bins and four on 64 bins. Every run matched all comparable output fields on the same 6,393 nodes and 39,988 terminal states. The filenames ending in 64 refer to the sample size in this table.

| CSV and log stem | Search wall time in seconds | Summed search CPU in seconds | What was timed |
| --- | ---: | ---: | --- |
| original-64 | 188.019 | 743.659 | Original kernel |
| fast-64 | 123.341 | 480.747 | Revised kernel |
| packaged-64 | 110.174 | 474.550 | Revised kernel built together with controls |
| launcher-64 | 116.830 | 543.147 | Final Linux launcher, search portion |

The third run took 185.357 seconds from Python setup through comparison. The fourth took 159 seconds including file copies, rounded up to a whole second. These are subset totals. Scaling the last search by the ratio of archived full to sample costs, then adding setup, gives about 87 minutes under that particular load. The first comparison of 188.019 and 123.341 seconds gives a 1.52× ratio. Ratios vary with shared CPU load. Temporary paths in logs are shortened.

The AVX2 build also passed both sets of controls and the eight cases in `avx2-8.csv`. The line beginning “PASS 2751 classes, including” in control output refers only to the enumeration of masks. A complete geometric replay requires the separate FULL PASS line.

## Approximate laptop calculation

Run `python3 -IB evidence/estimate.py` from the package root to see the arithmetic. The input file `transfer.csv` contains a separate interleaved comparison on four workers using g++ with the x86-64-v3 instruction set. Group 31 is S31-Chords. Groups 56 and 64 are the two S30 meshes. Each group samples midpoints after sorting by archival search CPU time. The 16 S31 cases and 15 + 3 S30 cases are different workloads. Each was checked against its own reference numbers.

The earlier S31-Chords four-worker archive recorded 809.083797 search CPU-seconds, 19,820 nodes and 1,506,230 source visits. The laptop run was reported as 77 seconds elapsed and 273 CPU-seconds in total with four workers. These are distinct from the 273 classes in S31. For each workload separately, the script multiplies sample CPU by the ratio of full to sample workload. It then divides the two extrapolated S30 mesh totals combined by the extrapolated S31 total. Scaling by the 273 reported laptop CPU-seconds gives an approximate budget.

| Measure of workload | Estimated S30/S31 | Laptop CPU proxy in seconds |
| --- | ---: | ---: |
| Historical search time | 8.78 | 2,397 |
| Source visits | 8.74 | 2,385 |
| Nodes | 9.89 | 2,700 |
| Class counts | 8.40 | 2,293 |

The range reflects different extrapolations of the same small sample. It has no statistical coverage guarantee. The laptop figure includes S31 setup because no search-only measurement was supplied. The models assume similar relative costs on the laptop, which can differ with vector instructions, cache, power and thermal limits. Only three of the harder 64-bin cases enter this calibration.

If setup takes 20 seconds, a five-minute total leaves 280 seconds of search. The estimates would require roughly 9–10 simultaneous workers sustaining the speed of the earlier four-worker test. Logical CPUs can share execution resources. A count of ten logical CPUs by itself gives no timing guarantee. The launcher reports its actual elapsed time and a separate success verdict.
