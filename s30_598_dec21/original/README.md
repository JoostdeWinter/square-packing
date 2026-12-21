# Thirty unit squares in a square

**Computer-assisted lower bound, pending independent review.** For unit squares allowed to rotate independently with disjoint interiors, the complete search gives

$$
299/50 = 5.98 \le s(30) \le 6.
$$

A grid gives the upper bound. The lower bound improves the comparison value $21011063/3564000$ in [the Squares Project case file](https://squaremath.org/cases/30.html) by $301657/3564000$, closing about 80.89% of the former gap. It has not been independently reviewed or formally verified.

**The equality remains open.** A separate run excludes 1,325 of the 2,751 assignment classes at side 6 under strict separation from other tiles and walls. Any packing below 6 would yield such a configuration by dilation and concentric shrinking. The grid at exactly 6 has contacts and remains valid. Of the 1,426 classes with no zero-margin exclusion in this package, 401 have unfinished trials and 1,025 have no recorded trial at side 6. No conclusion about feasibility follows from an unfinished search.

Start with [PROOF.md](PROOF.md) for the argument and [SOURCES.md](SOURCES.md) for the inputs and credit. The calculation adapts [issue 1355](https://github.com/jlevy/squares/issues/1355). It relies on no numerical lower bound for 31 squares. Four input files of wlo2 are fetched by `get_data.py` in the parent folder. Everything else is included.

## Full replay

Use Linux with a 64-bit compiler, Python 3.9 or later and GNU C++17 with signed 128-bit integers. On Windows the same commands can run in Linux under WSL. Python needs only its standard library. First run `python3 -B get_data.py` in the parent folder. Then run these commands in this folder and choose an unused output name.

```sh
python3 -IB inspect_run.py
python3 -IB verify.py --jobs 4 --controls --out rerun.csv
python3 -IB compare.py rerun.csv
```

The first command checks the hashes, the partition into orbits, the input and output rows, and the tree counts. **It does not prove the geometric exclusions.** The second recomputes the point cover and starting tables, builds the native checker, runs the controls, and regenerates every proof tree. It must end with

```text
FULL PASS 2751 classes. s(30) >= 299/50
```

The third command compares your integer results to the original search records. It ignores timing, memory and the node limit, since the replay gives a larger limit than the exploratory run. The records are not inputs to the search. If your compiler chooses different ties in the heuristic, an alternative complete pass is still valid. Investigate any differences before reporting an identical rerun.

Set `--jobs` to the desired worker count. Each worker handles an entire class, with the most expensive classes scheduled first. Use `--jobs 1` to minimize concurrent memory use. The launcher checks the return status, arguments, mask, reflection choice, termination reasons and tree balance. A failed control aborts the run. A search that hits the node or depth limit returns INCOMPLETE with a nonzero exit status.

## Smaller checks

A short sample exercises both mesh sizes and the two types of main run.

```sh
python3 -IB verify.py --jobs 2 --classes 172 461 1062 1691 2072 2162 2692 206 --out sample.csv
python3 -IB compare.py sample.csv --subset
```

Use `--plain --portable` on verify.py to disable the redundant-plane elimination and the explicit vector prefilter, recheck fine support cache entries and avoid native CPU flags. Use `--ubsan` for undefined-behaviour instrumentation. These checks are slower. The `--controls` option exercises the partition, clipping and chord edge cases, the two chain tests, a strict packing of 25, and all eight symmetries of a strict packing of 29. The 29-square control is also verified directly with rational arithmetic. A deliberate zero-node run must always fail.

For additional checks, run `python3 -IB audit.py`. Eleven deliberately broken inputs tested the schedule and output validators. Both angular meshes passed an extra 1,995,008 support comparisons, 49,872 reach comparisons, and four directional wall and rectangle tests per mesh. On 384,120 polygons, the optimized clipping agreed with a direct construction of the full inequality list. These comparisons exercise the acceleration techniques. The two paths share the basic clipping routine. The angle samples provide checks on the formulas, while the continuous argument is in PROOF.md.

## Continuing toward side 6

```sh
python3 -IB verify.py --jobs 4 --exact-subset --out six.csv
python3 -IB compare.py six.csv --exact-subset
python3 -IB verify.py --try-six --remaining --chains --classes 639 --limit 2200 --out trial.csv
```

The first two commands replay and compare the side-6 subset. The last is a research example expected to return INCOMPLETE. For an unrestricted continuation, omit `--classes 639` and set `--limit` to a suitable node budget per class. The program writes each result to the CSV as it finishes. By default `--try-six` reuses the main settings with the wall margin removed. Adding `--chains` selects 64 intervals and both chain rules. Adding `--remaining` skips the supplied zero-margin classes and always reports subset scope. A full zero-margin claim requires all classes to be covered at zero margin. A subset pass by itself carries no such implication.

Class 810 still had an open branch after 5,700 search nodes with both chain tests. The command above uses class 639 to show the same failure status under a smaller budget. A timeout or exhaustion of the search budget supplies no packing witness.

The branch score charges a penalty for every tile that could escape the selected line. This influences the search order only. On classes 697, 1640, 2178 and 2627 the first 56-interval trial reached the depth limit. A second search with 64 intervals, both chain rules and a penalty of 0.135 closed them in 323, 542, 476 and 395 nodes respectively. To try the same settings on a remaining class, use `--try-six --remaining --chains --penalty 135 --limit 1300` with `--classes` and the class number. Class 2430 reached the 450-node limit on the first attempt and closed in 194 nodes with those retry settings. These are selected examples. Several parameters changed together.

### Prioritized search

For example, this command tries the next 25 classes on the original ranked list. The file stays unchanged across runs. For the next batch replace 1 25 by 26 50 and choose a new output name.

```sh
python3 -IB verify.py --try-six --remaining --batch 1 25 --jobs 4 --limit 1200 --out batch-1.csv
```

The optional file `six-open.csv` lists the exact complement of the successful side-6 rows. For each class it gives the missing mark numbers and the unfinished attempts logged during the retained search. A zero in the attempts column means no trial was recorded here. Previously untried cases come first. Within each group a regression model trained on 56-interval searches estimates relative effort from the 5.98 run and vacancy positions. This is a work order, with no mathematical weight. Search budgets, machine load and the nonrandom training cases affect how well it predicts future work. The geometric checker uses this queue only when `--remaining` is selected.

## Recorded work

| Scope | Classes | Nodes | Terminal states | Max depth | Search CPU | Peak per process |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 5.98, full | 2,751 | 314,078 | 1,902,504 | 30 | 11,280.8 s | 22,528 KiB |
| 6, subset | 1,325 | 293,991 | 1,727,149 | 42 | 9,623.3 s | 23,172 KiB |

Search CPU sums the successful per-class search timers, starting just before the foreign-mark and root reductions. The full 5.98 run represents 3.13 CPU hours. This excludes failed explorations, compilation, the input certifications, parsing, and launching processes. The peak is the maximum reported by a Linux search process, excluding the compiler and Python launcher. It is not the memory footprint of all workers combined. The original measurements used a shared Linux host with GCC 14.2.0, Python 3.12.16 and native optimizations. No fixed elapsed time or speedup on another machine is implied.

### Which reductions were used

The main table contains 2,573 classes on 56 outer intervals (mode 3989) and 178 on 64 (mode 12037). Every row has gap 10000 in millionths at each wall. Both modes use the first-exception chord split, foreign-mark exclusions and selective angular refinement. The 64-interval mode adds directional wall bounds and forbidden rectangles. See PROOF.md sections 1–7 and 10. **The main proof uses neither optional chain rule.** In the separate zero-margin table, modes 28421 and 61189 also use section 8, and mode 61189 uses section 9.

The successful records were made with the C++ checker as it was developed. They were assembled from private runs, including a restart where only completed rows were retained. The supplied source unifies those versions. Later optional rules are disabled by the mesh or mode on the earlier rows. All successful rows were checked for their class masks, settings, complete termination and balanced counts. Selected classes were also rerun. See the comparison below. A second end-to-end replay with the accelerated kernel of the parent folder passed on 21 December 2026. In particular a match on a sample cannot establish correctness of all geometric operations.

### Replay samples

The packaged kernel reproduced all 62,456 terminal states and the integer counts on a sample of 76 classes. Python 3.12 `random.Random(1355)` drew 64 classes without replacement from the 56-interval table and then 12 from the 64-interval table. Each table was sorted by increasing index before sampling. The counters also matched in a separate five-class test with fatal undefined-behaviour instrumentation. See [samples/README.md](samples/README.md) for all IDs and commands.

The eight-class sample above gave identical integer records with `--plain --portable` on a separate run. The native and portable plain configurations used 31.79 and 64.46 search CPU seconds respectively for 5,437 terminal states. The first figure comes from the original native rows. Timings on this shared host varied. No speed ratio for the full run follows from this sample.

At side 6 the unified source reproduced classes 150, 258, 550, 628, 1044, 1203, 1554 and 2331 with 19,842 terminal states. The earlier portable plain check on classes 150, 550, 1203, 1934 and 2331 also matched the original integer records for those classes. These two samples overlap. A further replay of classes 697, 1640, 2178 and 2627 matched all integer counts across 6,206 terminal states. The 194-node result for class 2430 also reproduced.

### Files

| File | Role |
| --- | --- |
| `verify.py`, `check.cc` | Offline launcher and geometric checker |
| `start.py`, `data/` | Exact checks of the common point cover and all 2,112 starting enclosures |
| `controls.cc`, `known.py`, `check29.txt` | Positive and boundary tests |
| `audit.py`, `audit.cc` | Extra differential tests and deliberate input errors |
| `schedule.csv`, `exact-subset.csv` | Search settings, with a CPU estimate used only for scheduling |
| `schedule-counts.csv`, `exact-subset-counts.csv` | Original per-class results |
| `six-open.csv` | Remaining side-6 classes and their suggested order |
| `samples/` | Comparisons from the separate tests, with replay commands |
| `research/` | An optional variant of the chain inequality, kept separate from the two main tables |
| `inspect_run.py`, `compare.py` | Bookkeeping check and structural comparison |
| `PROOF.md`, `SOURCES.md`, `LICENSE`, `data/LICENSE` | Mathematical argument, provenance and notices |

Class numbers start at 0. Masks are hexadecimal occupied-mark masks. The zero-margin subset was selected adaptively, with the easier cases given priority using previous search counts, vacancy positions and a fitted ranking of expected work. A separate set of hard cases tested the chain rules. The ranker is unnecessary for verification. The success fraction in that subset should not be extrapolated to all classes.
