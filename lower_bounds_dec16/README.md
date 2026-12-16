# Packing unit squares · Lower bounds through 1,000

**Research handoff • 16 December 2026 • OpenAI ChatGPT and Codex**

Let \(s(n)\) be the least side of a square containing \(n\) closed unit squares with disjoint interiors. Rotations are independent and boundary contact is allowed.

The headline result is a computer-assisted proof of **\(s(k^2-6)=k\) for every integer \(10\le k\le31\)**. This gives 21 exact values beyond the comparison table. Poojan Vachharajani already proved the remaining case, \(s(190)=14\). The three proof programs cover it again. The matching upper bound in every case comes from removing six tiles from a square grid.

The strongest table improves every one of the **817 open comparison rows**. It contains 795 strict bounds, one non-strict bound and 21 equalities. The other 183 counts were excluded before scoring, including 43 with reported exact values. These are locally checked computer-assisted proofs. They have not received external review, been submitted to the project or been verified in a proof assistant. No world-priority claim is made.

## Choose a review

On **Windows 10 or 11**, extract the entire ZIP and open **Verify-Windows.cmd**. The launcher uses 64-bit Python 3.10+ and MinGW-w64 g++. It tests the compiler and runtime before a long run. No WSL, package installation or network connection is needed if these tools are already installed. See [Windows instructions](WINDOWS.md).

**For a fresh check of the strongest results, choose 5.** If the original Step 4 already passed for all 817 rows, choose 8 and point it to your old extraction. Someone reviewing just one part of the strongest table can choose 7. Use the same ZIP and a different part number for each assignment.

| Menu | What it checks | Recorded Linux CPU seconds |
|---|---|---:|
| 5 | All 817 strongest results independently, including 21 exact improvements | 3,502 |
| 8 | Finish the strongest table after the original Step 4 passed in full | About 3,229 plus setup and repeated arithmetic |
| 7 | One of 32 independent parts of the strongest table | 106.3–110.6 per part before setup |
| 2 | All 817 standalone improvements from scratch, equivalent to Step 4 | 1,127 |
| 3 | One of 16 independent parts of Step 4 | 68.2–71.1 per part before setup |
| 1 | All 817 economy improvements, assuming T-403, T-422 and T-395 coverage | 175 in an earlier run |
| 4 | Only the 21 exact improvements | 45 in the original run |
| 6 | Check the setup and wall program | No full proof replay |

In a complete replay, the strongest table took **9 min 52 s elapsed** using eight workers and 58.4 CPU minutes in total, a 22.3% reduction in measured CPU time from the first accelerated run. Step 4 took 9 min 08 s elapsed with three workers. These are Linux results. Hardware, load, concurrency and compiler vary. Native Windows timing for this version is unknown.

The [strongest table](best.csv) is the one to report. [Step 4](standalone.csv) reaches the same result on 66 rows. The [economy check](economy.csv) matches the strongest table on 21 rows. Both retain all 21 exact improvements. An earlier Step 4 pass and the [continuation](CONTINUE.md) together cover the strongest table if the earlier run was complete and the original inputs match.

### Independent command line

From the extracted directory in PowerShell, run one command. On Linux use `python3` and a C++17 compiler supporting `__int128`. Keep assertions enabled.

```powershell
python -B verify.py --replay best --fast --jobs 8
python -B verify.py --replay standalone --fast --jobs 4
```

Look for a zero exit status and **PASS 310 shared certificates** for the strongest table or **PASS 174 shared certificates** for Step 4. Add `--resume` to save finished proofs locally during a long check. Windows choices 2, 5 and 8 do this automatically. A successful run clears its progress file. Use only your own local progress. The two commands as printed always start fresh.

### Smaller reviews

* Open [index.html](index.html) offline to look up a count, its individual cost, the part it belongs to and the command for its strongest result. [review-parts.csv](review-parts.csv) lists every assignment. Several counts can share a proof, so individual costs do not add up.
* Run `python -B plan.py --parts 32 --part 1 --replay --jobs 4` for one complete part of the strongest review. Checking all 32 covers all 817 rows and all 310 proofs. Separate launches repeat some setup.
* For a subset under a target of 300 CPU seconds before setup, run `python -B plan.py --seconds 300 --replay --jobs 4`. Recorded timings select 295 strongest rows, including all 21 exact improvements. This certifies only those rows.

See the [proof map](PROOFS.md), [area algorithm](accelerated/NOTES.md) and [full timing comparisons](VERIFICATION.md).

## Comparison

| Range | Improved | Exact among improvements | Mean gain in side | Largest gain |
|---|---:|---:|---:|---:|
| 1–324 | 219 | 8 | 0.022217 | 0.06434166 at 114 |
| 325–1,000 | 598 | 13 | 0.053717 | 0.13161006 at 326 |
| Total | 817 | 21 | 0.045274 | 0.13161006 at 326 |

The mean is over the open rows only. A gain is the new endpoint less the archived comparison threshold, in units of tile side. The smallest gain in the strongest table is 0.00003537788 at 38. The median gain is about 0.0457314.

| Count | Prior threshold, rounded for display | Strongest result |
|---:|---:|---:|
| 19 | 4.827925 | > 4.829189704185 |
| 28 | 5.74608 | > 5.74678432803 |
| 75 | 8.954065 | ≥ 8.987 |
| 94 | 9.97325 | = 10 |
| 114 | 10.89485 | > 10.95919166 |
| 115 | 10.978227 | = 11 |
| 301 | 17.506 | > 17.54264168 |
| 325 | 18.03411674 | > 18.16325962 |
| 326 | 18.06712841 | > 18.19873847 |
| 355 | 18.92368453 | = 19 |
| 954 | 30.93805923 | > 30.982997643 |
| 955 | 30.95533597 | = 31 |
| 1,000 | 31.66291718 | > 31.701798861 |

## What the files establish

| File | Purpose |
|---|---|
| [comparison.csv](comparison.csv) | All 1,000 counts with prior status, comparison source, result type and three verification choices. Blanks on excluded rows indicate no claim. |
| [best.csv](best.csv) | Strongest endpoint for each open count. Use this table when reporting results. |
| [standalone.csv](standalone.csv) | A lower-cost selection of proofs from scratch. Retains all 21 exact results. |
| [economy.csv](economy.csv) | Quick improvements using previously proved geometry on some rows. Retains all 21 exact results. |
| [timings/accelerated.csv](timings/accelerated.csv) | Per-proof CPU and elapsed seconds from the accelerated full replay. |
| [proof-index.csv](proof-index.csv) | All 561 shared checks with methods, witness paths, recorded checks, direct target counts and CPU costs. |
| [exact.csv](exact.csv) | The exact results beyond the baseline, with the three proof identifiers. |
| [frontier/baseline/README.md](frontier/baseline/README.md) | Source selection, dates, rounding convention and comparison reconstruction. |
| [SOURCES.md](SOURCES.md) | Original contributions, dependencies and attribution. |
| [audit-logs](audit-logs) and [timings](timings) | Local cross-checks, verification runs and per-proof costs. |

For rational comparisons, keep the full CSV strings. Spreadsheet programs may round long decimals. The `comparison` field rounds nonterminating values **up** to 30 decimal places. That makes the improvement test conservative. The rounded-up threshold itself need not be a valid lower bound. The upper values in the baseline are used only as sanity checks.

The original [de Winter review](https://github.com/jlevy/squares/blob/main/docs/project/reviews/review-2026-12-14-de-winter-1246-220-lower-bounds.md) is the model for this work. Its archive is under [ref](ref/README.md). Files and instructions under that directory describe the earlier 220-count result. Use the top-level driver here for the new work.

## Limits of the claims

The three tables contain successful proofs only. A numerical optimizer suggested rational witnesses, and the proof programs test the resulting fixed data. The exploration logs and provisional coordinates are unnecessary for verification. A separate [record of exclusions and incomplete trials](LIMITS.md) explains which results to avoid claiming. The dated public comparison does not account for unpublished work or later discoveries.
