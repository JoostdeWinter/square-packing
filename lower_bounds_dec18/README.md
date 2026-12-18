# Lower bounds for 209 square counts below 325

**18 December 2026** · Computer-assisted results for arbitrarily rotated unit squares

**Author** — Joost de Winter, independent researcher.  
**Credit** — GPT-6.3 Astra did the work.

For each count in `bounds.csv`, we establish a larger lower endpoint for the least side $s(n)$ than the entry in [issue 1290](https://github.com/jlevy/squares/issues/1290). The set contains **4 exact values, 202 strict lower bounds and 3 weak lower bounds**. These are 209 distinct square counts. The proof files are ready for review. The new work has been checked locally and awaits outside review.

## Exact values

For $k$ equal to 15, 16, 17 and 18, the side is still $k$ after seven squares have been removed. The ordinary grid attains the bound. The impossibility of doing better is the content of the line certificates.

| Tiles | Issue 1290 lower endpoint | Exact side | Increase |
|---:|---:|---:|---:|
| 218 | 14.96844679 | 15 | 0.03155321 |
| 249 | 15.96658584 | 16 | 0.03341416 |
| 282 | 16.954612197 | 17 | 0.045387803 |
| 317 | 17.95951985 | 18 | 0.04048015 |

Start with [Seven-Deletions.pdf](Seven-Deletions.pdf). It gives the mathematical argument and exact integer margins. The [search note](SEARCH.md) explains how averaging four trial arrays helped at 218. Both available implementations check every tile position and angle in the reduced domain. The second uses different partitions and arithmetic routines.

## Unused area

For $9\le k\le17$ and $k^2<n\le(k+1)^2-7$ the certified endpoints imply $s(n)^2>n+6.125$. This covers **180 counts**. For 138 of them the earlier numerical endpoint gave less than six. For $66\le n\le 74$, we also obtain $s(n)^2>n+6$. See [SIX.md](SIX.md) for the intervals, their least margins and the proof.

## Larger strict improvements

| Tiles | Earlier lower endpoint | Relation | New side | Increase |
|---:|---:|---:|---:|---:|
| 271 | 16.616244637 | > | 16.66826577 | 0.052021133 |
| 159 | 12.81941503 | > | 12.87143165 | 0.05201662 |
| 134 | 11.800471 | > | 11.8523591 | 0.0518881 |
| 207 | 14.57156337 | > | 14.6194757 | 0.04791233 |
| 209 | 14.64207353 | > | 14.68946617 | 0.04739264 |
| 210 | 14.67513351 | > | 14.72241009 | 0.04727658 |
| 237 | 15.56589571 | > | 15.6130073 | 0.04711159 |

The additional weak inequalities exclude every strictly smaller board. They use the dilation step explained in [CHARGES.md](CHARGES.md).

| Tiles | Earlier lower endpoint | Relation | New side | Increase |
|---:|---:|---:|---:|---:|
| 58 | 7.9642717086 | >= | 7.975 | 0.0107282914 |
| 162 | 12.94977482 | >= | 12.975 | 0.02522518 |
| 189 | 13.95508056 | >= | 13.992 | 0.03691944 |

The gain compares endpoints. Some of the other changes are below a millionth of a unit. For the published comparison and its limitations see [SOURCES.md](SOURCES.md) and [ISSUES.md](ISSUES.md).

## Checking the results

Extract all files, open a terminal in the archive directory and use Python 3.10 or later with a C++17 compiler supporting signed `__int128`. The tests here used Linux and g++. No third-party Python packages, network, optimizer or prebuilt executable are needed. The default uses one worker. Set `--jobs` to the number you want to use.

**Check one strict bound** with `python3 -B verify.py --n 271`.

**Check the exact values** with `python3 -B lineproof.py --jobs 2 --n 218 249 282 317`. A second check of just those values is available with `python3 -B lineproof.py --cross --jobs 2`.

**Check the main table** with the following command.

```sh
python3 -B verify.py --jobs 4
```

A complete run ends with `COMPLETE` and the number of claims and proofs. It must exit successfully. Any exception, undecided box, incomplete partition or timeout leaves that run incomplete. In the main table, all selected proofs were replayed locally. The approximate sum of their measured checking times was **1.52 CPU hours** excluding compilation. The primary exact checks account for approximately 198 CPU seconds of this. A parallel run shares work between cores. Actual elapsed time depends on the machine.

| Option | What is checked |
|---|---|
| `--n 28 30 271` | Only the named counts |
| `--audit` | Exact input arithmetic, selected file digests and table checks. This skips all geometry. |
| `--six` | Check the 180 counts above 6.125 units of unused area and the 9 additional counts above 6 |
| `--economy` | A cheaper selection, keeping the exact values and an improvement over the baseline for every other count. It often gives a weaker side. The estimated cost is 0.71 CPU hours using the available run times. |
| `--direct` | The best direct proof for each count without borrowing implications |
| `--archive` | All main charge proofs and all area proofs, including earlier, weaker trials. This takes longer and is unnecessary for the main results. |
| `--sanitize` | Compile with the undefined-behavior sanitizer and stop at the first finding |
| `--cxx clang++` | Use another compiler with the required extensions |

## Files and proof scope

* `bounds.csv` is the main table. Read each row as $s(n)$ followed by `relation` and `side`. All finite decimal endpoints are exact. `source` and `border` allow the implication in `PROOF.md`, section 6. `direct.csv` and `economy.csv` show the two alternative selections.
* `comparison.csv` records the named survey columns and de Winter ledger. The checker verifies every listed improvement using rational arithmetic. It does not query a live website.
* [PROOF.md](PROOF.md) explains the area argument and its implementation. `catalog.csv` and `witnesses/` hold 645 successful area certificates including superseded candidates. `depths` is an upper limit for each of 84 angle trees. `area.py` reconstructs the integer input from the rational data. `src/cover.cpp` runs the geometric check.
* [CHARGES.md](CHARGES.md) explains the line and selector method. `charges.csv` and `charges/` hold the corresponding data. `charge.py` recomputes the budgets and checks partitions. `lineproof.py` can run the line proofs separately. Only integer boards with line charges alone use the optional `src/replay.cpp` check.
* `logs/` records the local checks. The files are evidence of runs and never serve as premises in a replay. For their format see [logs/README.md](logs/README.md).
* `SHA256SUMS` lists SHA-256 digests of every other file. On Linux, `sha256sum -c SHA256SUMS` checks the extracted files.

## Additional data for 189 squares

The main proof for 189 uses a shortened board. The search combined three trial arrays, adjusting the mixture to cover poses where individual trials had failed. Four additional point seeds and their images under the eight symmetries cover the remaining difficult poses. The point rule uses the inscribed disk as explained in [CHARGES.md](CHARGES.md). The threshold and budget were then checked from the integer files. The resulting lower endpoint is **13.992**. The attempt at side 14 left some poses undecided.

The earlier certificates at [13.9875](alternatives/n189-13.9875/README.md) and [13.99](alternatives/n189-13.99/README.md) can be checked separately in the corresponding subdirectories. These alternatives are outside the main and archive runs. Each concerns the same tile count and adds no row to the table.

The search that produced these inputs can use floating point and can miss better solutions. For acceptance every selected certificate has to pass the exact finite inequalities. No search result or private dependency is needed to check a claim.
