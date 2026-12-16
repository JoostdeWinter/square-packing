# Strict lower bounds for 220 square counts

This archive gives computer-assisted proofs for packing independently rotatable unit squares in a square. If the endpoint in a row is L, the result is **s(n) > L**. Every new endpoint is an exact terminating decimal.

The comparison covers the 220 open rows below 325 in the [Squaremath survey](https://squaremath.org/frontier.html) after excluding the 22 marked “reported proved”. The survey comparison is dated 14 December 2026. The work has not been submitted or independently adjudicated. These are lower bounds and do not determine the exact optima.

Read [SquarePacking.pdf](SquarePacking.pdf) for the argument and tables. See [SOURCES.md](SOURCES.md) for the comparison, attributions and input provenance. The largest change is at **n = 126**, from about 11.313323851 to **11.472815**, a gain of about **0.159491149**.

## Recommended review

Extract the ZIP and open a terminal in the directory containing this file. Use Python 3.10 or later on Linux with assertions enabled. Geometric tests need a C++17 compiler supporting signed 128-bit integers. The default command is c++. Set CXX to a compiler executable if necessary. There are no solver, third-party Python or network dependencies for checking the results.

First check the file hashes, exact masses, coverage logs, comparisons, transfers and source selection.

```sh
python3 verify.py
```

This audit takes only a few CPU seconds. A geometric proof requires the coverage step too. For a short complete example, check the actual density shown on page 1.

```sh
python3 verify.py --replay history --certificate G130_11.615 --workers 2
```

For **17 improvements from a single geometric check**, use the following example. The measured traversal took about 44.5 CPU seconds. The verifier prints all 17 bounds after checking the certificate.

```sh
python3 verify.py --replay history --certificate G291_17.212
```

For a full check of at least one improvement at every count, the recommended command is

```sh
python3 verify.py --replay standalone --workers 2
```

To verify all strongest endpoints with all previous coverage premises rechecked, run

```sh
python3 verify.py --replay best --whole --workers 2
```

If the standalone run already succeeded on this release, the following command checks just the **166 additional proofs** needed to reach every strongest endpoint. It skips the 53 whole-board proofs common to both selections. By itself it covers only those additional proofs.

```sh
python3 verify.py --replay remaining --workers 2
```

| Review goal | Option after verify.py | Table | Distinct proofs | Approx. CPU minutes |
|---|---|---|---:|---:|
| One full-board improvement per count | `--replay standalone` | [standalone.csv](standalone.csv) | 120 | 47 |
| Every strongest endpoint, complete | `--replay best --whole` | [results.csv](results.csv) | 219 | 127 |
| Every strongest endpoint, incremental | `--replay best` | [results.csv](results.csv) | 219 | 123 |
| Lower-cost incremental selection | `--replay economy` | [economy.csv](economy.csv) | 119 | 36 |

Standalone and economy may give smaller improvements. Incremental checks use cited previous coverage of the specific fields listed in [catalog.csv](catalog.csv). A prior numerical endpoint alone would be insufficient. [SPEED.md](SPEED.md) explains the timings. CPU minutes add across workers and differ from elapsed time.

## Reviewing individual claims

Use the target count with `--case`. The verifier resolves the source and checks it only once.

```sh
python3 verify.py --replay best --whole --case 19 112 126 149 211
```

For example, the strongest row for 112 uses the certificate for 111. Deleting one tile from any supposed packing of 112 at side 10.815511 contradicts the 111-tile exclusion. There is also a separate direct bound for 112 at side 10.807921.

* **results.csv** retains the strongest result here for each target. The 220 rows use 219 distinct witnesses. Direct improvements for every single target are also available.
* **[review-plan.csv](review-plan.csv)** lists one command per board, the CPU cost and the rows it supports. Phase 1 covers standalone. Phase 2 supplies the additional strongest proofs.
* **catalog.csv** contains 430 distinct direct certificates, including superseded endpoints. The three selection flags identify which certificates the respective tables use.
* **all_implications.csv** records all 1354 combinations of a target and an improving certificate under the transfer rule. Repeated counts and weaker implications are intentional. They do not represent additional records.
* **comparison.csv** gives the rational endpoint used to compute the exact gain. The audit checks these entries against the transcribed expressions on the target rows. Changes to the live survey are outside the offline audit.
* **receipts/** holds the measured checks. The files can suggest refinement depths. They never replace geometry in a replay.
* **ARITHMETIC.md** gives the clipping and rounding details. **PROOF.md** and **FAMILIES.md** cover the first 19 constructions only. The associated historical bounds.csv has 40 rows.

The count, proof type and exact side are part of each certificate ID. G is a grid, B is a whole-board rectangle field, F is a field with a previous coverage result, and J is a joined field. All grids and B fields are checked on whole boards. For F fields the incremental run checks both boundary strips. For J fields the incremental run checks the local-to-global reduction and exact integral. The full run repeats the cited geometric premises.

## Extra checks

```sh
python3 controls.py --geometry
python3 local_check.py --count 10000
python3 crosscheck.py
```

The first two commands use the undefined-behaviour sanitizer. The third independently integrates the six joined densities. Use `--sanitize` with a replay for a diagnostic build. The optional `--reference` mode invokes the slower unmodified coverage code. Alternate subdivision choices may require more work or be inconclusive. The exact inputs and proof obligations are unchanged.

If any command stops on a failed assertion, unresolved box or nonzero exit, that run has not established the requested result. The success message comes only after all required roots pass. Use the named certificate to isolate a discrepancy. No public submission or external communication is performed by any verification command.
