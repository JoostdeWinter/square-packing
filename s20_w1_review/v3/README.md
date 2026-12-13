# Elimination certificates for s(20) = 5

Version 3 · 13 December 2026 · [Issue #1227](https://github.com/jlevy/squares/issues/1227)
· [Review, W1](https://github.com/jlevy/squares/blob/main/docs/project/reviews/review-2026-12-13-de-winter-1227-s20-optimality.md#held-work)

The standalone checker covers **8,363 of 8,400 listed assignments**.
It now covers every one of the 8,312 assignments excluded by the first
two submitted screens, and 51 of the 88 that reached later reductions.
The 8,317 certificates in version 2 are unchanged. The additional 46
include 28 direct eliminations, 12 path proofs, five exhaustive gap
splits and a coordinate split with paths on both sides.

| Stage in the submission | Listed | Replayed | Open here |
|---|---:|---:|---:|
| First screen | 7,806 | 7,806 | 0 |
| Second screen | 506 | 506 | 0 |
| Later reduction closed the row | 41 | 29 | 12 |
| Later reduction continued the row | 47 | 22 | 25 |
| Total | 8,400 | 8,363 | 37 |

These are assignment counts before further branching. Among 3,177 mask
pairs represented in the list, 3,141 have a certificate for every listed
row. The percentage of rows covered does not estimate remaining effort.

This work addresses part of W1. It checks the point covers it uses and
starts each geometric proof from the selected marks, with the original
closest-mark convention in the tile frame and ties allowed. **Completeness
of the assignment list remains a separate obligation.** This package takes
alternative routes on those assignments. It does not reconstruct the
original 62 terminal branches or establish s(20) = 5 on its own.

## Where to start

Run in the extracted folder with Python 3.10+ and GNU C++17 with OpenMP
and signed 128-bit integers. The replay uses no third-party Python packages
or network access.

```sh
sha256sum -c SHA256SUMS
python3 -IB covers.py
python3 -IB verify.py --added --jobs 6
python3 -IB verify.py --jobs 6
python3 -IB summary.py
```

The Python driver checks the cover premises, the assignment hash and
the geometrical deductions. Only the full invocation checks the aggregate
cohort counts. Use `--row 464` for one new record or `--sample --sanitize`
for a six-row sample with undefined-behaviour checks. The C++ executable
alone assumes the point-cover lemmas.

* [added.csv](added.csv) lists the 46 new proofs. Each uses operation 404.
* [remaining.csv](remaining.csv) lists all 37 gaps, including the last
  tests from the original case index to guide the next work.
* [late.csv](late.csv) maps all 88 late assignments to these results.

Row IDs start at 1. Match the first 16 hexadecimal SHA-256 digits of
the 20 blue indices as bytes together with the mask pair. The last-test
column lists one entry per original branch where available. Those labels
have no role in the deductions. A dash in proofs.txt means no claim.

## What to inspect

1. [COVERS.md](COVERS.md) and covers.py give an integer proof of the
   base point cover and 28 single-mark displacements over the full
   quarter-turn. The blue layouts follow by rotation. In row 464 one
   use of the displacement rule and the other geometric constraints
   suffice to empty tile 13.
2. [PROOF.md](PROOF.md) explains the command language, rounding and the
   nonuniform 240-bin grid. In row 5782, operation 405 considers the
   five tiles 11, 12, 14, 15 and 18. The checker derives the possible
   ordered gaps between their unit-chord intervals and requires every
   resulting child proof. See [the trace](receipts/5782.txt).
3. [Paths-v2.md](Paths-v2.md) describes the path lemma and row 5063 of
   the reviewer's mask pair 2097119_3145725. All 13 listed rows of that
   pair, 5056–5068, replay. New row 5326 splits at x = 1.4968133 for
   tile 4 and uses paired paths in each child. See [the trace](receipts/5326.txt).
4. The small [five-tile example](EXAMPLE.md) uses just Python and needs
   no closest-mark premise. Run `python3 -IB five.py` and
   `python3 -IB locate.py`. Its 14 applications are already counted.

To reproduce a trace after verifying the covers, run

```sh
g++ -std=c++17 -O3 -fopenmp -DTRACE check.cpp -o /tmp/s20-trace
paste assignments.txt proofs.txt | sed -n '5782p' | OMP_NUM_THREADS=1 /tmp/s20-trace
```

The checker consists of check.cpp, geometry.hpp, moved.hpp, gap.hpp
and path.hpp, with optional trace.hpp. The producer shares these geometric
rules. Its choices of grid, sweeps and split are unnecessary for replay.
The receipts folder records the checks performed. The sanitizer covers
a sample and the negative controls. Eleven malformed-certificate tests
include a missing coordinate child, deletion of all gap children and
an invalid path. A separate control removes a primary mark.

## Optional regeneration and provenance

```sh
python3 -IB regenerate.py 4 --added
python3 -IB regenerate.py 4 --example
python3 -IB regenerate.py 4
python3 -IB compare_input.py /path/to/pinned/s20_proof 4
```

Regeneration uses the assignment table and schedule.txt, then compares
the produced proof strings. Each scheduled line gives grid size, maximum
root sweeps and mode. Mode 0 reproduces the version 2 route. Mode 1
uses displaced marks. Modes 2 and 3 additionally try a five-tile gap
split and a path-guided coordinate split, respectively. A dash skips
the row. The three commands select the additions, the 13-row review
example or all scheduled records.

Only compare_input.py executes a temporary copy of the
[pinned submission](https://github.com/JoostdeWinter/square-packing/tree/97eaa74bf7f18730136682ca3f39b1ca7aecb27d/s20_proof).
One extra write in run.py retains the raw matching rows discarded by
the wrapper. The earlier capture of this same input table matched the
published aggregate digests for the setup and list, 231 profiles and
6,787 mask records. The comparison also checks the assignment list
and labels. It does not independently derive the list.

This author-side work was prepared with OpenAI Codex with access to
the submitted sources and review. It draws on the original geometric
arguments, including the path lemma and gap split. The replay reads
no submitted angle profiles, propagated polygons, saved enclosures
or reported elimination decisions. Independent mathematical and
implementation review is still needed.
