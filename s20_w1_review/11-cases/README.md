# The final 11 listed assignments for s(20)

This supplement for [issue #1227](https://github.com/jlevy/squares/issues/1227)
covers the 11 rows left open in the 37-case W1 archive. Each certificate
starts with two masks and 20 pairings of marks. No saved polygons, solver
binaries, repository checkout or earlier archive are needed to check them.

| Original rows | How the certificate ends |
|---|---|
| 3385, 5046, 5619, 6543, 6723, 6741 | Five-tile paths and empty geometric domains |
| 1608, 2079, 3353, 6420 | Coupled grid argument with 289 integer contradictions in total |
| 6431 | Numerical premises of the corner argument in both coordinate frames |

A pass means that the computational checks for that assignment succeed,
conditional on the geometric arguments described below. This is author-side
work with access to the original source. In particular, the grid and corner
arguments reuse parts of the submission. Independent assessment of the
arguments and completeness of the assignment enumeration remain separate.
The result by itself does not establish or imply acceptance of s(20) = 5.

## Replay

From the extracted folder, use Python 3.10+ and GNU C++17 with OpenMP and
signed 128-bit integers. Only the Python standard library is needed.

```sh
sha256sum -c SHA256SUMS
python3 -IB verify.py --jobs 8
```

The driver checks the input digests, the assignment identifiers, all 29
point covers, nine rejection tests and all 11 proofs. For each grid proof
it also tests rejection of a zero multiplier. Smaller values of `--jobs`
reduce concurrency. Workers can finish in any order. The recorded eight-worker run took 3 minutes 26 seconds on the test machine. See [the recorded run](receipts/replay.txt).
For one row or a separate check of angular arithmetic use

```sh
python3 -IB verify.py --row 6723
python3 -IB test_grids.py
```

The second command checks grid construction under the C++ undefined
behavior sanitizer and compares every endpoint and midpoint to a rational
Python calculation. The optional `--sanitize` flag on verify.py enables
the sanitizer for the full geometric replay.

## What to inspect

* [cases.csv](cases.csv) maps lines in [assignments.txt](assignments.txt)
  to the original one-based row numbers. The 16-character assignment ID
  is the start of SHA-256 of the blue indices encoded as 20 bytes. Use
  that ID together with the mask pair. The submitted stage and test names
  are informational. Each corresponding line in [proofs.txt](proofs.txt)
  is a sequence of instructions, with no imported enclosure.
* [PROOF.md](PROOF.md) specifies the operations implemented in check.cpp,
  geometry.hpp, kernel.hpp, gap.hpp and moved.hpp. [COVERS.md](COVERS.md)
  explains covers.py. [PATHS.md](PATHS.md) explains the path.hpp tests.
  Row 6723 is a short example of the new grid change. Its gap split leaves
  the two ordered pairs (15,12) and (15,13). The first ends in an empty
  domain, the second in a path on tiles 6, 9, 7, 5 and 8.
* [grid/Proof.md](grid/Proof.md) and [grid/Paths.md](grid/Paths.md) give the
  coupled argument. Each grid case tests eight paths and 256 matrices.
  The four lists of integer witnesses are in grid/*.json. Row 1608 first
  splits at y₁ = 3.375. Its lower half closes by geometry alone and the
  upper half uses all 64 grid selections. The other three rows use 96,
  48 and 81 selections, respectively.
* [grid/Corner.md](grid/Corner.md) gives the analytic argument for 6431.
  The Python check verifies the bounds and step conditions used there.
  The inequalities in the prose still require mathematical review.
* The `Q` instruction exports regenerated bounds for exactly one terminal
  per applicable row. The C++ program alone leaves that check pending.
  The Python driver applies grid/replay.py or grid/corner.py and reports
  success only after the terminal check passes.

## Relationship to the earlier certificates

The earlier two packages supplied 8,363 and 26 eliminations. These 11
complete coverage of the 8,400 listed rows. To check the exact transfer
of open rows, place the earlier ZIPs one directory above this directory
and run the optional comparison below.

```sh
python3 -IB coverage.py ../SquareMath-s20-W1-v3.zip ../SquareMath-s20-W1-37-cases.zip
```

[The comparison](receipts/coverage.txt) tests uniqueness, original row
numbers, exact equality of each remaining list with the next input, and
presence of proof strings. It does not rerun the previous proof checkers.

## Source and dependencies

The geometric checker extends the previous W1 implementation. New steps
include changing from a nonuniform to a uniform angular grid, exhaustive
angle partitions with separate children, finer grids, and exporting exact
coordinate bounds directly to the terminal checks. The proof instructions
record the successful choices, so reproducing the exploratory search is
unnecessary. The search and checker share geometric code.

The [pinned submission](https://github.com/JoostdeWinter/square-packing/tree/97eaa74bf7f18730136682ca3f39b1ca7aecb27d/s20_proof)
supplied the analytic arguments, grid/grid.py and grid/localLP.py.
Those two programs are unchanged. The grid reader and the corner test
were adapted for the new grid and scale. The terminal notes reflect these
changes. Integer multipliers were found afresh from the reconstructed
bounds using the submission's search.py with SciPy, then checked by exact
arithmetic. The MIT notice is in [LICENSE](LICENSE). OpenAI Codex assisted
with development and testing.
