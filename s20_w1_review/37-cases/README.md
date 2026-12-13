# The 37 remaining assignments for s(20)

This supplement to [issue #1227](https://github.com/jlevy/squares/issues/1227)
contains just the 37 assignments marked open in version 3 of the W1
elimination certificates. The checker replayed **26 eliminations**.
Eleven rows still lack a certificate here.

| Outcome | Assignments |
|---|---:|
| A tile loses its last possible orientation | 13 |
| A five-tile path or a pair of paths gives a contradiction | 10 |
| Every ordered gap between five chord intervals is excluded | 3 |
| Open in this supplement | 11 |

The counts classify each proof by the terminal rule at its root.
A gap proof can also use empty domains and paths within its children.
The 26 include all 12 rows originally closed in the later reduction
and 14 of the 25 rows that the submitted proof carried forward.

## Run the checker

Use Python 3.10+ and GNU C++17 with OpenMP and signed 128-bit integers.
No Python packages, network access, original repository or previous
archive are needed. From the extracted directory run

```sh
sha256sum -c SHA256SUMS
python3 -IB verify.py --jobs 6
```

The driver pins the 37 input rows by SHA-256, checks their case IDs,
rechecks the point-cover premises, compiles the geometric checker in
a temporary directory and replays all supplied certificates. It also
runs seven rejection tests, including deletion of all children from
an actual gap split. The output is in receipts/replay.txt.

For a short example run `python3 -IB verify.py --row 3102`.
Line 3 of proofs.txt reads

```text
64 R 24 M 11 0 31330269 9 E
```

On a 64-bin orientation grid the checker applies at most 24 sweeps.
It then splits tile 11 at x = 3.1330269. Each closed half includes
equality and receives up to nine more sweeps. Both sides end in
contradiction. The checker tests these deductions from the marks.

## Review individual assignments

[cases.csv](cases.csv) maps local lines to the original row numbers,
mask pairs and assignment IDs. The assignment ID is the first 16 hex
digits of the SHA-256 hash of the 20 blue indices as bytes. Use the
mask pair and ID together. The original stage and last-test names are
for comparison only. A dash in proofs.txt means no claim.

| Rows still open here | Last tests in the original submission |
|---|---|
| 1608, 2079, 3353, 6420 | Coupled grid argument |
| 6431 | Corner argument |
| 3385, 5619 | Partition, also a path in one branch of 5619 |
| 5046, 6741 | Fine path or multiple path branches |
| 6543 | Coordinate split and paths |
| 6723 | Geometric tightening |

The open rows are listed to delimit this supplement. An open row gives
no evidence of a feasible packing or of a flaw in the original argument.

## What changed

[PROOF.md](PROOF.md) defines the compact instructions and their
geometric justification. A split can now be used to retain restrictions
common to both children. An angle test can restrict one tile temporarily
and transfer only the conclusions valid on the tested bins. Two proofs
refine the orientation grid after these steps. The checker reconstructs
every polygon, wall bound and branch from scratch. See [COVERS.md](COVERS.md)
and [PATHS.md](PATHS.md) for the other premises and terminal arguments.

The checker uses check.cpp, kernel.hpp, geometry.hpp, gap.hpp, moved.hpp
and path.hpp. Optional diagnostics use trace.hpp. The Python driver
checks cover premises before running the C++ component. A checker pass
is an author-side computational result. The producer and checker share
the geometric rules. They were developed with OpenAI Codex with access
to the [pinned proof](https://github.com/JoostdeWinter/square-packing/tree/97eaa74bf7f18730136682ca3f39b1ca7aecb27d/s20_proof).
Independent review and the completeness of the assignment enumeration
remain separate obligations. This supplement alone does not prove s(20) = 5.

## Optional regeneration

```sh
python3 -IB regenerate.py --rows 3102 5820 5114 7956 --jobs 3
python3 -IB regenerate.py --jobs 6
```

The generator reads the selected assignments and plan.txt and compares
its output with proofs.txt. The first command checks representative
records. The second covers all positive records. Plan columns give the
initial bin count and search mode. Mode 0 skips an open row, mode 1
uses position splits with optional gap search, mode 2 adds angle
windows, mode 3 also refines the grid, and modes 4 and 5 begin with
specific gap groups. The search plan is unnecessary for verification.
