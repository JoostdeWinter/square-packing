# Twenty squares • W1 assignment coverage

**403 of 403 frozen survivors occur directly in the pinned list of 8,400.**
The calculation reaches 328 mask representatives. No extra image under
a mask-preserving symmetry is needed to match a single row.

The question is whether any strict packing could give an assignment
missing from the list. Let A be the assignments such a packing could
yield after fixing the mask representative, U the frozen survivors, and
L the reference list. The geometric argument must establish A ⊆ U.
This comparison verifies U ⊆ L. The 7,997 other listed rows do not
obstruct that implication. A survivor is an unresolved assignment,
with no presumption of realizability.

| Pass | Frozen run | Earlier author run | Shared | Frozen outside L |
|---|---:|---:|---:|---:|
| A | 138,241 | 138,264 | 138,241 | 129,841 |
| B | 16,194 | 17,109 | 16,194 | 8,190 |
| C | 3,522 | 3,630 | 3,522 | 272 |
| D | 1,491 | 1,523 | 1,490 | 51 |
| E | 403 | 414 | 401 | 0 |

## How to reproduce

Use Python 3.10+ and its standard library. Run from this extracted directory.

```sh
sha256sum --quiet -c SHA256SUMS
python3 -B audit.py
python3 -B cover.py
```

For the full replay use Linux, Bash and GNU C++17 with OpenMP, signed
128-bit integers and the undefined-behavior sanitizer for the tests.

```sh
OMP_NUM_THREADS=8 bash replay.sh
```

The optional argument `sample` runs the file audit, point-cover tests,
uploaded controls and all three 15-row comparisons, skipping the large
five-pass calculation. The scripts use a temporary build directory and
leave the two original archives untouched.

* `W1a_coverage_check.zip` is the exact incoming archive. Its SHA-256 is
  `0259f6429d0ccd7173de928045474cb3c62b51ec098ff44c2ad1b591e47b68e2`.
  Inside it, start with w1a/brief.txt, plan.md, proofs.md, LIMITATIONS.md
  and src/w1a.cpp. The manifest covers 45 files. The final row file has
  SHA-256 `2d3ec4834d4cebe5d871d22a0c00d873b7ad12a1596085b9194def6b78420b74`.
* [Reference assignments](https://github.com/JoostdeWinter/square-packing/blob/a01a436750ce728bb87e968eb0d0ee1996b48a68/s20_w1_review/v3/assignments.txt)
  have SHA-256 `8880b7655d9bcb84940789d47edba7ba2e21d61df5d4716810f390734fb117a2`.
  Only the final comparison label is removed when comparing the two
  masks and all 20 blue indices. Row numbers below start at one.
* `W1a-coverage-review.zip` is the earlier author-side 414-row calculation.
  Its source and results are included to make the comparison reproducible.

## Results and limitations

The frozen verifier reports an isolated run from the supplied brief, with
no access to L or earlier implementations. Its plan discloses a visible
memory index mentioning this project. The brief and fixed schedule were
prepared after earlier author-side experiments. The archive documents the
process through a condensed history. Its hashes establish byte identity.
They cannot independently establish prior exposure or event chronology.

The frozen verifier was written by a separate session of Claude Opus 5.5
(Anthropic). GPT-6.3 Astra (OpenAI) prepared this comparison on the
author's side. Both worked under the direction of Joost de Winter. This stage had
access to L, both verifiers and their outputs. The replay used the incoming
source unmodified under GCC 14.2.0 with eight OpenMP threads. All ten
survivor and count files matched byte for byte. See replay.log and
tests-replay.log. The controls passed with the undefined-behavior sanitizer.
The two deliberately invalid changes triggered 202 and 2 violations. A
floating diagnostic in a randomized chord test varied at about 10⁻¹⁷.
The positive control had 16 squares, limiting its test of the global chord
sum. The exact geometric decisions use integers.

The audit rebuilds the eight board symmetries, the 53,361 mask pairs and
6,787 representatives. It checks row validity, duplicates, nesting,
per-representative counts including zeros, exact list membership and
the two symmetry discrepancies. It does not certify every geometric rule.
One endpoint detail in the chord derivation merits emphasis. Division by
AB applies for B > 0. For an axial closed unit square, B = 0 and A = S = 1.
The chord is one at distance d ≤ 1/2, including equality, and zero otherwise.
In lamBin the test of S − 2d precedes skipping a zero S² − 1 denominator,
and the plateau cap is at most one. The strip formula has no such division.

### Why 403 and 414 can coexist

The frozen run alone kept rows 2565 and 7783. The earlier run alone kept
663, 673, 2023, 3413, 3631, 5259, 5265, 5295, 7417, 8094, 8192, 8209 and
8219. All 15 were present in both D outputs. Each program reproduced its
own decisions on those 15 at E. The uploaded program then rejected all 15
in a supplementary run with 54 bins, 6 single sweeps, 24 joint sweeps and
depth 6. This post-comparison experiment leaves U unchanged.

Outer approximations can depend on rounding, order and extra necessary
conditions. For example, the earlier clipper adds one lattice unit even
for an integral crossing coordinate. The frozen implementation uses only
that coordinate in this case. No single cause was isolated for each row.
Both final sets lie directly in L.

Two distinct stabilizer observations involve rows shared by the two runs.
Row 4328 maps to 4324, absent first at D. Row 6740 maps to 6739, absent
first at E. Both surviving originals are retained. The comparison uses no
additional symmetry pruning.

### Separate check of the point covers

The incoming verifier assumes the base cover. This package adds a separate
author-side integer calculation, cover.py, following the moving-coordinate
argument in COVERS.md from the same commit as the reference list. The
displacement inputs agree with the author's numerical tables. The notes'
references to upstream commands are unnecessary for this check.

On each dyadic interval of t = tan(θ/2), the script substitutes a ratio
of linear forms in w ≥ 0. It compares polynomials coefficient by coefficient
over common positive denominators. Continuity supplies the upper endpoint.
In tile coordinates each mark removes a square of possible centres.
The leftover rectangles include every missed centre, enlarging the pieces
when endpoint orders are uncertain. Each discard follows from nonpositive
area or separation from the open wall-compatible region in x, y, u or v.
Any uncovered centre with wall clearance would have a whole open
neighbourhood of missed centres, so finitely many edges can be ignored.
Unresolved intervals subdivide or cause failure. Blue follows by rotation.

The base cover passed on 14 intervals with maximum depth 8, and all 28
single-mark variants passed. For each of 22 mark deletions the checker also
constructs an axis-aligned witness and ensures the interval containing that
angle fails the sufficient test. See cover.log. This calculation was made
after the frozen run and is separate from the independent submission.

## Elimination is a separate review

The one-based crosswalk in priority403.csv identifies 366 claims in v3,
26 in 37-cases and 11 in 11-cases. These include all 37 handovers. The
assignment keys were checked and the final geometric proofs await independent
verification. To regenerate the crosswalk with the separate W1b packet
extracted in an adjacent W1b directory, use the commands below.

```sh
mkdir -p generated
python3 -B route.py ../W1b/specifications generated
cmp generated/priority403.csv priority403.csv
cmp generated/targets.csv ../W1b/targets.csv
```

The labels W1a and W1b describe the two parts of W1 used here.
[The maintainer's reply](https://github.com/jlevy/squares/issues/1227#issuecomment-7682250856)
sets the review objective. This package makes no claim of maintainer
acceptance, completion of W1 or proof of the full result.
