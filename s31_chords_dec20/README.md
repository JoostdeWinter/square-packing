# A short computational check of s(31) = 6

Here s(n) is the side of the smallest square that holds n unit squares, which may be rotated. The equality s(31) = 6 was reported by wlo2 in [issue 1132](https://github.com/jlevy/squares/issues/1132) of the Squares Project ([SquareMath T-382](https://squaremath.org/result/t-382.html)), with a computer-assisted proof in [wlo2/s31-exact-proof](https://github.com/wlo2/s31-exact-proof/tree/c9e65f422b1a5fa7a9d2adcb4fe675d34d3ca5d9).

This folder holds a second computation for the same lower bound. It starts from wlo2's marks and starting table and then runs a different and much smaller search. A full run takes a few minutes on an ordinary computer. The result is wlo2's, and this folder claims no priority for it. The new argument and its code have had no independent review yet.

## What the check does

1. If 31 unit squares fitted into a square of side below 6, then 31 pairwise disjoint closed unit squares would fit inside the open 6 × 6 square. Each of them contains one of the 33 marks of Bentz, so two marks stay free. A mirror image reduces the 528 pairs of free marks to 273 classes.
2. For every class the program keeps, for each square and each of 64 ranges of its angle, a polygon that contains every possible centre. It shrinks these polygons with the arc-pair rule for two disjoint squares.
3. It then picks a horizontal or vertical line and six squares. Six disjoint squares cannot each cut a chord of length at least 1 from the same line, because the line crosses the container in a segment of length 6. The search branches on the first of the six squares that escapes this chord condition.
4. A class is closed when every branch ends in a contradiction. A full pass closes all 273 classes.

[PROOF.md](PROOF.md) gives the argument in full. [SOURCES.md](SOURCES.md) says which parts come from earlier work.

## Run it

Use 64-bit Linux, or Ubuntu under WSL, with Python 3.9 or later and a recent g++ (C++17 with 128-bit integers).

```sh
python3 -B get_data.py
python3 -IB verify.py --jobs 4 --out my-run
python3 -IB compare.py my-run
```

`get_data.py` downloads four input files and the licence of wlo2 from his pinned commit and checks their SHA-256. `verify.py` checks the class list, runs wlo2's exact cover check, checks the starting table against its certificates, runs four controls and then searches all 273 classes. The proof check requires exit code zero and a line that begins with `FULL PASS 273 classes`. `compare.py` compares the new case table with the reference run in `evidence/reference`. A different compiler can lead to other branch counts in a run that is still valid.

Options of `verify.py`: `--plain` tests every plane of the arc-pair rule and so bypasses the test for redundant planes, `--portable` omits the machine-specific compiler flags, `--classes 68 93` runs a subset, and `--cxx` names another compiler.

## Result

All 273 classes close, with 127,123 end states, 17,067 line branchings and 694 coordinate splits. Eight runs on two machines and with three compilers gave the same case table in every field other than time and memory.

| Run | Machine | Compiler and options | Workers | Elapsed | CPU time |
| --- | --- | --- | ---: | ---: | ---: |
| Reference | A | GCC 13.3 | 2 | 170 s | 333 s |
| All planes | A | GCC 13.3, `--plain` | 2 | 268 s | 524 s |
| Second compiler | A | Clang 18.1 | 2 | 211 s | 411 s |
| Overflow checks | A | GCC 13.3 with `-fsanitize=undefined -fno-sanitize-recover=all` | 2 | 881 s | 1222 s |
| Four workers | B | GCC 14.2 | 4 | 233 s | 832 s |
| Six workers | B | GCC 14.2 | 6 | 184 s | 888 s |
| Repeat | B | GCC 14.2 | 4 | 263 s | 853 s |
| All planes, six classes | B | GCC 14.2, `--plain` | 2 | 37 s | 36 s |

Machine A is a cloud machine with two cores of an Intel Xeon at 2.30 GHz under Ubuntu 24.04. Machine B has an Intel Xeon Platinum 8573C under Debian. Other jobs ran on machine A during the run with overflow checks. The times include compilation.

The reference run is stored in `evidence/reference` with its console output. The case tables of the other runs are in `evidence/other-runs`. Those seven runs used an earlier `verify.py`, which also printed a quotient of wlo2's published timings and the measured CPU time. The quotient was removed. `check.cc`, `controls.cc`, `start.py` and `schedule.csv` are the same in all runs.

**On speed.** wlo2's class table lists 8,979,920 leaves and block times that sum to 827,990.5 seconds. Those figures come from a different program on other machines, and they add the elapsed times of blocks that can run side by side. They allow no statement about a speed-up factor, and this folder makes none.

## Further checks

- **All planes.** The run with `--plain` closes all 273 classes with the same case table. The result therefore does not depend on the test for redundant planes in section 4 of PROOF.md.
- **Overflow and memory.** The run with undefined-behaviour checks covers all classes. A run with address checks as well covered classes 7, 10, 68 and 93, which include the two slowest.
- **Random packings.** `tests/random_packings.cc` builds real packings of 6 to 25 disjoint squares in the container, pushes them into near contact and passes them to the update functions of `check.cc`. In 3,000 packings with about 790,000 checks, no true centre left its polygon and no such state was closed.
- **Planted errors.** The same test noticed four of five errors planted in copies of `check.cc`. The fifth, a chord depth that is too large, passes it, because random packings rarely put a square exactly at that threshold.
- **Chord depths.** All 64 chord depths and wall margins of `check.cc` agree with chord lengths computed directly with exact fractions.
- **Controls.** `python3 -IB audit.py` rebuilds the geometric constants with exact fractions, checks that a search without budget is reported as incomplete, runs one class under the undefined-behaviour sanitizer, checks that the cover fails when a mark is dropped and compares all case tables.

`python3 -IB tests/run_tests.py` repeats the three tests of `tests/`. Its output is in `tests/results.txt`.

## What the check relies on

- wlo2's exact check that every unit square in the container contains a mark. It runs again in every pass.
- wlo2's starting table. `start.py` checks each of its 2,112 polygons against wlo2's certificates with exact integers.
- The argument in PROOF.md, and the correctness of `check.cc` (619 lines) and `start.py` (145 lines).

## Limits

- This is a new argument with new code. It has had no independent review and no formal proof.
- It shares the marks, the cover check and the starting table with wlo2's proof. An error in those would affect both.
- It is not a replay of wlo2's trees and says nothing about the single leaves of his proof.
- The code was written with knowledge of wlo2's repository. It is not a blind replication.

## Credit

- The result s(31) = 6 and its first proof: wlo2.
- The 33 marks: Wolfram Bentz, [arXiv:1606.03746](https://arxiv.org/abs/1606.03746).
- The set-up with 273 classes, the cover check, the starting table and the band rule on chords: wlo2.
- The arc-pair rule: the geometry kernel of Mira Cult's 18-square proof, as stated and proved in wlo2's ENGINE_SPEC.md. No code of that kernel is used.
- Four input files of wlo2 are downloaded at run time and stay under his MIT licence. No code of others is stored in this folder.

SOURCES.md gives the details. GPT-6.3 Astra did the work.

## Files

- `PROOF.md`, `SOURCES.md`: the argument and the credit.
- `get_data.py`: downloads wlo2's input files into `data/`.
- `verify.py`: the full check. `check.cc`: the search. `start.py`: the check of the starting table. `controls.cc`: four controls. `schedule.csv`: search settings per class.
- `compare.py`, `audit.py`: comparison with the stored runs and extra controls.
- `evidence/`: the reference run and the case tables of seven other runs.
- `tests/`: the random-packing test, the planted errors and the check of the chord depths.
- `SHA256SUMS`: digests of the files in this folder.
