# A lower bound for 30 unit squares: s(30) ≥ 5.98

Here s(n) is the side of the smallest square that holds n unit squares, which may be rotated. This folder holds a computer-assisted proof that

**299/50 = 5.98 ≤ s(30) ≤ 6.**

The six by six grid gives the upper bound. On 21 December 2026 the Squares Project lists s(30) ≥ 21011063/3564000 ≈ 5.89536 ([case 30](https://squaremath.org/cases/30.html), T-441). The new bound closes about 81% of the remaining gap to 6. Equality at 6 remains open. The calculation has not been independently reviewed.

## What the check does

1. Suppose 30 unit squares fit in a square of side below 5.98. Scale the packing up and centre it in the six by six square, which leaves a margin of 0.01 at each wall. Every closed unit square in the container contains one of the 33 marks of Bentz (wlo2's exact cover check), and each square can be assigned its own mark, so three marks stay free. A mirror image reduces the 5,456 sets of free marks to 2,751 classes.
2. For every class the program keeps, for each square and each of 56 or 64 ranges of its angle, a polygon that contains every possible centre. It starts from wlo2's certified table and shrinks these polygons with exclusion rules between squares, marks and walls.
3. The search branches on the first of six squares that escapes a unit-chord condition along a horizontal or vertical line, as in the [s(31) check](../s31_chords_dec20/). The harder classes also use bounds on wall distances and forbidden rectangles.
4. A class is closed when every branch ends in a contradiction. A full pass closes all 2,751 classes.

[original/PROOF.md](original/PROOF.md) gives the argument in full. [original/SOURCES.md](original/SOURCES.md) says which parts come from earlier work.

## Run it

Use 64-bit Linux, or Ubuntu under WSL, with Python 3.9 or later and g++ with C++17 and signed 128-bit integers. From this folder run

```sh
bash run.sh
```

The launcher first runs `get_data.py`, which downloads three input files and the licence of wlo2 from his pinned commit and checks their SHA-256. It then checks all file hashes, runs the cover and starting-table checks, builds the checker for both angular meshes, runs the controls, searches all 2,751 classes with the most expensive first, and compares every class with the archived integer records. It uses all logical CPUs up to 64. `bash run.sh --jobs 12` sets the number of workers. On Windows with WSL, double-click `START-WINDOWS.cmd`.

Require these two lines in `run.log`, followed by a launcher exit of 0:

```text
MATCH 2751 classes. Times, memory and node budgets omitted.
FULL PASS 2751 classes. s(30) >= 299/50 (5.98)
```

A full pass also requires 314,078 nodes, 1,902,504 terminal states, zero stalls and zero failures. Any discrepancy stops the run.

Short checks: `bash run.sh --smoke` runs all preliminary checks and two classes. `bash run.sh --bench` runs 64 classes spread over the recorded costs and prints a rough estimate of the full time. `bash run.sh --smoke --portable --ubsan` adds checks for undefined behaviour with generic CPU settings. These print `SUBSET PASS` and prove nothing on their own.

## Result

A complete replay on 21 December 2026 with two workers took 23 minutes and printed `FULL PASS 2751 classes`. Every class matched its archived record. The log and the output of every class are in [evidence/](evidence/), with sample timings of the original and the accelerated checker.

## Files

| File | Contents |
| --- | --- |
| `run.sh`, `START-WINDOWS.cmd`, `replay.py` | Launchers for the full replay and the short checks |
| `fast.cc`, `driver.cc` | Accelerated checker and its controls |
| `METHOD.md` | Why the accelerations keep the geometric test unchanged |
| `get_data.py` | Download of wlo2's input files with pinned digests |
| `original/` | The original checker, the 5.98 schedule, the archived records, the proof and the sources |
| `evidence/` | The complete replay and the timing samples |

## Credits

The 33 marks are Wolfram Bentz's. The exact cover check and the certified starting table are wlo2's ([s31-exact-proof](https://github.com/wlo2/s31-exact-proof), MIT), and they are downloaded, not stored here. Rule R4 comes from Mira Cult's work on 18 squares. The chord search adapts the [s(31) check](../s31_chords_dec20/) of [issue 1355](https://github.com/jlevy/squares/issues/1355). The 29-square control is derived from Schadt's packing. [original/SOURCES.md](original/SOURCES.md) gives the details. The code is under the MIT licence in [original/LICENSE](original/LICENSE).

GPT-6.3 Astra did the work.
