# Fourteen strict lower bounds for unit-square packing

Research draft by Joost de Winter, 20 December 2026. All tests are local. The mathematical arguments still need independent review. There is no new claim of an exact optimum.

Read **SquareMath-Eight-Deletions.pdf** for the statement, methods and proofs. Its TeX source is included. **bounds.csv** gives every new endpoint, both comparisons, exact gains and areas. **eight.csv** identifies the premises for the combined eight-deletion bound. **Issue.md** is the text of the issue.

The main question is how much a board can shrink after eight squares are removed. Write s(n) for the least containing side for n freely rotated unit squares. Combining the cited submissions with the present results gives

$$
0\le k-s(k^2-8)<0.95/k\quad(k\ge10).
$$

For eight deletions the empty area exceeds 6.1 for k at least 10, 49/8 for k at least 29 and 25/4 for k at least 31. With nine deletions it exceeds 11/2 for k at least 32. The proof of the five largest new endpoints and the infinite range depends on Poojan Vachharajani's side-23 calculation and its periodic extension. The other nine new endpoints stand independently of that calculation.

## Fast replay of everything

`verify.py` checks all 14 bounds with faster programs. Run it from this folder after `python3 -B get_base.py`. It needs g++ with C++17, and for `--all` also NumPy on Linux.

```sh
python3 -B verify.py
python3 -B verify.py --all --cross
```

The first command checks the tables, the file digests, the contraction arithmetic and the continuous geometry for the nine direct bounds. It uses the side-23 result of #1331 as cited. The second command also runs the second geometry program for 316 and a fresh side-23 computation. Add `--n 188` or `--n 112 316 953` to check selected endpoints, `--reference` for the side-23 computation alone, `--jobs 2` to limit the workers, `--portable` to omit `-march=native` and `--sanitize` to add undefined-behavior checks. Only a final COMPLETE line means that the selected checks passed. FAST.md explains what the faster programs change and what they recompute. On a second Linux machine with two workers the second command took about 6 minutes, and every result line agreed with `receipts/fast.log`. Its output is `receipts/fast-second.log`.

The sections below give the original commands.

## Quick arithmetic checks

Run these commands from this folder with Python 3.10 or later. Keep assertions enabled. These commands use the standard library. The first downloads Poojan Vachharajani's reference files from his pinned commit into `base/` and checks their SHA-256. The others audit file integrity, the tables, integer grid construction, saved receipts, center groups and exact contraction arithmetic. They skip geometric coverage.

```sh
python3 -B get_base.py
python3 -B verify_files.py
python3 -B tables.py
python3 -B area/rebuild.py
python3 -B area/replay.py --audit
python3 -B check316.py --budget
python3 -B contraction.py
python3 -B from_literal.py
```

The two contraction programs read separate representations of the source board. The first uses the JSON file and a deliberately weakened line integral of 31 at k = 29. The second decodes the integer literals in the Lean data file and uses the full integral. This accounts for its slightly larger margins. Neither program checks Lean proofs. Optional numerical diagnostics in `controls.py` test specific geometric estimates on a finite sample. These samples have no role in the deductions.

## Recompute geometric coverage

The following three commands require a C++17 compiler with signed 128-bit integers. The tested platform is 64-bit Linux with GCC. The first command checks all eight smaller boards from their density arrays. Add `--n 188` to select one or `--sanitize --native` to run with undefined-behavior checks and native optimizations. Each line command runs 24 parts using up to the requested number of workers.

```sh
python3 -B area/replay.py --jobs 4
python3 -B check316.py --jobs 4
python3 -B check316.py --cross --jobs 4
```

For the five larger results also run the reference computation in a fresh directory. It requires Bash, GNU tools, NumPy, GCC and its undefined-behavior sanitizer. This is the original computation from [#1331](https://github.com/jlevy/squares/issues/1331). The directory named `fresh` must be new.

```sh
cd base
mkdir fresh && tar -xzf FAMILY66P_c22518d8f2f4b052.tar.gz -C fresh && bash fresh/work/r63_astra/all_replay.sh
```

Read `base/REPLAY.md` for the expected final line. The proof uses the family transfer in Section 3 of `base/PROOF.md`. This written step and the new geometric deductions in the manuscript require human review. The computations here do not include a Lean build. The previously submitted finite premises of `eight.csv` are cited, with only their numerical consequences checked here.

## What passed locally

| Computation | Result |
| --- | --- |
| Eight smaller boards | All 672 angular roots passed with no allowance for deficits. A second run with undefined-behavior checks also passed. |
| 316, main checker | 60,543 regions and 19,935,078 nodes |
| 316, other checker | 337,242 regions and 86,656,834 nodes |
| 316, budget | 469 cells in 183 weighted groups per quadrant. The positive margin is 10,993.2 ticks. |
| Five larger boards | Both exact evaluations passed for each board. |
| Reference board | The archived source replay passed for all rotations, including the total budget. |

The area proofs took about 63 seconds with six workers here. The line runs used about 136 and 1,697 CPU seconds. The reference replay used 17 minutes elapsed and about 89 CPU minutes. Hardware and compiler choices change timings. Detailed outputs are under `receipts/`. The second line run records each nonoverlapping part. Its compiled source, data and thresholds agree byte for byte with the inputs in the driver. Its different partitions test the implementation while retaining the same interpolation lemma.

## Faster replays of the original programs

The folder `rerun/` holds faster versions of the two longest original commands. Run them from this folder after `get_base.py`.

```sh
python3 -B rerun/cross_fast.py --jobs 2
bash rerun/reference_fast.sh
```

`cross_fast.py` runs `check316.py --cross` with the same compiler flags and assertions and starts the largest parts first. `reference_fast.sh` checks the archived sources, then builds the positive-range checkers with `-O3 -march=native` and without the undefined-behavior checks. Every checker output is still compared byte for byte with the archived receipts. On 20 December 2026 all geometry commands above and both faster replays passed on a second Linux machine with two cores. The second line checker took about 6 minutes and the reference replay about 7.5 minutes. Every result line agreed with `receipts/cross.log` and `receipts/reference.log`. The new outputs are `receipts/cross-fast.log` and `receipts/reference-fast.log`.

## Dependencies and credits

- Joost de Winter's [#1290](https://github.com/jlevy/squares/issues/1290) and [16 December table](https://github.com/JoostdeWinter/square-packing/blob/d5599d1b2fa11a9822f7080ba0c8d97c9d7aa78b/lower_bounds_dec16/best.csv) give the public comparisons for 891, 892, 952 and 953. [#1325](https://github.com/jlevy/squares/issues/1325) gives the smaller boards. [#1330](https://github.com/jlevy/squares/issues/1330) gives 316 and 833. The other eight-deletion premises use the latter two submissions. The comparison is limited to the submissions and local results identified here. It makes no claim to historical priority.
- Earlier unpublished drafts give 17.974963 for 316 (SquareMath-Compensation), 29.96772 for 892, 30.93872 for 952 and 30.97000 for 953 (SquareMath-Nonuniform). The new calculations improve those values too.
- The area checker and input grids build on Joost de Winter, Hakan Karakuş and Hiroaki Hosono. See `area/SOURCES.md` and `area/PROOF.md`.
- The line array at 316 comes from the earlier compensation draft. This version increases the target to 1,000,000,800 ticks, changes the regional allowances and pays them by a weighted cover of mutually incompatible center cells. [Karakuş's perturbation in #1333](https://github.com/jlevy/squares/issues/1333) handles aligned tiles. The two checkers adapt de Winter's December 18 sources and [Karakuş's second checker](https://github.com/Hakkush-07/square-packing/blob/a0a6adbc963ba07b7c18cc302a6dae1e37911ae8/verification/external/six-deletions/nine/cross.cpp). See `line/Lines.md` for the interpolation and the changed slope grid. Inherited source comments describing old drivers and selector modes refer to the earlier releases. Use `check316.py` for this proof.
- [Poojan Vachharajani's family source](https://github.com/pj-mathematician/square-packing-proofs/tree/e544dcb0c1961ddb24a6e4e19b081b34cacaec2d/k2minus7-family) supplies the reference proof, data and computational archive. `get_base.py` downloads them into `base/`. The new argument adjusts the orientation in the inverse image of a tile. It then recovers a lower bound for unused line mass from chord lengths and their midpoints.
- Original licenses and inherited notices are under `credits/`. Vachharajani's license is in his repository. Paths in historical notices refer to their source releases.

GPT-6.3 Astra did the work.
