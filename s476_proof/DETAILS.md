# Faster verification of s(476) = 22

**For a fresh check of the entire covering claim, run Verify.cmd on Windows, or run `python3 -B run.py` on Linux.** The default launch rebuilds the C program and checks every region. There are no downloads or precompiled executables. The guide stores the choices of splits and tests. The program recomputes all numerical inequalities.

## Getting started

1. Extract the entire ZIP into an ordinary folder. Windows users can use a short path such as `C:\Proofs`.
2. Use Python 3.10 or later, including its standard lzma module, and a 64-bit GCC with OpenMP, signed `__int128`, signed overflow and shift traps. No pip packages are needed. Allow about 100 MB of temporary disk space. Temporary files are cleaned up automatically on normal exit.
3. On Windows double-click **Verify.cmd**. It uses the Python launcher or the `python` command. The new checker looks for `gcc` on PATH, then in `C:\msys64\ucrt64\bin` and `C:\msys64\mingw64\bin`. An MSYS2 UCRT64 installation with the GCC package is one option. Windows support is provided for testing. The measured runs used Linux x86-64 with GCC 14.2.0. If the Windows compiler lacks these features, an alternative is to run the Linux command under WSL with the required packages.
4. Look for eleven completed columns, the following two lines, final timing information and a successful exit. On a failure check the message above the prompt. Leave the overflow and shift traps enabled.

```text
roots 470448 splits 34759717 first 28010571 paired 7137901 outside 81693 open 0 minimum 7899
PASS: s(476) = 22
```

By default the launcher uses up to four workers. To limit CPU use, change the worker count. One worker verifies the same set of regions.

| Command from the extracted folder on Windows | Purpose |
| --- | --- |
| `py -3 -B run.py --workers 1` | Full guided check on one worker |
| `py -3 -B run.py --workers 4` | Full guided check on four workers |
| `py -3 -B run.py --search --workers 4` | Full check from scratch, independent of the guide file. Compare the rebuilt tree with its expected digest. |
| `py -3 -B run.py --tests` or `Tests.cmd` | Rejection tests and sample comparisons only |
| `py -3 -B run.py --quick` | Original short audit with Python only. It checks the mass, limiting cases and existing logs. |
| `py -3 -B run.py --original --workers 4` | Original all-position check. This slower route needs GCC on PATH. |

On Linux use `python3` in place of `py -3`. The message about `--full` from the short audit refers to the original `check.py` inside the original folder. For the faster check run `run.py` without flags. Both short modes are diagnostics. Choose the default, `--search` or `--original` for full coverage.

## What changed

The mass table in `original/certificates/cover_k22.txt` is byte-for-byte unchanged. The proof covers arbitrary rotations of each tile. A sharper estimate for how much area density can change along a moving edge allows much larger regions to pass. The search also chooses which variable to bisect. The guided run skips the search for these choices. See [the five-page note](SquareMath-476-Fast.pdf) and [the original proof](original/PROOF.md), especially section 5.

The improved estimate and implementation are research material for independent review. The original C checker, the corresponding earlier Lean work, the table and all the earlier evidence are retained in `original`. The two new C routes share `src/cover.h`. Agreement between them tests reproducibility. The Lean sources do not formalize the new estimate.

## Measured cost

| Run | Numerical evaluations | CPU seconds across workers | Elapsed seconds |
| --- | ---: | ---: | ---: |
| Original, eleven parts in earlier study | 538,222,840 | 2,267.64 | — |
| New search writing a guide | 69,908,189 | 259.26 | 82.55 |
| New guided check | 35,148,472 | 116.37 | 45.97 |
| New guided check, separate launch including setup | 35,148,472 | 120.78 | 52.91 |
| Repeat from a fresh extraction including setup | 35,148,472 | 148.71 | 73.95 |

The first three rows measure the checker. The last two include compilation, decompression of the guide and the Python driver. The extracted copy used 136.28 CPU seconds for the checker alone, or a factor of 16.6 compared with the first row. All new runs in the table used four workers on an AMD EPYC 9V74 Linux host. The original single-invocation repeat took 2,440.52 CPU seconds. The 19.5-fold ratio uses the faster original measurement and the new guided checker. Timings change with hardware, load and worker count. In a separate regeneration test under different load the new search took 318.86 CPU seconds for the checker and reproduced the identical tree.

Source hashes, timings and counters are in `evidence`. The files starting with `extracted` are from the fresh extraction test. The optional LaTeX source of the note needs two pdfLaTeX passes for table alignment. Relative paths beginning with `../dev` in the timing records refer to temporary build products from benchmarking. Running the Python launcher creates new temporary products. Reference data for the original checks are in `original/evidence`.

## How the replay works

The uncompressed guide is a 70,460,330-byte ASCII file with exactly one newline-terminated prefix tree for each of the 470,448 roots. The C program generates the roots from their indices. Each of `x`, `y` or `u` bisects the named interval and requires both children, lower half first. The terminal instructions `T` and `P` require a strictly positive first-order or paired-line bound respectively. The instruction `Q` requires a new symmetry exclusion. The checker rejects malformed trees, unproved leaves and extra data. A successful replay recomputes 35,148,472 positive bounds, checks 81,693 symmetry exclusions and leaves zero unresolved boxes. The smallest lower estimate is 7,899 ticks after the 16,384-tick safety allowance. Each tick is 1/(144 times 2^44).

The ten rejection tests include false exclusions, a false terminal, malformed trees and invalid tables. One altered line table preserves symmetry and stays under budget, yet fails a geometric check. The separate rational calculation confirms that failure. Another 280 comparisons sample 56 leaves. A further 198 compare all eight corners and the centre of one minimum-margin leaf per rule per column, including upright endpoints. The results are in `evidence/tests.log` and `evidence/tight.txt`.

## Direct build for reviewers

The following Bash commands bypass the Python driver. Use the same signed arithmetic conventions as the original GCC checker. The last four commands are optional and take additional time.

```bash
set -eu
export OMP_NUM_THREADS=4 OMP_WAIT_POLICY=PASSIVE
cert=original/certificates/cover_k22.txt
flags=(-O3 -march=native -fopenmp -fsanitize=signed-integer-overflow,shift -fsanitize-undefined-trap-on-error)
xz -dc guide.xz >guide.txt
gcc "${flags[@]}" src/replay.c -o replay
./replay "$cert" guide.txt
gcc "${flags[@]}" src/search.c -o search
./search "$cert" rebuilt.txt && cmp guide.txt rebuilt.txt
gcc -O2 -fopenmp -fsanitize=undefined -fsanitize-undefined-trap-on-error src/tight.c -o tight
./tight "$cert" guide.txt tight.txt && cmp evidence/tight.txt tight.txt
```

The SHA-256 digest of the uncompressed tree is `c00e35823dbbeff829bae74f90a85dbf21afacfa886564b2e7d5f5d617a1cc82`. The certificate digest is `55854bd30375177610b2dcba338ffd6f64c43f125777fafbb15df06a0dc578ed`. The root `SHA256SUMS` covers the distributed files except itself.

## Attribution

The method builds on Poojan Vachharajani's area-and-line measure approach. The original representation, integer checker and proof are by asa.jp, [issue 1399](https://github.com/jlevy/squares/issues/1399), [revision c393827](https://github.com/asa20261224/squares-k2-minus-8/tree/c393827610a703c1f017c534c4a9905e49971070), under the included MIT license. The 476 table and the acceleration were developed with OpenAI ChatGPT. See [the original README](original/README.md) for the table's derivation, earlier work and the original Lean route. No external acceptance or priority is claimed.
