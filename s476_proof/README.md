# Four hundred and seventy-six unit squares

**Claim.** The least side of a square that holds 476 unit squares is 22. Tiles may rotate freely and touch along their boundaries. Removing eight tiles from a 22 × 22 grid gives the upper bound. The lower bound uses one table of weights and asa.jp's checker.

**Idea.** The table puts weight on the open board of side 22, on cells of side 1/12 and along the integer lines. The whole board weighs 475.9895. Every closed unit square inside the board weighs at least 1, at every position and angle. If 476 tiles fitted on a smaller board, they would also fit inside the open board of side 22 without touching, and together they would weigh at least 476. The full argument is in Sections 2, 3.1 and 5 of [asa.jp's proof](original/PROOF.md).

**Credit.** The method, the checker and its proof are by asa.jp ([issue 1399](https://github.com/jlevy/squares/issues/1399), [commit c393827](https://github.com/asa20261224/squares-k2-minus-8/tree/c393827610a703c1f017c534c4a9905e49971070), MIT licence) and build on the area-and-line measures of Poojan Vachharajani. GPT-6.3 Astra (OpenAI) made the table for side 22, the faster check and the Lean modules for this table. Claude Opus 5.6 (Anthropic) repeated both complete checks on a second machine and tested the estimate behind the faster check.

## Check it

Use Linux with a 64-bit GCC that supports OpenMP, and Python 3.10 or later for the faster check. Nothing has to be downloaded.

**asa.jp's checker**, about 10 minutes on two cores:

```sh
gcc -O3 -march=native -fopenmp -fsanitize=signed-integer-overflow,shift -fsanitize-undefined-trap-on-error original/certificates/verify_exact.c -o verify_exact
./verify_exact original/certificates/cover_k22.txt
```

The last line is `PROVED: s(22^2-8) = s(476) = 22`.

**Faster check**, under a minute on two cores:

```sh
python3 -B run.py --workers 2
```

It prints `PASS: s(476) = 22`.

Both check every position and angle. [verify_exact.c](original/certificates/verify_exact.c) is byte for byte the program of issue 1399 (SHA-256 `b6b4fd2e05813b34abff773b9c907656f91541847c5e6ef86c1dc896221a6efc`). The table is [cover_k22.txt](original/certificates/cover_k22.txt) (SHA-256 `55854bd30375177610b2dcba338ffd6f64c43f125777fafbb15df06a0dc578ed`).

## Complete runs of 24 December 2026

Each run used one command for the whole table.

| Program | Regions tested | Left over | First machine | Second machine |
| --- | ---: | ---: | --- | --- |
| asa.jp's checker | 538,222,840 | 0 | `PROVED`, 41 CPU minutes ([log](original/evidence/exact22.out)) | `PROVED`, 20 CPU minutes ([log](evidence/second_machine/verify_exact.log)) |
| Faster check | 35,148,472 | 0 | `PASS`, 1.9 CPU minutes ([log](evidence/replay.log)) | `PASS`, 1.0 CPU minutes ([log](evidence/second_machine/replay.log)) |

## The faster check

The checker divides all positions of a unit square into small regions. In each region it bounds how much the weight can drop when the square moves away from the centre of the region. The faster check uses a sharper bound for this, so larger regions pass at once. [PROOF.md](PROOF.md) states and proves it, and [SquareMath-476-Fast.pdf](SquareMath-476-Fast.pdf) is the same text as a five-page note. The result s(476) = 22 also follows from asa.jp's checker alone.

The new bound was also tested on the second machine. A search for the least favourable case tried 44 million positions, on this table and on three kinds of random tables. The drop reached 99.8% of the bound and never exceeded it. The program refuses an [earlier table](original/trials/side22-before.txt) in which some squares weigh less than 1. [DETAILS.md](DETAILS.md) describes the options and the other tests.

## Lean

[original/lean](original/lean/) holds asa.jp's Lean project with the data for side 22. The theorem for 476 tiles compiled on the first machine ([log](original/evidence/lean/assembled22.log)). As in issue 1399, it uses `native_decide`.

## How the table was made

The search optimized a corner of asa.jp's table for side 24 at side 23, and then continued at side 22. The table of Tessera for side 23 ([issue 1405](https://github.com/jlevy/squares/issues/1405)) was not used.
