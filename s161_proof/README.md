# 161 unit squares need side 13

**Claim.** s(161) = 13. Here s(n) is the side of the smallest square that holds n unit squares, which may be turned freely and may touch.

The 13 × 13 grid has 169 cells. With eight cells left empty it holds 161 unit squares, so s(161) ≤ 13. This folder shows that 161 unit squares do not fit in a square with a side below 13.

The argument and the program are those of [s58_proof](../s58_proof/). Start with [PROOF.md](../s58_proof/PROOF.md) in that folder, and read 13 and 161 where it says 8 and 58. Only the table of weights and the list of boxes are new.

| n | k | Earlier lower bound | Rows in the table | Total weight M | Least claim θ | n θ |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 161 | 13 | 12.95477 ([issue 1461](https://github.com/jlevy/squares/issues/1461)) | 8,757 | 160.865715 | 0.999166229 | 160.865762 |

M is rounded up and n θ is rounded down. Every tilted unit square in the 13 × 13 board claims at least θ, and two squares that are apart never claim the same weight. So 161 squares would claim at least n θ, which is more than M.

## What is known now

**s(k² − 8) = k for every k ≥ 13.** The case k = 14, which is 188 squares, is in [s188_proof](../s188_proof/). Its README lists the sources of all cases from k = 15 on. They are results of Joost de Winter, Poojan Vachharajani, Hakan Karakuş, Tessera and asa.jp.

For k = 8 to 12 the numbers of squares are 56, 73, 92, 113 and 136. Whether these fit in squares with a side below 8, 9, 10, 11 and 12 is still open. For 41 squares a packing with a side below 7 is known, so the equality fails for k = 7.

## Check it

```sh
g++ -O3 -march=native -std=c++17 ../s58_proof/verify.cpp -o verify -lpthread
./verify data161.txt tree161.bin 2
```

The last number is the number of threads. The last line of the output is `PROVED: 161 unit squares do not fit in a square of side below 13`.

| Program | Machine | Threads | Boxes | Failed | Time |
| --- | --- | ---: | ---: | ---: | ---: |
| verify.cpp, g++ 13 | Linux cloud machine | 2 | 20,746,814 | 0 | 354 s |
| verify.cpp, clang | Linux cloud machine | 2 | 20,746,814 | 0 | 342 s |

One processor core needs about 12 minutes.

## Other tests

These tests use separate code for what a square claims, straight from the definition.

* [packings.py](../s58_proof/tests/packings.py) puts the best known packings of 152, 154, 155, 156 and 157 squares from SquareMath on the board. Every square claims more than the threshold, no two claims overlap, and the sums stay below the total weight. For 157 squares the sum is 157.807. The coordinates are not stored here. [packings_from_squaremath.py](tests/packings_from_squaremath.py) reads them from a copy of SquareMath.
* [random_tiles.py](../s58_proof/tests/random_tiles.py) places 60 squares at random and moves each one 40 small steps towards a lower claim. The least claim found is 1.000010.
* [boxes.cpp](../s58_proof/tests/boxes.cpp) tests the parts of the program. With 20,000 further directions no claim changes. 200,000 random positions all lie in one of the boxes. In 6,000 random boxes the bound is never above the claims at 120,000 positions. The check fails for each of 40 tables with one row left out, and for a threshold that is 0.0005 larger.

## Files

| File | Content |
| --- | --- |
| [data161.txt](data161.txt) | the table: positions, pieces, 14 numbers and a weight per row |
| [tree161.bin](tree161.bin) | how the boxes are divided |
| [tests](tests/) | reads the packings for the first test from a copy of SquareMath |
| [search](search/) | the programs that found the table and the boxes, not needed for the check |
| [SHA256SUMS](SHA256SUMS) | checksums of all other files |

**Not done.** There is no Lean proof, and no person has reviewed the argument yet.

**Credit.** Joost de Winter. Claude Opus 5.6 (Anthropic) did the work. The sources of the ideas are listed at the end of [PROOF.md](../s58_proof/PROOF.md): weights on directional selectors by Joost de Winter, Hakan Karakuş and Poojan Vachharajani. The packings in the test come from SquareMath.
