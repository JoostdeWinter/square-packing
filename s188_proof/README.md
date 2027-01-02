# 188 unit squares need side 14

**Claim.** s(188) = 14. Here s(n) is the side of the smallest square that holds n unit squares, which may be turned freely and may touch.

The 14 × 14 grid has 196 cells. With eight cells left empty it holds 188 unit squares, so s(188) ≤ 14. This folder shows that 188 unit squares do not fit in a square with a side below 14.

The argument and the program are those of [s58_proof](../s58_proof/). Start with [PROOF.md](../s58_proof/PROOF.md) in that folder, and read 14 and 188 where it says 8 and 58. Only the table of weights and the list of boxes are new.

| n | k | Earlier lower bound | Rows in the table | Total weight M | Least claim θ | n θ |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 188 | 14 | 13.96228 ([issue 1461](https://github.com/jlevy/squares/issues/1461)) | 8,995 | 187.732904 | 0.998579572 | 187.732959 |

M is rounded up and n θ is rounded down. Every tilted unit square in the 14 × 14 board claims at least θ, and two squares that are apart never claim the same weight. So 188 squares would claim at least n θ, which is more than M.

## What is known now

**s(k² − 8) = k for every k ≥ 14.** The cases are:

| k | n | Source |
| ---: | ---: | --- |
| 14 | 188 | this folder |
| 15 | 217 | [s93_s217_proof](../s93_s217_proof/), Joost de Winter |
| 16 | 248 | [issue 1444](https://github.com/jlevy/squares/issues/1444), Poojan Vachharajani (Lean) |
| 17, 18 | 281, 316 | [issue 1447](https://github.com/jlevy/squares/issues/1447), Hakan Karakuş |
| 19 to 21 | 353, 392, 433 | [issue 1424](https://github.com/jlevy/squares/issues/1424), Hakan Karakuş |
| 22 | 476 | [issue 1416](https://github.com/jlevy/squares/issues/1416), Joost de Winter |
| 23 | 521 | [issue 1405](https://github.com/jlevy/squares/issues/1405), Tessera |
| 24 and more | 568, 617, … | [issue 1399](https://github.com/jlevy/squares/issues/1399), asa.jp (Lean) |

The case k = 13, which is 161 squares, was added on 2 January 2027. It is in [s161_proof](../s161_proof/). So the equality holds for every k ≥ 13.

## Check it

```sh
g++ -O3 -march=native -std=c++17 ../s58_proof/verify.cpp -o verify -lpthread
./verify data188.txt tree188.bin 2
```

The last number is the number of threads. The last line of the output is `PROVED: 188 unit squares do not fit in a square of side below 14`.

| Program | Machine | Threads | Boxes | Failed | Time |
| --- | --- | ---: | ---: | ---: | ---: |
| verify.cpp, g++ 13 | Linux cloud machine | 2 | 17,058,870 | 0 | 317 s |
| verify.cpp, clang | Linux cloud machine | 2 | 17,058,870 | 0 | 302 s |

One processor core needs about 10 minutes.

## Other tests

These tests use separate code for what a square claims, straight from the definition.

* [packings.py](../s58_proof/tests/packings.py) puts the best known packings of 177, 178 and 180 to 183 squares from SquareMath on the board. Every square claims more than the threshold, no two claims overlap, and the sums stay below the total weight. For 183 squares the sum is 183.930. The coordinates are not stored here. [packings_from_squaremath.py](tests/packings_from_squaremath.py) reads them from a copy of SquareMath.
* [random_tiles.py](../s58_proof/tests/random_tiles.py) places 60 squares at random and moves each one 40 small steps towards a lower claim. The least claim found is 1.000176.
* [boxes.cpp](../s58_proof/tests/boxes.cpp) tests the parts of the program. With 20,000 further directions no claim changes. 200,000 random positions all lie in one of the boxes. In 6,000 random boxes the bound is never above the claims at 120,000 positions. The check fails for each of 40 tables with one row left out, and for a threshold that is 0.0005 larger.

## Files

| File | Content |
| --- | --- |
| [data188.txt](data188.txt) | the table: positions, pieces, 14 numbers and a weight per row |
| [tree188.bin](tree188.bin) | how the boxes are divided |
| [tests](tests/) | reads the packings for the first test from a copy of SquareMath |
| [search](search/) | the programs that found the table and the boxes, not needed for the check |
| [SHA256SUMS](SHA256SUMS) | checksums of all other files |

**Not done.** There is no Lean proof, and no person has reviewed the argument yet.

**Credit.** Joost de Winter. Claude Opus 5.6 (Anthropic) did the work. The sources of the ideas are listed at the end of [PROOF.md](../s58_proof/PROOF.md): weights on directional selectors by Joost de Winter, Hakan Karakuş and Poojan Vachharajani. The packings in the test come from SquareMath.
