# Raised lower bounds for 14 more numbers of unit squares

**Example.** 52 unit squares do not fit in a square with a side below 7.6328125. The best bound so far was 7.59788518. The best known packing has side 7.7072, so s(52) lies between 7.6328125 and 7.7072.

s(n) is the side of the smallest square that holds n unit squares, which may be turned freely and may touch. The table gives lower bounds for s(n). Each one makes the gap to the best known packing smaller. None of them determines s(n) for any of these n.

| n | Lower bound so far | New lower bound | Gain | Best known packing | Rows in the table | Source of the bound so far |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 52 | 7.59788518 | 7816/1024 = 7.6328125 | 0.0349 | 7.7072 | 2,168 | SquareMath list, Joost de Winter |
| 53 | 7.67612 | 7876/1024 = 7.69140625 | 0.0153 | 7.8229 | 1,074 | [issue 1523](https://github.com/jlevy/squares/issues/1523), Anthony Flowers |
| 54 | 7.73886132 | 7952/1024 = 7.765625 | 0.0268 | 7.8467 | 1,367 | [issue 1524](https://github.com/jlevy/squares/issues/1524), Anthony Flowers |
| 55 | 7.7890625 | 8008/1024 = 7.8203125 | 0.0312 | 7.9458 | 1,363 | [issue 1537](https://github.com/jlevy/squares/issues/1537), Manish Goregaokar |
| 56 | 7.8612148 | 8060/1024 = 7.87109375 | 0.0099 | 8 | 1,088 | SquareMath list, Joost de Winter |
| 57 | 7.91796875 | 8128/1024 = 7.9375 | 0.0195 | 8 | 1,517 | [issue 1526](https://github.com/jlevy/squares/issues/1526), Manish Goregaokar |
| 71 | 8.77930626 | 9024/1024 = 8.8125 | 0.0332 | 8.9441 | 1,834 | SquareMath list, Joost de Winter |
| 72 | 8.83300629 | 9076/1024 = 8.86328125 | 0.0303 | 8.9996 | 1,837 | SquareMath list, Joost de Winter |
| 73 | 8.89284678 | 9112/1024 = 8.8984375 | 0.0056 | 9 | 1,096 | SquareMath list, Joost de Winter |
| 74 | 8.9465 | 9172/1024 = 8.95703125 | 0.0105 | 9 | 1,337 | SquareMath list, Hakan Karakuş |
| 87 | 9.65955686 | 9916/1024 = 9.68359375 | 0.0240 | 9.8389 | 1,962 | SquareMath list, Joost de Winter |
| 101 | 10.35560906 | 10628/1024 = 10.37890625 | 0.0233 | 10.5356 | 1,742 | SquareMath list, Joost de Winter |
| 102 | 10.40785 | 10692/1024 = 10.44140625 | 0.0336 | 10.6059 | 2,146 | [lower_bounds_dec26_walls](../lower_bounds_dec26_walls/), Joost de Winter |
| 113 | 10.93266 | 11224/1024 = 10.9609375 | 0.0283 | 11 | 2,415 | [lower_bounds_dec26_walls](../lower_bounds_dec26_walls/), Joost de Winter |

"Lower bound so far" is the largest value found in SquareMath, its open issues up to number 1550 and the folders of this repository. "Best known packing" is the value in SquareMath on that day, rounded up. Where it is a whole number, it is the side of the grid.

## The argument

The argument is that of [s58_proof](../s58_proof/PROOF.md), with the side of the board in place of 8. Each table puts weight on selectors. Two squares that are apart never claim the same selector, and every tilted unit square in the board claims at least θ. The total weight is below n θ, so n squares do not fit.

The tables use positions that are multiples of 1/1024. [STEP6.md](STEP6.md) gives the part of the argument that changes because of this.

[verify.cpp](verify.cpp) is the program of [lower_bounds_jan01](../lower_bounds_jan01/), where its differences from the program of s58_proof are listed. One condition is added when a table is read: n is positive, the threshold is at most 2, and nothing follows it. Without this condition a table with a huge threshold could make a 64-bit number overflow. The review of [issue 1550](https://github.com/jlevy/squares/issues/1550) in SquareMath found this. The thresholds of these 14 tables are below 1, so none of them is affected.

## Check it

```sh
g++ -O3 -march=native -std=c++17 verify.cpp -o verify -lpthread
for n in 52 53 54 55 56 57 71 72 73 74 87 101 102 113; do ./verify tables/$n.dat tables/$n.tree 2; done
```

The last number is the number of threads. Each line that starts with `PROVED` states one bound. On 2 cores of a Linux cloud machine one check takes 12 to 43 seconds, and all 14 take about 6 to 7 minutes. No box failed.

## Other tests

* [tests/random_tiles.py](tests/random_tiles.py) places 25 squares at random per table, moves them towards a lower claim, and computes the claims with separate code. All 14 tables pass.
* [tests/boxes.cpp](tests/boxes.cpp) takes 300,000 random positions and looks for the box that contains each of them. It was run for 52 and 102. No position lies outside the boxes.

**Not done.** There is no Lean proof, and no person has reviewed the argument or the program yet.

**Credit.** Joost de Winter. Claude Opus 5.6 (Anthropic) did the work. The sources of the ideas are listed at the end of [PROOF.md](../s58_proof/PROOF.md): weights on directional selectors by Joost de Winter, Hakan Karakuş and Poojan Vachharajani. Manish Goregaokar used tables of this kind for sides that are not whole numbers, for 55 and 57 squares ([issue 1526](https://github.com/jlevy/squares/issues/1526), [issue 1537](https://github.com/jlevy/squares/issues/1537)). Anthony Flowers proved the earlier bounds for 53 and 54 squares ([issue 1523](https://github.com/jlevy/squares/issues/1523), [issue 1524](https://github.com/jlevy/squares/issues/1524)).
