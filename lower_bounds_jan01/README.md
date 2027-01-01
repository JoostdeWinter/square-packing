# Raised lower bounds for 15 numbers of unit squares

**Example.** 65 unit squares do not fit in a square with a side below 8.4453125. The best bound so far was 8.4235007. The best known packing has side 8.5355, so the smallest side for 65 squares lies between these numbers.

s(n) is the side of the smallest square that holds n unit squares, which may be turned freely and may touch. The table gives lower bounds for s(n). They make the gap to the best known packing smaller. They do not determine s(n) for any of these n.

| n | Lower bound so far | New lower bound | Gain | Best known packing | Rows in the table |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 37 | 6.5003172 | 6688/1024 = 6.5312500 | 0.0309 | 6.5986 | 774 |
| 39 | 6.6638619 | 6840/1024 = 6.6796875 | 0.0158 | 6.8107 | 781 |
| 50 | 7.4375955 | 7656/1024 = 7.4765625 | 0.0390 | 7.5714 | 1,323 |
| 51 | 7.5286402 | 7740/1024 = 7.5585938 | 0.0300 | 7.6904 | 1,995 |
| 65 | 8.4235007 | 8648/1024 = 8.4453125 | 0.0218 | 8.5355 | 1,188 |
| 66 | 8.4868579 | 8712/1024 = 8.5078125 | 0.0210 | 8.6569 | 1,477 |
| 67 | 8.5469004 | 8780/1024 = 8.5742188 | 0.0273 | 8.7071 | 1,516 |
| 68 | 8.6082162 | 8836/1024 = 8.6289062 | 0.0207 | 8.7988 | 1,562 |
| 69 | 8.6637175 | 8904/1024 = 8.6953125 | 0.0316 | 8.8272 | 2,282 |
| 70 | 8.7204140 | 8960/1024 = 8.7500000 | 0.0296 | 8.8810 | 1,988 |
| 82 | 9.3875449 | 9632/1024 = 9.4062500 | 0.0187 | 9.5355 | 1,789 |
| 83 | 9.4406568 | 9700/1024 = 9.4726562 | 0.0320 | 9.6348 | 2,130 |
| 84 | 9.4963513 | 9752/1024 = 9.5234375 | 0.0271 | 9.6979 | 1,379 |
| 85 | 9.5477675 | 9808/1024 = 9.5781250 | 0.0304 | 9.7426 | 2,620 |
| 86 | 9.6026906 | 9864/1024 = 9.6328125 | 0.0301 | 9.8205 | 2,919 |

"Lower bound so far" and "Best known packing" are the values in SquareMath on 1 January 2027.

## The argument

The argument is that of [s58_proof](../s58_proof/PROOF.md), with the side of the board in place of 8. Each table puts weight on selectors. Two squares that are apart never claim the same selector, and every tilted unit square in the board claims at least θ. The total weight is below n θ, so n squares do not fit.

[verify.cpp](verify.cpp) is the program of s58_proof with three changes:

* The side of the board is a fraction with denominator 1024. In s58_proof it is a whole number.
* The boxes at the start follow the lines of the table more closely, because these lines lie closer together. The ranges of slopes are shorter.
* The unit of the sums is 2⁻⁵⁰ in place of 2⁻⁵², so that heavier tables fit.

## Check it

```sh
g++ -O3 -march=native -std=c++17 verify.cpp -o verify -lpthread
for n in 37 39 50 51 65 66 67 68 69 70 82 83 84 85 86; do ./verify tables/$n.dat tables/$n.tree 2; done
```

The last number is the number of threads. Each line that starts with `PROVED` states one bound. On 2 cores of a Linux cloud machine one check takes 4 to 20 seconds, and all 15 take about 3 minutes. No box failed.

## Other tests

* [tests/random_tiles.py](tests/random_tiles.py) places squares at random, moves them towards a lower claim, and computes the claims with separate code. All 15 tables pass, 37 with 250 squares and the others with 25 squares each.
* [tests/boxes.cpp](tests/boxes.cpp) takes 300,000 random positions and looks for the box that contains each of them. It was run for 37 and 86. No position lies outside the boxes.

**Not done.** There is no Lean proof, and no person has reviewed the argument or the changed program yet.

**Credit.** Joost de Winter. Claude Opus 5.6 (Anthropic) did the work. The sources of the ideas are listed at the end of [PROOF.md](../s58_proof/PROOF.md): weights on directional selectors by Joost de Winter, Hakan Karakuş and Poojan Vachharajani. Manish Goregaokar used tables of this kind for sides that are not whole numbers, for 55 and 57 squares ([issue 1526](https://github.com/jlevy/squares/issues/1526), [issue 1537](https://github.com/jlevy/squares/issues/1537)).
