# A second program checks the table for 58 squares

The proof that 58 unit squares need a box of side 8 rests on a table of 843 rows. A computer has to check that every tilted unit square, at every position in the box, claims at least 0.998015276 of the weight in that table. In the folder above, [verify.cpp](../verify.cpp) does this. Here a program by **Manish Goregaokar** does it again.

He wrote it in Rust for his own result on 57 squares, in [Manishearth/agentic-math](https://github.com/Manishearth/agentic-math/tree/28c6d3c7f0f28f16fb181078a300288c382da24d/squares/rust/selector-verify) ([issue 1526](https://github.com/jlevy/squares/issues/1526)). His program uses the method of [PROOF.md](../PROOF.md) with its own code. It divides the positions and angles into boxes by itself and does not read `tree58.bin`.

**Result.** The program accepts the table: `VERIFIED — s(58) >= 8/1 (8.000000000000) holds with 0 uncovered boxes`.

| Run of 31 December 2026, Linux cloud machine, 2 threads | Boxes | Not covered | Time | Log |
|---|---:|---:|---:|---|
| 57 squares, his own table, with the new unit of length | 726,223 | 0 | 207 s | [run57.log](run57.log) |
| 58 squares | 1,112,426 | 0 | 433 s | [run58.log](run58.log) |
| 58 squares with the threshold raised to 1.001, which must fail | 406,185 | 64 | 202 s | [control58.log](control58.log) |

The first run gives the same number of boxes as he reports for his unchanged program.

## Two changes to his program

1. **Unit of length.** His program counts in units of 2⁻⁴⁰. The positions in the table for 58 are multiples of 1/20, which is not a whole number of such units. The unit is now 1/(5 · 2⁴⁰), so these positions are exact.
2. **Small angles next to a wall.** For slopes t up to 1/128, his program starts at a straight line just below R(t), the smallest distance from the center of a tilted square to a wall. For the table of 58 that line lies too far below R(t). The 155 pairs of starting boxes next to a wall are now divided into 8 ranges of t. In the first range the line comes from his own formula, 1/2 + (1/2 − 65b/256)t, with b the end of that range. In the other ranges it is the chord of R(t) that he uses for larger slopes. Both lines stay below R(t), so every possible position remains covered. The change is in [tight-wall.patch](tight-wall.patch).

## Run it

    git clone https://github.com/Manishearth/agentic-math
    git -C agentic-math checkout 28c6d3c7f0f28f16fb181078a300288c382da24d
    bash replay.sh /full/path/to/agentic-math 4

The last number is the number of threads. The script needs Bash, Node, Python 3, patch and Rust. It converts the table with [convert.cjs](convert.cjs), changes a temporary copy of his program, and does the three runs. [probes.cjs](probes.cjs) calculates the claim of a single square in exact fractions. It confirms that the threshold 1.001 is too high.

## What this shows

Two programs by different authors now accept the same table. They share the method, so this check says nothing about an error in the argument of PROOF.md itself.

**Credit.** The Rust program is by Manish Goregaokar, with AI assistance as described in his [ATTRIBUTIONS.md](https://github.com/Manishearth/agentic-math/blob/28c6d3c7f0f28f16fb181078a300288c382da24d/ATTRIBUTIONS.md), under the [Apache License 2.0](LICENSE-Goregaokar-Apache-2.0.txt). GPT-6.3 Astra (OpenAI) made the conversion, the two changes and the script, under the direction of Joost de Winter. Claude Opus 5.6 (Anthropic) checked the changes and did the runs in the table.
