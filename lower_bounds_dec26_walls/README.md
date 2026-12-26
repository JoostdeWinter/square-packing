# 673 raised lower bounds between n = 102 and n = 1000

**26 December 2026** · Computer-assisted results for freely rotated unit squares

**Author:** Joost de Winter, independent researcher.

**Credit:** Claude Opus 5.6 (Anthropic) did the work under the direction of Joost de Winter.

Write s(n) for the least side of a square that holds n unit squares. This folder raises the lower bound on s(n) for 673 counts. The average gain is 0.025 in side length and the largest is 0.050, at n = 542. [bounds.csv](bounds.csv) lists every count with its earlier and its new bound.

| k | Open counts from k² to (k + 1)² | Number | Raised | Average gain | Largest gain |
|---:|---:|---:|---:|---:|---:|
| 10 | 101–113 | 13 | 12 | 0.0177 | 0.0265 (n = 109) |
| 11 | 122–136 | 15 | 15 | 0.0171 | 0.0268 (n = 132) |
| 12 | 145–161 | 17 | 17 | 0.0166 | 0.0280 (n = 153) |
| 13 | 170–188 | 19 | 19 | 0.0161 | 0.0373 (n = 186) |
| 14 | 197–217 | 21 | 21 | 0.0161 | 0.0368 (n = 216) |
| 15 | 226–247 | 22 | 19 | 0.0159 | 0.0323 (n = 245) |
| 16 | 257–280 | 24 | 23 | 0.0121 | 0.0309 (n = 277) |
| 17 | 290–315 | 26 | 21 | 0.0116 | 0.0311 (n = 312) |
| 18 | 325–352 | 28 | 26 | 0.0159 | 0.0262 (n = 346) |
| 19 | 362–391 | 30 | 28 | 0.0132 | 0.0230 (n = 385) |
| 20 | 401–432 | 32 | 29 | 0.0121 | 0.0203 (n = 429) |
| 21 | 442–475 | 34 | 32 | 0.0343 | 0.0465 (n = 469) |
| 22 | 485–520 | 36 | 35 | 0.0335 | 0.0500 (n = 499) |
| 23 | 530–567 | 38 | 36 | 0.0347 | 0.0503 (n = 542) |
| 24 | 577–616 | 40 | 37 | 0.0340 | 0.0473 (n = 593) |
| 25 | 626–667 | 42 | 39 | 0.0314 | 0.0454 (n = 643) |
| 26 | 677–720 | 44 | 42 | 0.0283 | 0.0422 (n = 695) |
| 27 | 730–775 | 46 | 44 | 0.0300 | 0.0407 (n = 755) |
| 28 | 785–832 | 48 | 46 | 0.0277 | 0.0456 (n = 789) |
| 29 | 842–891 | 50 | 47 | 0.0277 | 0.0440 (n = 859) |
| 30 | 901–952 | 52 | 49 | 0.0290 | 0.0418 (n = 906) |
| 31 | 962–1000 | 39 | 36 | 0.0279 | 0.0452 (n = 967) |

The earlier bounds are the best public values on 26 December 2026. They come from the Squares Project and its open issues, including the values that follow from neighbouring counts. The value of s(n) remains open for all 673 counts.

## Method

A weight is placed on a square board. Part of it is spread over small cells and part of it lies on lines. Every unit square in the board, at any position and angle, contains weight at least T. The total weight is less than nT. Hence n disjoint unit squares do not fit.

One weight pattern can serve many boards. Such a pattern is free near the corners, repeats with period 1 along the walls, and is constant deep inside the board. Putting in one more period gives a board that is one unit longer, and every unit square in it still contains weight at least T. A single check on a small board therefore gives a bound for every longer board with the same fractional part. 62 patterns of this kind give 513 of the bounds, and they also apply beyond n = 1000.

The other 160 counts lie between 102 and 411. Each has a board of its own, because the best pattern for a short board uses its whole width.

[PROOF.md](PROOF.md) gives the argument and explains the exact check.

## Checking the results

You need Python 3.10 or later and a C++17 compiler with 128-bit integers, such as g++. No other packages are needed.

```sh
python3 -B verify.py
```

This checks the file digests, the repeating patterns and the totals with exact integers, and then covers all positions and angles on 222 boards. A complete run took 14 minutes on two cores and 27 minutes of processor time. The program uses all cores. The run must end with `COMPLETE`.

| Command | What it does |
|---|---|
| `python3 -B verify.py --n 542` | Checks the board behind one count |
| `python3 -B verify.py --audit` | Checks files, patterns and totals only. The geometry is skipped. |
| `python3 -B tests/damage.py` | Confirms that damaged patterns are refused |
| `python3 -B tests/larger_board.py` | Optional. Builds a longer board from a pattern and checks it directly. |

## Files

- `bounds.csv` lists the results. `witness` is the side of the checked board and `m` is the number of added periods, so the new bound is their sum.
- `witnesses/` holds one text file for each checked board. PROOF.md describes the format.
- `src/check.cpp` is the program for the geometry.
- `tests/probe.cpp` compares the bounds of this program with the true weight in random squares.

## Sources

- The estimates for the lines and the structure of the program come from [lower_bounds_dec22_lines](../lower_bounds_dec22_lines/) ([issue 1454](https://github.com/jlevy/squares/issues/1454)) and [lower_bounds_dec18](../lower_bounds_dec18/) ([issue 1325](https://github.com/jlevy/squares/issues/1325)).
- Extending a pattern by whole periods comes from [lower_bounds_dec16](../lower_bounds_dec16/) ([issue 1290](https://github.com/jlevy/squares/issues/1290)). Poojan Vachharajani suggested periodic sections in [issue 1261](https://github.com/jlevy/squares/issues/1261).
- The use of weighted sets for these bounds builds on Hiroaki Hosono, Hakan Karakuş and the contributors named on the Squares Project.

The search used floating-point arithmetic. It has no role in the proof.
