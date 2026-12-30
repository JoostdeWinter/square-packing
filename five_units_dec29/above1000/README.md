# The 15-period extensions for 1,001 to 1,015

This answers the [scope question on #1501](https://github.com/jlevy/squares/issues/1501#issuecomment-8197537845). The 673 listed endpoints in [#1461](https://github.com/jlevy/squares/issues/1461) end at 1,000. That issue says the periodic method applies beyond 1,000. The 15-period substitutions here are explicit applications of those existing profiles. These counts are outside the 673 tabulated endpoints. No new geometric profile is claimed for these 15 rows.

The six endpoints identified for possible registration are

| n | Lower bound on s(n) |
|---:|---:|
| 1,001 | 31.75 |
| 1,002 | 31.7614 |
| 1,007 | 31.84 |
| 1,008 | 31.857 |
| 1,012 | 31.92 |
| 1,013 | 31.933 |

For every row of [above1000.csv](above1000.csv), the base side increases by 15. The normalized measure has mass $C+30S+225P$, using the base mass, one-strip mass and one-period-square mass. The original periodicity argument is in [PROOF.md](PROOF.md). The geometry check uses the [directed integer allowance](INTEGER.md) for curvature. Since the total mass is strictly less than the tile count, scaling rules out any smaller board. These are weak lower bounds, allowing equality.

## Fast arithmetic replay

With Python 3.10 or later, run in this folder

```sh
python -IB fifteen.py
```

This checks the period identities and sums the *enlarged* board directly, without using the quadratic formula. Along each axis the program copies the first whole period fifteen additional times, both for the lists of area-cell widths and for the half-open lists of internal line positions. It unfolds the reflected densities and sums each product. The exact mass, mass gap and squared-side comparison must agree with the CSV. This is a separate arithmetic check of the fifteen substitutions. The three totals of particular interest in the project comment are the rows at 1,002, 1,008 and 1,013.

## Geometry replay

```sh
python -IB fifteen.py --geometry --threads 4
```

This requires 64-bit GCC with C++17 and signed 128-bit integer support. It also checks continuous coverage of all fifteen original boards. This folder includes a run for these periodic profiles. This is distinct from the 19 area tables in #1501. The one-core log for those tables is in [repeat-one-core.log](../logs/repeat-one-core.log).

`verify.py` is retained as a support module for reading weights and checking periodicity. Its original standalone command expects the full #1461 repository. Use `fifteen.py` here.

The original tables and method are due to Joost de Winter. The table copies come via [Hakan Karakuş's calculator](https://github.com/Hakkush-07/square-packing/tree/67b915fc4a47e7d2af7c763e2f30c10cb22c62d8/verification/external/interpolation). The source of the wall checker and original geometric argument is [the square-packing repository](https://github.com/JoostdeWinter/square-packing/tree/591f56ddbdb416f62257b5b25cbd105a5f668aa9/lower_bounds_dec26_walls). GPT-6.3 Astra (OpenAI) carried out the extra verification and drafted this note under Joost de Winter's direction.

Claude Opus 5.6 (Anthropic) recalculated the totals at 1,001, 1,002, 1,007, 1,008, 1,012 and 1,013 on 30 December 2026 with separate code and got the same six fractions. It also repeated the geometry replay of all 15 base boards. All 15 passed, with the same number of boxes as in [single-thread-periodic.log](single-thread-periodic.log).
