# Improved lower bounds for packing unit squares: 94 counts between 325 and 733

**Results.** Compared with the public state on 19 December 2026 (issues #1290, #1325 and #1330 of the Squares Project), this folder raises the lower bound on $s(n)$ for 94 counts between 325 and 733.

- 89 area certificates give strict bounds for the counts 325–350, 362–390, 401–431, 455, 628 and 731.
- One line certificate gives $s(351) > 18.898$.
- Removing squares carries four of these bounds to 456, 629, 732 and 733.
- Six bounds of #1330 (352, 353, 391, 392, 432 and 433) become strict at the same decimals.

The 90 direct increases range from 0.0164 to 0.0510, with median 0.0273. [Public-comparison.csv](Public-comparison.csv) lists every count with its earlier public bound.

The text below calls 57 area certificates new and 32 earlier. The 32 earlier ones and the line certificate for 351 come from working archives that had stayed unpublished, so all 90 direct results appear here for the first time. The columns named previous endpoint below compare with those working archives. GPT-6.3 Astra did the work.

Let $s(n)$ denote the least side of a square containing $n$ unit squares. The tiles can rotate independently and touch along their boundaries. The 57 new certificates exclude their stated endpoints. Three further counts improve by monotonicity. The largest direct increase is **0.0509992 at 628** and the median among the direct results is 0.026772056. There are 18 increases of at least 0.03. These are computer-assisted proofs awaiting independent review.

## Changes on 20 December 2026

Two small changes follow the review of issue #1344 by the Squares Project. Every bound, margin, root count and maximum depth stays the same.

**Segment order.** `lines/check.cpp` and `lines/original.cpp` now sort the segments of each row by left end and then by right end. No two segments of a row share both ends, so the order is the same on every C++ standard library. The earlier sort used the left end only. The seven files in `lines/logs` come from a rerun with the new order on Linux with g++ 13.3. The visit counts moved slightly:

| n | Visits before | Visits now | Change |
|---:|---:|---:|---:|
| 351 | 8,762,855 | 8,762,875 | +20 |
| 352 | 4,621,495 | 4,621,561 | +66 |
| 353 | 17,384,383 | 17,384,371 | -12 |
| 391 | 5,107,293 | 5,107,301 | +8 |
| 392 | 21,481,414 | 21,481,422 | +8 |
| 432 | 7,170,470 | 7,170,402 | -68 |
| 433 | 23,002,599 | 23,002,615 | +16 |

The transcripts in `measurements` and `benchmark` are kept as recorded before this change.

**Removal results.** `replay.py` now also prints the line for 456, which follows from the certificate for 455. It reads the removal results from [Public-comparison.csv](Public-comparison.csv).

## Fast verification, version 2

**All 60 improvements passed in 3 min 9 s on eight workers** using **0.400 CPU-hours**. The first fast verifier took 6 min 50 s and 0.798 CPU-hours on the same host. Both replayed all 4,788 angular intervals. The package contains 57 direct certificates and three implications by deletion.

Extract the ZIP. On Windows, with Python 3.10+ and a 64-bit MinGW g++ on the search path, double-click **Check-New.cmd**. On Linux, run

```sh
python3 -B replay.py --new --jobs 8
```

| Command | Scope |
| --- | --- |
| `python3 -B replay.py --n 731 --jobs 8` | Verify the direct lower bound at 731 |
| `python3 -B replay.py --new --jobs 8` | Verify the 60 improvements |
| `python3 -B replay.py --jobs 8` | Verify all 89 area and seven line proofs, plus the interval arithmetic |
| `python3 -B replay.py --audit` | Check hashes, budgets, reference receipts and interval arithmetic |
| `python3 -B audit_v2.py` | Independently reconstruct the 89 schedules and check the archived v2 receipts |
| `python3 -B check_v2.py` | Test the new area estimates by rational polygon clipping |

Look for **COMPLETE** after a geometric run. The two audits and the clipping tests are separate from geometric coverage. Use `--logs fresh` to write fresh area receipts to a new directory. Use `--portable` to omit the local CPU flag, `--cxx clang++` to select Clang or `--sanitize` to enable undefined-behavior checks on a supported platform. Linux reports CPU and elapsed times. Windows reports elapsed time. The Windows launcher is untested.

The [proof supplement](V2.md) describes the new bounds for near-axis cuts and square corners. It also shows how each permitted shortfall is fully paid for in advance. The [timings](TIMES.md) link the run transcripts and measurements. The original weights, sides and per-board angular depths are unchanged. The claims await independent review.

For comparison, `fast.py` reproduces the first fast verifier and `verify.py` runs the original traversal. The earlier references [FAST.md](FAST.md) and [BENCHMARK.md](BENCHMARK.md) document version 1. The 180 older facts from #1325 and the three cited equalities remain external premises of the interval statements. None is needed for the 57 direct proofs.


## The interval for 731 squares

The new lower bound and the [upper bound accepted in #1332](https://github.com/jlevy/squares/issues/1332#issuecomment-7870015619) give

$$
27.145 < s(731) \le 27.523850947699.
$$

The lower proof is local and awaits independent review. The upper endpoint uses the separately published packing. For sides strictly above 27.1321103 and at most 27.145, the new proof lowers the previous capacity limit from 733 to 730. It also excludes both 732 and 733 at the same endpoint.

## Two complete intervals

For every integer $n$ in $362\ldots393$ or $401\ldots434$,

$$
s(n)^2-n>6.12654081.
$$

This covers 66 counts. At $n=406$ the bound is strict because the certificate excludes the side $20.3009$ itself. As an example, a square of side 20.3 holds at most 405 unit squares. The table gives the smallest value of $L^2-n$ computed from listed lower endpoints $L$ in each interval.

| Interval | Count | New area certificates | Prior area certificates | Line certificates | Cited equality | Smallest $L^2-n$ | Where |
| --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| 362–393 | 32 | 26 | 3 | 2 | $s(393)=20$ | 6.12693284 | 389 |
| 401–434 | 34 | 29 | 2 | 2 | $s(434)=21$ | 6.12654081 | 406 |

The prior area certificates used here are at 371, 373, 374, 407 and 414. The four supporting line proofs give strict inequalities at the decimals already listed in [#1330](https://github.com/jlevy/squares/issues/1330). The two equalities follow from that issue and [#1331](https://github.com/jlevy/squares/issues/1331). These eleven entries are excluded from the count of new endpoints. The direct proofs for 628 and 731 lie outside the two intervals.

Adding the previous interval 325–354 and the 180 earlier entries in [#1325](https://github.com/jlevy/squares/issues/1325) gives **276 counts** with

$$
s(n)^2 > n + \frac{49}{8}
\qquad (9\le k\le20,\ k^2<n\le(k+1)^2-7).
$$

The twelve intervals have gaps near perfect squares. The minimum listed difference is 6.1251737624187241 at 104. See [all 276 entries](intervals.csv) for every count and source.

## 60 improved counts including consequences of monotonicity

Removing tiles preserves feasibility. Therefore $s(m)\ge s(n)$ whenever $m\ge n$. Applying this implication to the 57 direct certificates yields the following additional results without a separate geometric search.

| Count | Previous endpoint | Strict lower bound | Increase | Certificate used |
| ---: | ---: | ---: | ---: | ---: |
| 629 | 25.147641351 | > 25.174 | 0.026358649 | 628 |
| 732 | 27.122168 | > 27.145 | 0.022832 | 731 |
| 733 | 27.1321103 | > 27.145 | 0.0128897 | 731 |

[improvements.csv](improvements.csv) gives the best result per count. It separates the direct and derived inequalities.

## How many tiles can still fit?

Write $N(L)$ for the maximum number of unit squares in a square of side $L$. If $s(n)>U$, then $N(L)\le n-1$ for every $L\le U$. At 27 of the 55 direct endpoints in the two intervals, this improves the earlier table’s capacity bound by two. For instance, for $20.417168772<L\le20.4264$, the earlier bound was 412. The certificate for 411 proves $N(L)\le410$.

[capacity.csv](capacity.csv) gives an interval of side lengths for each comparison. The left endpoint is excluded and the right endpoint is included. Each row compares two upper bounds on capacity. Neither column implies that the indicated number of squares can be packed.

## Direct improvements

The baseline is [#1290](https://github.com/jlevy/squares/issues/1290) with the stronger earlier local endpoints at 372, 389, 390, 408, 430 and 431. Removing one tile carries the lower bound 19.422 at 371 forward to 372, and 20.327 at 407 forward to 408. The increase is in the side length. It measures the change in the certified lower bound. No claim of optimality is made for these rows.

| n | Previous endpoint | Strict lower bound | Increase | New endpoint squared minus n |
| ---: | ---: | ---: | ---: | ---: |
| 362 | 19.152028 | > 19.1867 | 0.034672 | 6.12945689 |
| 363 | 19.18577728 | > 19.2127 | 0.02692272 | 6.12784129 |
| 364 | 19.21646367 | > 19.2387 | 0.02223633 | 6.12757769 |
| 365 | 19.24389374 | > 19.2647 | 0.02080626 | 6.12866609 |
| 366 | 19.26946655 | > 19.2906 | 0.02113345 | 6.12724836 |
| 367 | 19.283531987 | > 19.3197 | 0.036168013 | 6.25080809 |
| 368 | 19.310795786 | > 19.3455 | 0.034704214 | 6.24837025 |
| 369 | 19.336836805 | > 19.3714 | 0.034563195 | 6.25113796 |
| 370 | 19.359194156 | > 19.3972 | 0.038005844 | 6.25136784 |
| 372 | 19.422 | > 19.4486 | 0.0266 | 6.24804196 |
| 375 | 19.507471145876 | > 19.5256 | 0.018128854124 | 6.24905536 |
| 376 | 19.520100929 | > 19.5512 | 0.031099071 | 6.24942144 |
| 377 | 19.54705881 | > 19.5768 | 0.02974119 | 6.25109824 |
| 378 | 19.572149917 | > 19.6023 | 0.030150083 | 6.25016529 |
| 379 | 19.599132441 | > 19.6278 | 0.028667559 | 6.25053284 |
| 380 | 19.625463711 | > 19.6532 | 0.027736289 | 6.24827024 |
| 381 | 19.650459466 | > 19.6787 | 0.028240534 | 6.25123369 |
| 382 | 19.682487483 | > 19.7041 | 0.021612517 | 6.25155681 |
| 383 | 19.702346586 | > 19.7294 | 0.027053414 | 6.24922436 |
| 384 | 19.729699747 | > 19.7547 | 0.025000253 | 6.24817209 |
| 385 | 19.75689306 | > 19.777 | 0.02010694 | 6.129729 |
| 386 | 19.780481925 | > 19.8022 | 0.021718075 | 6.12712484 |
| 387 | 19.806165672 | > 19.8275 | 0.021334328 | 6.12975625 |
| 388 | 19.825592733 | > 19.8527 | 0.027107267 | 6.12969729 |
| 389 | 19.864 | > 19.8778 | 0.0138 | 6.12693284 |
| 390 | 19.9 | > 19.903 | 0.003 | 6.129409 |
| 401 | 20.14251929 | > 20.1774 | 0.03488071 | 6.12747076 |
| 402 | 20.17468451 | > 20.2022 | 0.02751549 | 6.12888484 |
| 403 | 20.20334734 | > 20.2269 | 0.02355266 | 6.12748361 |
| 404 | 20.23013803 | > 20.2516 | 0.02146197 | 6.12730256 |
| 405 | 20.25458647 | > 20.2763 | 0.02171353 | 6.12834169 |
| 406 | 20.267429282 | > 20.3009 | 0.033470718 | 6.12654081 |
| 408 | 20.327 | > 20.3528 | 0.0258 | 6.23646784 |
| 409 | 20.343555205 | > 20.3774 | 0.033844795 | 6.23843076 |
| 410 | 20.369563657 | > 20.4019 | 0.032336343 | 6.23752361 |
| 411 | 20.390312992 | > 20.4264 | 0.036087008 | 6.23781696 |
| 412 | 20.417168772 | > 20.4508 | 0.033631228 | 6.23522064 |
| 413 | 20.438489343 | > 20.4753 | 0.036810657 | 6.23791009 |
| 415 | 20.507307378251 | > 20.5241 | 0.016792621749 | 6.23868081 |
| 416 | 20.518266088849 | > 20.5484 | 0.030133911151 | 6.23674256 |
| 417 | 20.545128956 | > 20.5727 | 0.027571044 | 6.23598529 |
| 418 | 20.56453697 | > 20.597 | 0.03246303 | 6.236409 |
| 419 | 20.591349484 | > 20.6213 | 0.029950516 | 6.23801369 |
| 420 | 20.615402131 | > 20.6455 | 0.030097869 | 6.23667025 |
| 421 | 20.642927944 | > 20.6697 | 0.026772056 | 6.23649809 |
| 422 | 20.670892073 | > 20.6939 | 0.023007927 | 6.23749721 |
| 423 | 20.695308964 | > 20.718 | 0.022691036 | 6.235524 |
| 424 | 20.722618879 | > 20.7422 | 0.019581121 | 6.23886084 |
| 425 | 20.746911166 | > 20.7662 | 0.019288834 | 6.23506244 |
| 426 | 20.768106205 | > 20.7903 | 0.022193795 | 6.23657409 |
| 427 | 20.793553089 | > 20.8143 | 0.020746911 | 6.23508449 |
| 428 | 20.81678061 | > 20.8384 | 0.02161939 | 6.23891456 |
| 429 | 20.834798597 | > 20.8597 | 0.024901403 | 6.12708409 |
| 430 | 20.868 | > 20.8837 | 0.0157 | 6.12892569 |
| 431 | 20.905 | > 20.9076 | 0.0026 | 6.12773776 |
| 628 | 25.1230008 | > 25.174 | 0.0509992 | 5.730276 |
| 731 | 27.122168 | > 27.145 | 0.022832 | 5.851025 |

## Why a few shortfalls can be allowed

The checker integrates a nonnegative density over every possible unit square. Most of the time the result is at least one. For each small cell of possible centers, the checker bounds the largest shortfall over all orientations. Because distinct centers must be at least one unit apart, each cell can contain at most one center before a symmetry is applied.

The new step is to count the four possible midline reflections **before** choosing whether to transpose the coordinates. For the two possible signs of the tilt, only the larger of the two shortfalls for a transposed pair of cells is needed. The [area proof](PROOF.md) gives the argument. A later witness for 431 passes with zero shortfalls. An earlier witness at the same endpoint illustrates how the new estimate can change the verdict.

| Example at 431 | Value in mass units |
| --- | ---: |
| Available budget | 0.028446024 |
| Earlier estimate | 0.032865837 |
| New estimate | 0.017982036 |
| Remaining margin | 0.010463988 |

The example is checked by **example431.py** and is excluded from all counts. All displayed mass units in this example are rounded. The checker uses exact fractions.

## Reference verifier and original checks

Open a terminal in the extracted folder. Python 3.10 or later needs only the standard library. The geometric replay needs a C++17 compiler with signed 128-bit integer support, such as a recent GCC or Clang on 64-bit Linux. Linux and GCC were used here. The driver adds a larger stack for MinGW on Windows. Windows remains untested for this release. Choose a compiler with `--cxx clang++`. The flags `--native` and `--sanitize` are optional.

| Command | Scope |
| --- | --- |
| `python3 -B quick.py` | Check hashes, integrate compressed densities by symmetry and independently recompute the recorded charges. |
| `python3 -B verify.py --audit` | Check input restrictions, logs, margins, line costs and interval arithmetic. |
| `python3 -B verify.py --n 370 401 406 --jobs 6` | Recompute geometry for three specific results. |
| `python3 -B verify.py --new --jobs 8` | Recompute geometry for all 57 new results. |
| `python3 -B verify.py --jobs 8` | Recompute all bundled area and line proofs, including the earlier ones. |
| `python3 -B example431.py --jobs 4` | Replay the alternate 431 certificate. |

The first two commands check arithmetic and file integrity. Selecting a derived count with the --n option selects its direct certificate automatically. To establish the geometric hypotheses, use the full checker. It rebuilds the angular and center subdivisions. An incomplete root list, an unsuccessful process or a nonpositive margin prevents completion. Look for `PASS` for each result and `COMPLETE` at the end of the main checker.

The original proof runs covered all 84 angular roots per new board, for 4,788 roots in total. Four additional geometric replays using the packaged driver are recorded in [replay.txt](replay.txt). All earlier facts used as external premises remain explicit in [SOURCES.md](SOURCES.md). The package does not replay the 180 external proofs or the three external equalities at 354, 393 and 434.

## Files

- [bounds.csv](bounds.csv) gives every new side, previous and public comparison, exact integrated mass, total debit in units of $2^{-48}$, rational margin and replay parameters.
- [prior.csv](prior.csv) gives the 32 earlier area certificates. It includes 455, outside the twelve intervals. The margins now use the improved symmetry estimate.
- [intervals.csv](intervals.csv) contains all 276 counts, with source labels.
- [PROOF.md](PROOF.md) describes the continuous coverage argument. The integer grids are in `data`, the proof receipts in `logs` and the C++ geometry in `src`.
- [lines/Proof.md](lines/Proof.md) gives the boundary argument for the seven line witnesses. The optional second implementation runs with `python3 -B lines/verify.py --original --jobs 8`.
- [SOURCES.md](SOURCES.md) gives provenance and credits. The `credits` folder retains the historical notices.
