# A finite covering certificate for s(476) = 22

**Research result for independent review, 24 December 2026.** The claim allows arbitrary rotations and disjoint interiors. We supply a new finite table for side 22 in asa.jp's representation. This is a lower-bound proof with a matching grid packing. No external acceptance or priority is claimed.

[Certificate-476.pdf](Certificate-476.pdf) shows the actual finite measure, its mass and the verification counts.

## Verify

The short check needs Python 3.10 or later and its standard library. On Windows double-click `check.cmd` or run the first command below. For the fresh full check use a 64-bit GCC with OpenMP, signed 128-bit arithmetic and the indicated sanitizer support. The Python wrapper invokes GCC with the flags recommended by the author. Linux x86-64 was tested. Windows users with MinGW-w64 can use the same commands if GCC has these features. Otherwise use Linux or WSL for the C step.

```text
py -3 -B check.py
py -3 -B check.py --full --workers 4
```

On Linux replace `py -3` by `python3`. The quick mode verifies digests, the exact mass, 16,256 limiting checks, four exact counterexamples to a discarded predecessor and saved run counters. It took about one CPU second here. **Use --full to establish all-position coverage afresh.** The cost in the recorded column-by-column run is 2,267.640 CPU seconds, about 38 single-core minutes, excluding compilation. Four equally fast cores at perfect utilization would take about 9.5 minutes. Actual elapsed time depends on CPU availability. A third option, `--cross`, runs the upstream double-precision diagnostic. The integer test is the basis of the claim.

The certificate is `certificates/cover_k22.txt`. Its SHA-256 is `55854bd30375177610b2dcba338ffd6f64c43f125777fafbb15df06a0dc578ed`. The final line of a complete successful integer invocation should report `PROVED: s(22^2-8) = s(476) = 22`. The expected totals are 538,222,840 bound evaluations, 237,279,648 accepted boxes, 197,880 symmetry exclusions and zero unresolved boxes. The smallest accepted lower bound is 482 ticks, with one tick equal to 1/(144 times 2^44).

## The argument

Write B for the open square (0,22) by (0,22). The table gives nonnegative area densities on squares of side 1/12 and linear densities on 1/12 segments of each interior integer line. All entries use scale 2^32. The 132 by 132 corner of the area table is reflected in the two midlines. The 11 by 132 array of vertical line densities is reflected along each line and copied to the opposite line, counting the central line once. The horizontal lines use the transpose. The area table is symmetric under interchange of coordinates.

Set U = 144 times 2^32 = 618475290624. If A is the sum of all the stored area entries and R_i is the sum of row i of the line table, the total mass times U equals

```text
4 A + 48 (2 (R_1 + ... + R_10) + R_11)
    = 294387744499304.
```

Thus the mass is 475.989500247110 to twelve decimal places, strictly below 476. The exact unused mass is 6493837720 / 618475290624. The comparison used in the code is the integer inequality 294387744499304 < 476 U.

The single computational covering assertion is that every closed unit square strictly inside B has mass at least one. The proof of the integer algorithm is in sections 2, 3.1 and 5 of the accompanying upstream `PROOF.md`. This application uses its FINITE path. The periodic transfer and edge lemma are unnecessary. Reflections put the centre in the lower-left quarter. Swapping axes and the square's quarter-turn symmetry allow angles from zero to 45 degrees. Position is the lower-left corner of the axis-aligned bounding box, and the third variable is the tangent of half the angle. The program covers the entire reduced domain by subdividing position and angle boxes. It rejects a run with unresolved boxes. Every accepted box has a strictly positive, conservatively rounded lower bound on mass minus one. For an upright tile on an integer line the mass may jump up. Small rotations of a tile strictly inside B remain inside and approach the closed tile. Each sufficiently small rotation is inside any given closed neighbourhood. Finiteness of the measure and continuity from above give the same weak inequality for the upright tile.

For any hypothetical packing in side L less than 22, dilate the whole packing by a factor strictly between 1 and 22/L and centre it in B. Inside each enlarged tile take a concentric closed unit tile with the same orientation. The new closed tiles are disjoint, even if the original tiles touched. Their masses would sum to at least 476, contradicting the computed total. This disjointness step is necessary because some of the measure lies on lines. The ordinary 22 by 22 unit grid with eight tiles removed gives the matching upper bound. Keeping more tiles also gives s(n) = 22 for 476 through 484.

## Audit records

The file `evidence/b22/index.json` orders the 11 contributing runs. The checker labels each invocation restricted to a column as partial. These runs cover exactly columns 0 through 10, with identical certificate bytes and independently checked completion status. The short Python driver checks completeness of their union. The flag `--full` launches a single invocation with no column restriction. The earlier discovery name of the witness in the receipts is `d5.txt`. The trial in `trials` is intentionally invalid. It is included to show that apparently small changes can invalidate the theorem.

### The definition of a packing

The file `lean/SqCover/Motion22.lean` writes a tile explicitly as a rotation and translation of the closed square $[-1/2,1/2]^2$. Each of the 476 tiles has its own real angle and centre. All tiles are contained in the closed board, with pairwise disjoint interiors. The compiled theorem `Motion22.fits_iff` says that a packing in side $L$ exists exactly when $L \ge 22$. The theorem `Motion22.optimum` proves that the infimum of feasible side lengths is 22. These statements reuse the same native checks. From the `lean` folder run `lake build SqCover.Motion22` after building the main theorem.

## Lineage and use

The area-and-line cover is in the tradition of Poojan Vachharajani. The representation, original algorithm, original proof text and both C sources come from [asa.jp, issue 1399](https://github.com/jlevy/squares/issues/1399) at [commit c393827610a703c1f017c534c4a9905e49971070](https://github.com/asa20261224/squares-k2-minus-8/tree/c393827610a703c1f017c534c4a9905e49971070), under the included MIT license. The finite checker is unchanged. At the pinned revision the upstream result starts at 24. It does not supply the side-22 witness.

The search first reoptimized a corner of the side-24 data at side 23, then reduced that new table to side 22 and reoptimized both area and line densities. The side-23 result was independently submitted earlier by [Tessera, issue 1405](https://github.com/jlevy/squares/issues/1405). That submission's witness was not used. Prior work [issue 1330](https://github.com/jlevy/squares/issues/1330) gives 21.957 for 476. [Issue 1375](https://github.com/jlevy/squares/issues/1375) includes 477, a different count.

The new table, search, driver and this explanatory note were developed with OpenAI ChatGPT for this investigation. This is a computer-assisted research claim. Its validity depends on the covering argument, the exact checker and correct execution. No public submission has been made as part of this work.

## Repeat checks

The second integer run used one command for the whole table, with no column restriction. It used 2,440.516 CPU seconds and ended in the proof line above. Every cumulative count agrees with the partitioned run. See `evidence/exact22.out` and `evidence/exact22.json`. These logs are checked by the quick driver.

The additional double-precision diagnostic also accepted the table, in 2,362.095 CPU seconds. See `evidence/second22.out` and `evidence/second22.json`. It is separate from the integer proof.

## Additional Lean route

The folder `lean` contains the required subset of asa.jp's Lean project and the new table and decision modules. It uses Lean 4.37.1 and Mathlib v4.37.1. From `lean` with Elan and access to the pinned dependencies use

```bash
python3 -B cache_imports.py
lake build SqCover.Blocks22
```

This optional route uses compiled `native_decide` and relies on the Lean compiler. It can take several GB of storage and more CPU time than C. The supplied numerical modules split a 12 by 12 domain into 72 pairs. The recorded builds used local copies of the pinned dependencies in the larger project. Fresh online installation in this reduced project was not tested. No numerical proof for side 23 or any larger side is required.

For side 22, 144 of 144 numerical cells have successful module receipts in this archive. The completed pairs took 4.537 CPU-hours, excluding dependency setup and assembly. The complete theorem `SqCover.Block22.verified` compiled. The printed axioms include the native computations as well as Lean’s usual logical axioms. See `evidence/lean/assembled22.log`.

The supplied `SqCover.lean` imports only this finite result. The basic checks, `SqCheck/Data22.lean`, the 72 pairs and their assembly were adapted from the upstream project for this table. The other proof and checker modules, the pinned manifest and the Lake configuration are unchanged upstream sources under the MIT license. The separate `cache_imports.py` is a convenience script.
