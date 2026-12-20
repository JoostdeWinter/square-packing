# What the faster checker proves

The mathematical statements and witnesses are unchanged. The manuscript and the earlier code describe the original traversal. The modified programs here offer another way to check the computational steps. Review the geometric implications in the manuscript and the cited proofs separately.

## Area boards

For each selected side the driver reconstructs the density array from the seed and compares it with the witness. It checks the mass with rational arithmetic and calls the original C++ program with rule 0. No deficiency is allowed. All 84 angular roots per board are generated in the executable. The driver requires all of them exactly once. It uses earlier node counts to give large jobs an early start. Only newly computed coverage can pass. The original implementation shares work among translated patches of the board.

## The line board at 316

The two files ending in .z encode subdivision decisions alone. After zlib expansion each consists of 24 blocks, each preceded by a four-byte little-endian unsigned length. Read nonempty boxes in depth-first order, left child first. The checker derives the roots from the board and recomputes the wall cuts, empty-box tests, split coordinate, split location and both children. No box bounds or prices are supplied by the files.

* 0 requests subdivision. Both children must pass.
* 1 requests a geometric lower bound on the full box. Failure at a proposed leaf stops the run.

Missing or surplus decisions cause failure. Empty boxes consume no decision. The driver checks the cell budgets, including every incompatible set, from the raw witnesses. Both traversals can therefore skip evaluating a lower bound at parents that were subsequently split. The geometric argument for interpolation is in line/Lines.md.

The main calculation checks 10,092,381 surviving leaves across 60,543 roots. The second uses a different partition and integer implementation. It checks 22,949,404 surviving leaves and proves 1,415 boxes empty across 337,242 roots. It visits 45,564,396 nodes. Running the two original programs remains possible without either file.

The second calculation reuses chord bounds only on equality of both angle endpoints, displacement and slope. The lookup hash selects a cache slot. All keys are compared. A local list is used only when its window contains the entire potentially contributing interval. The signed lower estimates for each line segment at eight vertices can be included or omitted as a group. Either choice gives a valid minorant throughout the box because the true contribution is nonnegative. Starting with the positive-sum segments, the program tries adding or removing a mixed segment, retaining a change only when it increases the worst vertex total. Any change applies at all eight vertices simultaneously. No segment can be toggled twice. This is why the second partition has fewer nodes than the earlier run.

## Rechecking the side-23 input to the contraction

The five largest results use the one-tile floor from Poojan Vachharajani's [#1331](https://github.com/jlevy/squares/issues/1331) and the analytic family extension. See base/PROOF.md. The optional reference path checks the computational floor from the pinned input. It validates the archive digest and its 83 file digests, including the seed prices and board data. The sources in reference/ adapt that work under the Apache 2.0 license in credits/LICENSE. The official replay procedure is preserved in base/REPLAY.md.

### Small positive angles

Write t for the half-angle tangent. Throughout the open-left interval ending at 1/32, the exact sign routine proves D > 0, S > 0 and C > 15 S for the polynomials of geometry.py. Within each grid row successive projected coordinates increase by S times a positive common factor. Moving to the next row gains C and loses 15 S in those same units. The second axis uses the rotated order. Thus events within each list have one fixed strict order at every t. At t = 1/64 the checker locates the sign boundary by integer bisection. It then proves the bracketing signs over the entire interval, retaining an identically zero event where necessary. A zero bracket and strict ordering determine all other signs as well. The mesh checks, rational sample intersections, physical controls and the separate upright calculation are retained.

The 25 directed integer tests at one site have the form

    offset[j] + sum_q weight[q] * factor[q,j] >= 0       for j = 0,...,24.

Every weight is nonnegative. For each q abbreviate the first and last factors by L and R. Put

    E = ceil(max_j ((24-j)*L + j*R - 24*factor[q,j]) / 24).

For each rank j the linear interpolation of L-E and R-E is at most the corresponding factor. Each endpoint sum uses the minimum of all 25 offsets. If both sums are nonnegative then every rank is certified. All other sites get the full 25 original directed dot products. The exact integer polynomial evaluation is performed for every remaining uncertain fitted rank. Grouping equal polynomials uses distributivity. Large sums use Python integers. The filter checks at most 768 terms, weights below 2^24 and adjusted factors of absolute value below 2^26. This keeps both endpoint sums within signed 64-bit range with room for the offsets. The original directed products have an additional explicit size check.

The run covers 67,540,255 fitted addresses and 1,688,506,375 ranks. It performs 2,152,642 exact residual checks and reproduces the pinned output digest. The negative control must fail at its prescribed vertex.

### Remaining angles

The cap verifier checks all 21,099,530 arrangement vertices. For each of the three angular ranges the original schedule validator reconstructs the partitions. An archived OPEN record requires further subdivision. Both angular children must be present. The line in the upstream output that reads "UBSAN rerun False" refers to this schedule check. The new C++ program subsequently prices every terminal origin, with fresh coverage tests and a zero-hole requirement in every chart. No archived PASS substitutes for a price.

Positive-angle area calculations cache relative coordinates, chart identity and endpoint. The eight signed widths are evaluated together. Input scales stay fixed at the published grid of 2^19. Offsets have absolute value below nine grid units, and the positive half-angle tangents are at least 1/32. The projected coordinates fit signed 32 bits for these charts. Weighted totals use wider integers. The final tests on the chosen fractions use integer inequalities. Floating point helps select fractions.

## Scope and controls

For the primary 316 verifier, forcing the first required split to be a leaf, truncating that stream and zeroing the line weights all led to rejection in local tests. The last two tests of geometry used separate temporary inputs, with the original witnesses preserved. File digests additionally detect changes before a normal invocation.

The accelerated default uses optimization and assertions. The optional --sanitize adds undefined-behavior checks to the C++ builds. The original reference replay also used a sanitizer, so elapsed-time changes include build and scheduling differences. Machine load, the compiler, the number of workers and the processor affect timings. The two line programs share the interpolation lemma. Successful runs give computational evidence for the stated deductions and do not replace review of their hypotheses or constitute a formal proof.

