# Exact replay optimization

The source integer.cpp modifies the quick.cpp included with Joost de Winter’s issue #1246. It inherits the geometric argument, angular input, all rejection tests, octagon construction, single-cut area bounds, directed rounding, and triangle tests. It uses C++17 and the same compiler support for 128-bit integers, including unsigned integers. Use an ordinary optimized build with floating-point reassociation disabled. The reference source remains sufficient to replay every proof.

## Changes and invariants

1. A two-level cache groups cells by the exact angular index and spatial vertex. Each of four vertices receives a distinct cache slot for the duration of a node’s rectangle loop. Its key is the angle index and the exact integer centre coordinates. Changing the key advances its unsigned generation, clearing all cells first if the generation wraps to zero. A cached root is reused only for an equal generation and rectangle index. The multiplicative hash only chooses a candidate. All four vertex pointers are consumed before descending. Node numbering is strictly increasing up to the configured cap.
2. Directions and their checked octagons are memoized by angle-tree index after the original integer feasibility tests. Each cache hit restores the four rounded coefficients and the broad-phase cosine and sine. The full edge list is addressed by the current angle index. The half-width is constant. The remaining direction globals are used exclusively while building an uncached entry. Each process reads a single immutable angle tree.
3. Each rectangle stores the inward-rounded full mass computed once by the original formula. Since the inner cell lies in the outer one, the unchanged outer area-times-density check also bounds this product. The whole-cell enclosure test still uses the original outward mass. Spatial recursion reuses a list at each depth, cleared before use. Distinct live depths have distinct lists. Nodes deeper than 94 exit before any list access.
4. When all four vertex masses are positive, a single symmetric 4 by 4 outer product contributes its four 3 by 3 principal submatrices to the usual triangle forms. Otherwise the original three-vertex tests are used. The four index triples are (0,1,3), (0,2,3), (0,1,2), (1,2,3). Each accumulated entry is an exact sum of nonnegative terms. The original bound on accumulated triangle entries still applies. Zero in the top-left entry of the common form implies there were no such products.
5. Unsigned 128-bit division is used only for nonnegative integers. In the single-cut formula the numerator is a positive multiple of a nonnegative area. In the Green integral the signed contribution uses the floor of a nonnegative quotient for a positive edge, and the negative of the ceiling for a negative edge. The denominator is positive because horizontal or empty spans are skipped and a sign crossing requires nonzero horizontal increment. Magnitudes and rounding are unchanged.
6. In the Green integral, signed 64-bit numerators of horizontal displacements are used only if all four relative cell coordinates have absolute value at most 2G. Otherwise signed 128-bit arithmetic is retained. The source checks the polygon edge endpoints satisfy |x| ≤ G, |dx| ≤ G and 0 ≤ dy ≤ G. The initial term is bounded by 3G², and each correction is bounded by G². At either clipped height its interpolated horizontal coordinate remains in [−G,G], so each resulting displacement numerator is at most 3G² in magnitude. Their sum has magnitude at most 6G², below the signed 64-bit limit since G = 2³⁰. All subsequent products are widened before multiplication.
7. For the square-root correction the input is bounded by 5M and the proposal is checked in [0,2³⁰). The corrected root is below 2²⁶ because M = 2⁴⁸. The squares tested on the path from the proposal to the corrected root are consequently at most 2⁶⁰, within signed 64-bit range. The integer comparisons and final floor are unchanged.

A replay recomputes all vertex and interval bounds. Any discrepancies or failed tests should be investigated by replaying the immutable witness with the original checker. Timing logs and matching counters are diagnostics only.

## Paired replay measurements

Both programs were compiled with the same C++17 compiler and `-O3` on a shared Linux host. The values below are sums of user and system CPU time for the child checker processes, excluding compilation, Python input generation and scheduling delays. One process handled one angular root. For each of the 336 roots the integer build exactly matched the original program’s node, leaf, clip, maximum depth, least mass and angular split counters.

| Grid | Nodes | Original CPU seconds | Optimized CPU seconds |
|---|---:|---:|---:|
| G129_11.59 | 3,849,562 | 12.99985 | 9.80228 |
| G130_11.63 | 5,379,001 | 15.56104 | 11.91801 |
| G158_12.775 | 5,027,865 | 17.10475 | 12.12376 |
| G185_13.785 | 5,889,934 | 21.87762 | 16.09301 |
| Total | 20,146,362 | 67.54326 | 49.93706 |

The optimized program used 26.07% less checker CPU time in this comparison. Times can vary with hardware, compiler and input. This measurement is specific to these four whole-board witnesses.

The original source SHA-256 is `65d80113ab0212bf98f286d1ccf1317be8a89baaa8aa5a728a9bed626c817e2e`. The tested optimized source SHA-256 is `b221bf4765e9b2f40c04f4e25a66d64d00260992087f8bb60b36ee536dd4d357`.
