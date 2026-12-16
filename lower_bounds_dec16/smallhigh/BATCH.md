# Batching strip checks

The optional batch reader in `batch.cpp` compiles the [optimized integer checker](../smallgrid/speed/SPEED.md) unchanged and adds one execution mode. This reduces the repeated cost of process startup, reading a grid and generating angle data. Each batch uses one immutable grid. It can contain several complete angle trees. Every required root is still independently checked. The stock checker and the original single-root procedures remain available.

## Angle trees

For a strip of width increment u in units of 10⁻⁸, let S be the coordinate frame of the witness, L the prior side length, and H = L + u/10⁸. The shifted board is concentric with the original one. Use G = 2³⁰. An angle bin centred at a/b covers tangent half-angles between (2a−1)/(2b) and (2a+1)/(2b), restricted to [0,√2−1]. Roots have b = 200 and a = 0,…,83. Each refinement uses 3b and 3a−1, 3a, 3a+1, dropping bins outside the range by the exact reference comparisons. The angle representative is encoded by b²−a², 2ab, b²+a². The remaining data are those of `geometry.angle_tree` in the reference archive.

The coordinate half-extent at half-angle parameter p/q is

$$
 h(p,q)=\frac{q^2+2pq-p^2}{2(q^2+p^2)}.
$$

It increases up to the fold. The code takes h₀ at the lower endpoint truncated to zero, and h₁ at the upper endpoint. At or beyond the fold it uses 707107/10⁶ for h₁, an upper bound on √2/2. Both coordinates start at floor(G((S−H)/2 + h₀)). The far end is ceil(GS/2), except that the active strip axis is also bounded by ceil(G((S−L)/2 + h₁)). Both edge choices are required for every root. These are precisely the bounds of `extension.domain`. Exact Python integer arithmetic combines numerators and denominators before rounding. This matters for some small witnesses where S differs from L. The cached templates depend only on the bin and depth and never contain an earlier board's shifts.

## Process isolation

The accelerated mode reads and checks the grid once, using the same integer conditions as the one-root program. Each tree starts with empty angle and direction vectors, a freshly initialized vertex cache and reset counters. The first call to `select_direction` therefore builds the root anew. Recursion uses the same `decide` as in the one-root program. Its static scratch list for each recursion depth is cleared before use. Earlier trees cannot contribute any mass or direction information to later ones. The driver requires a successful exit and an ordered response for each input tree, a positive leaf count and a least bound of at least 2⁴⁸. It also checks the full set of edge and root indices on input and output. With `--match`, the saved node count, leaf count and least bound are separately compared for each root.

## Optional diagnostic

Run from this directory with the reference archive in the sibling folder `ref/` and the selected strip receipts in their handoff locations.

```sh
c++ -O3 -std=c++17 batch.cpp -o batch
DW1246_ROOT=../ref SMALL_REF=../ref python3 -B batch_test.py all
```

This diagnostic replays available strip checks and compares the counters. For any included counts among 19, 42, 124 and 303, it additionally compares the complete input trees for roots 0, 38 and 83 on both edges byte for byte against the original generator. It is a test of batching. Use the main verifier to check the record metadata and the complete mathematical claims.
