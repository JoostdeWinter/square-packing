# Exactly 115 unit squares require side 11

The table in [lines.txt](lines.txt) has 111 rows and 110 columns. Index both from zero. Each entry \(B_{ij}\) assigns mass \(B_{ij}/10^9\), uniformly distributed on the segment from \((j/10,i/10)\) to \(((j+1)/10,i/10)\). Add the transpose of this measure. Its total is **114.999519768**. The reflected row and column identities and nonnegativity are checked explicitly. This measure has no point charges or area patch.

## Verification

Run this in the current directory with Python 3.10+ and a C++17 compiler supporting signed 128-bit integers.

```sh
python3 verify.py
```

The optional flag `--quick` skips the tilted poses. The optional flag `--sanitize` repeats the full check with undefined-behavior sanitization. The expected full computation covers 12,500 roots, including all 50 by 50 tenth-cells for tile centers in the lower-left quarter of the square and five tilt intervals per cell. It uses 1,381,791 search nodes. Timing depends on the CPU and compiler.

The interpolation inequalities are those of the [six-missing-squares proof](../analytical/eighteen/proof.md), using only the section on line charges, the angle and position reductions, and the zero-tilt test. Here the board is checked in its entirety, with the same threshold 1 in every cell. There are no hypotheses about the geometry of another board. For tilt zero, the least lower estimate over cell corners is 1.000444416. For positive tilt the checker bounds all charges below by 1. It uses integer arithmetic for all certificate decisions.

If 115 unit squares fit in a square of side strictly less than 11, dilate their centers into the side-11 square without enlarging the tiles. The tiles become pairwise disjoint even on their boundaries, as proved in the linked measure argument. They would consume at least 115 units of a measure of total mass 114.999519768. A regular 11 by 11 grid with six cells removed attains the claimed side. This proves \(s(115)=11\). No uniqueness is claimed for the packing.

## Discovery and credit

This witness started from the lower-left portion of Poojan Vachharajani's side-14 [published line data](https://github.com/pj-mathematician/square-packing-proofs/tree/3a9d064145b0b6581220d46845547bed0fd43ee0/s190), distributed under Apache 2.0. See the [license](../analytical/eighteen/Apache-2.0.txt) and [source details](../analytical/eighteen/README.md). Every line weight was allowed to vary. A quadratic projection with a fixed mass budget and nonnegativity constraints was alternated with searches for violating poses, including the zero-tilt limits. After a tilted pose near (2.561, 2.561) exposed a shortfall, the mass on one tenth-segment and its symmetry images was increased by 0.00019 each. The integer witness and checker supersede all floating-point search calculations. Modifications and new calculations by OpenAI ChatGPT and Codex.
