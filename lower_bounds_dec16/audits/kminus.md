# Six missing squares and a smaller central density

The integer certificates give \(s(k^2-6)=k\) for \(12\le k\le31\). Poojan Vachharajani previously proved the case \(k=14\) and supplied the starting line weights. For the nearby noninteger bounds, [kminus.csv](kminus.csv) improves all 80 entries of [refit.csv](../analytical/eighteen/refit.csv) by changing only the central density. Some counts have even stronger proofs in the main ledger. One new endpoint is **\(s(954)>30.982997643\)**.

## The density change

Set \(G=10^9\), \(T=999970000/G\), \(P=5.8\) and \(R=1414213563/G\), so \(R^2>2\). On the shortened board of side \(L=k-\delta\), the [refitted measure](../analytical/eighteen/refit.md) gives each closed unit tile charge at least \(T\). It has density one on the central patch \([P,L-P]^2\) in addition to its nonnegative line charges.

Decrease that density to \(T\) on \([P+R,L-P-R]^2\). A tile meeting the smaller square lies entirely in the original patch, because its diameter is \(\sqrt2<R\). Its area charge alone is at least \(T\). A tile missing that square has precisely its old charge. This argument works for every rotation and every admissible shift. It requires no new subdivision of the pose space.

The new total charge is
\[
 C(k,\delta) =
 \frac{207174271716+23200002328(k-15)}{G}
 +(k-11.6)^2
 -\left(2(k-11.6)+4(1.58834958-0.187)\right)\delta
 +\delta^2 -(1-T)(k-11.6-2R-\delta)^2.
\]
The first term comes from the integer line arrays. The change in line charge at the four walls follows from the [shortening argument](../analytical/eighteen/fractional.md). The last term is the new area saving. All constants are exact decimals.

For each row \(\delta=\mathtt{shift\_1e9}/G\), and \(0.016<\delta\le0.18\). [kminus.py](kminus.py) checks \(nT-C(k,\delta)>0\) in units of \(1/G^3\) and reports the margin rounded down in units of \(1/G^2\). The inequality remains true for some slightly smaller shift by continuity. Dilation of the tile centers to that slightly larger board then excludes any packing at side \(k-\delta\), even one with boundary contacts. Thus the endpoint is **strict**.

## A finite consequence

After verifying the strongest ledger, the optional family check compares all 765 eligible entries using exact rationals. For integers \(10\le k\le32\), \(7\le j\le2k-2\), and \(k^2-j\le1000\), the resulting inequality is
\[
 s(k^2-j)>k-\frac{4j-25}{8(k-9)}.
\]
The ledger supplies the cases outside the shortened-board construction. This statement is limited to the indicated finite range. In particular, for \(10\le k\le31\) it gives \(s(k^2-7)>k-3/(8(k-9))\).

## Review of the proof dependencies

This source review and the additional arithmetic checks were done within the same research session. They use [the primary proof](../analytical/eighteen/proof.md), [its local reductions](../analytical/eighteen/README.md), and [the second implementation](../secondary/README.md).

* **Integer endpoints.** If an interior-disjoint packing exists at a smaller side, dilation of centers makes the closed tiles pairwise disjoint. Every separating normal has strictly increased center separation. This step is essential for line and point charges. Six empty positions in an integer grid supply the matching upper bound. At side 12 the direct charge margin is 0.000716612. For sides 13 through 31 the minimum margin is 0.005462700 at 31.
* **Local geometry.** The side-12 and side-13 checks cover the strips where their patterns differ from side 15. The transferred parts end below 5.6 and 7 respectively after allowing for the tile half-span. At larger sides a coordinate exceeding 6.75 in the lower-left quarter places its projection strictly inside the periodic strip. Translation and reflection put that coordinate in the side-15 wall domain. The proof also uses the documented two corner cells where a point charge supplies the missing 0.0001. The side-12 seam has one more such adjustment of 0.00034.
* **Tilt bounds.** On each pose box the signed chord estimates are combined with a single common choice of line or patch terms at all interpolation vertices. This preserves the weighted lower bound. Reversed signed chords can lower a bound and never increase the true charge. The two implementations use different slope subdivisions, different decompositions of the line weights and different lower estimates for the square root. Both rely on the same geometric argument, the same measures, the same axis checks in their drivers, and the same local reductions.
* **Shortening.** A tile crossing a join is either inside the central patch or in a single periodic wall model. Both joins lie at least 7.91 from their nearer walls. In the latter case the tile reaches at most 7.31 inward from the transverse wall, so it avoids the other join. The refitted weights can only decrease within distance 6 of two adjacent walls. Hence the original shifted profile still lower-bounds every charge needed in the join calculation. The correction for a shift-dependent line density must account for its product with an interpolated chord length. The checker subtracts a nonnegative upper bound on the cross term at both endpoints. At zero tilt, closed-tile charge is upper semicontinuous for a finite measure.
* **Checker scope.** The primary integer replay covers 32,135 roots. The optional second implementation covers 53,562 roots across sides 11, 12, 13 and 15. The additional 21,228 shifted roots and 19,845 refitted-corner roots use the primary implementation only. The main driver's stock area-grid switch does not change these line-based checks. The second implementation shares the primary reconstruction. The optional audit below also rebuilds the source array by cumulative differences, folds the integer boards independently, recomputes all integer axis bounds, and tests seam agreement and wall-profile domination.

## Replay

From the archive root, these commands verify the geometry and then the new arithmetic. They require assertions enabled. The second implementation is optional.

```sh
python3 -B analytical/eighteen/verify.py
python3 -B analytical/eighteen/fractional.py
python3 -B analytical/eighteen/refit.py
python3 -B audits/kminus.py --audit
python3 -B secondary/confirm.py
```

The separate finite consequence uses other proofs in the strongest ledger as well. Run `python3 -B audits/kminus.py --family` after verifying that ledger. The family option reads the table and checks the inequalities. It does not replay the geometry.
