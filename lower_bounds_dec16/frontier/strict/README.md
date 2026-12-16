# Charging the whole interval of full crossings

For the least side \(s(n)\) of a board containing \(n\) unit squares with arbitrary rotations and disjoint interiors, this construction gives
\[
 s(k^2+k-5)>k+\tfrac12+\frac{1}{3k+77}
 \qquad(k\ge7).
\]
The finite values include \(s(301)>17.507821733827\), \(s(337)>18.507642421604\), and \(s(987)>31.505887708430\).

The proof follows [the modified corner and full-crossing calculation](../polish/README.md) with two changes. We make a fresh geometric check using smaller supplements. In each strip comparison we allow the length of the charged interval to depend on the tilt and use both edges forming the right endpoint. This second step also applies to [the signed periodic method](../polish/NET.md). Its generic version uses the original periodic witness and has no dependence on the new corner data.

## Replaying the entire range

The geometric argument below proves the inequality for every integer \(k\ge17\). For \(7\le k\le16\), respectively, take the ten rows \(n=51,67,85,105,127,151,177,205,235,267\) in the package's `best.csv`. Each certified endpoint exceeds \(k+1/2+1/(3k+77)\) by direct rational comparison.

Run `python3 -B frontier/strict/uniform.py --replay` from the package root. It calls the main verifier on those ten rows with predecessor coverage enabled. It checks their endpoints against the formula and then runs the uniform calculation and its local geometry, independently of which methods the ledger selects at larger counts. The run requires Python 3.10 or later with assertions, a Unix environment and C++17 with signed 128-bit arithmetic and undefined-behavior sanitizer support.

- Omit `--replay` for an arithmetic and receipt check. This leaves the geometric checks as assumptions.
- Add `--finite-only` when only the ten smaller cases need checking, or `--stock` on a replay to use de Winter's original integer verifier for area grids.
- The economical ledger can select weaker endpoints than the ones needed for the extension. Use the ten entries in `best.csv` for the comparison.

## Smaller local supplement

Use the [original Karakuş mesh-16 corner](../periodic/README.md) with the following density increments in units of \(10^{-10}\). Apply each increment to both indicated entries of the original array. All indices start at zero.

| First entry | Second entry | Increment |
|---|---|---:|
| (33,23) | (23,33) | 496000000 |
| (36,43) | (43,36) | 166400000 |
| (24,10) | (10,24) | 51200000 |
| (67,54) | (54,67) | 66560000 |

This costs 0.0006095 per corner. Leave the walls and the constant central density unchanged. The local corner test uses \(\beta=0.000006\) everywhere and an additional uniform measure of total mass \(13/50000\) on \([123/16,125/16]^2\). All contributions are added, including on overlaps. The test covers the same center boxes and the same 84 angle intervals as in the modified corner proof. If an angular tree is too shallow to certify its entire interval, the script can repeat the entire test of that interval with a deeper tree. Only successful checks count.

Use \(k-16\) seams in each direction beginning at \(35/4\) and spaced by one, processing them in decreasing order. The new profile below extends less than \(1/5\) beyond the wall depth \(T=116/16\), so the original slab separation still holds. The enlargement starts from the eight adjusted cells in each corner with neither local supplement. For a tile meeting two adjacent bands after all comparison translations, both inward coordinates are preserved. The tile is within \(T+\sqrt2<8.68363\) of both walls. Thus placing the additional measure above and \(\beta\) times de Winter's G70 measure at each enlarged corner restores the contributions required by the local test. A tile meeting at most one wall band after translation has unit charge by the unchanged central and wall checks.

## Both edges of the right endpoint

Take the notation of [the strip lemma](../wedge/README.md) with centered heights. Write \(a\ge b>0\) for the edge direction cosines, \(r=b/a\), \(h=(a+b)/2\), \(t=(a-b)/2\). Let \(\delta\) be the width of the new strip, \(z\) its left edge relative to the tile center on the left comparison branch, and \(q_0=t-z\). The other branch follows by reflection. A tile with a potentially losing slice has full crossings immediately below \(p=t+r(h+z)\) over an interval of length
\[
 p-q=\frac{1-b\delta}{a}=\sqrt{1+r^2}-r\delta .
\]

At height \(p-w\) within this interval, the old right endpoint in coordinates relative to the strip's left edge is
\[
 u=\min\left((1+r^2)q_0+rw,\ \frac{\sqrt{1+r^2}-w}{r}\right).
\]
Indeed, the descending edge gives the first term. The ascending edge gives \(h-z+(p+t-w)/r\), which simplifies to the second using \(p+t=a-rq_0\) and \(h-z=b+q_0\). The full-crossing condition gives \(u\ge\delta\). The signed comparison may therefore use the whole crossing interval to gain the row maximum minus the maximum possible density at offsets in \([u-\delta,u]\). For contraction, these are the old coordinates after the translation in [the signed formula](../polish/NET.md), and the row equal to the negative of the old density is used for this calculation. All actual strip densities stay nonnegative. Above \(p\), the earlier ordered rise bound and endpoint formulas remain unchanged.

## Exact window checks

Use height denominator \(P=256\) for the mesh-16 corner calculation and \(P=128\) for the generic periodic witnesses. In either calculation let \(\delta\le\Delta\), where \(\Delta\) is the specified cap. On a slope bin \([r_0,r_1]\) let \(L_0\) and \(U_1\) be lower and upper bounds for \(\sqrt{1+r_0^2}\) and \(\sqrt{1+r_1^2}\), respectively. These are rational approximations verified by squaring. Take the crossing interval length \(A/P\) where
\[
 A=\max\left(\lfloor P\sqrt{1-\Delta^2}\rfloor,
              \lfloor P(L_0-r_1\Delta)\rfloor\right).
\]
Both bounds are valid by the strip lemma and the formula above. The check uses the maximum angular height estimate from [the signed phase method](../wedge/PHASE_PERIOD.md), rounded up to \(J/P\). It verifies \(J/P<1/5\), \(A\le3P/2\), and \((A+2J)/P<5/2\).

For a height step \([w_0,w_1]\), the numerator of the ascending-edge term lies in \([L_0-w_1,U_1-w_0]\). Bound the quotient outward using the endpoints of the slope bin, with the choice of denominator depending on the numerator's sign. If \(r_0=0\), a lower bound of zero is always permissible since \(u\ge\delta\). An unbounded upper estimate may be capped at 3 since all relevant endpoints are within \(4/5\) of the seam. Combine with the descending-edge bounds by taking minima, subtract \(\Delta\) from the lower bound and clip at zero. This gives the cells to inspect for the entire gain. The calculation of losses, row envelopes and both reflections follows the earlier signed proof.

For each length \(A\), let \(b_A(i)\) be the maximum of zero and the net demands at window start \(i/P\), in integer density units summed over steps. Construct a nondecreasing cumulative sum \(G\) on the profile support of \(n\) steps, with \(G(0)=0\). In increasing order of \(i\), raise \(G(i+1)\) to at least \(G(i)\), then raise each \(G(\min(n,i+A))\) to at least \(G(i)+b_A(i)\). The code rechecks the resulting cumulative inequalities individually. Consecutive differences give the nonnegative extra density, and affine interpolation proves the checks at every real start. The default lane arithmetic is the same as in the [signed calculation](../polish/NET.md), with a guard larger than \(4P\max W\) to cover the longer sums. An independent scalar option is available.

## Uniform and finite arithmetic

The mesh-16 check uses seam phase 8 and cap numerators 9, 16, 32, 64 and 96, each over 1024. At cap numerator 9 it uses 48 slope bins and 96 offset bins. At all larger caps it uses 24 slope bins and 64 offset bins. At cap 9/1024, the extra integral on one end is \(231626067687/640000000000\). The same mass formula as in the modified corner proof gives total
\[
 k^2+k-5-S+d(2k+v+d),\qquad
 v=8196166055531/160000000000.
\]
Here \(d\) denotes total enlargement. Replacing the G70 mass by 70 gives a lower bound \(S_0=426673000139/640000000000\) on \(S\). Put \(t=3k+77\). At \(k=17\) the arithmetic verifies \(1/t\le9/1024\) and \(S_0t-(2k+v+1/t)=16119948917/160000000000>0\). Since \(3S_0>2\), these persist for every larger integer \(k\). Take \(d=1/t\). A total mass below the tile count and compactness of the packing constraints give the asserted strict bound.

Run `python3 -B inequalities.py` with assertions enabled for the uniform calculation and 135 exact finite endpoints, covering \(17\le k\le31\) and \(0\le j\le8\) for \(n=k^2+k-5+j\). Each row has the same meaning as in [the previous table](../polish/README.md). The option `--plain` uses scalar sums. For a full geometric replay run `python3 -B checked.py`, or add `--stock` for de Winter's original coverage checker. These use the same Python 3.10+ and Unix C++17 prerequisites as before.

## A wider range of counts

For all integers \(k\ge7\) and \(-5\le r\le k/5\), the same coefficients and a finite set of certificates give
\[
 s(k^2+k+r)>k+\tfrac12+\frac{3r+17}{6k+154}.
\]
The case \(r=-5\) is the first inequality of this document. Here \(r\) denotes a count offset, independent of the slope used in the strip calculation.

Put \(d=(3r+17)/(6k+154)\). At cap \(9/1024\) the calculation above gives \(S>2/3\) and \(v+21/200<154/3\). If \(k\ge28\), then
\[
 0<d\le\frac{3k+85}{30k+770}\le\frac{21}{200}
 <\min\left(\frac18,\frac{9(k-16)}{1024}\right).
\]
The second upper bound follows by multiplying through and checking the linear inequality at \(28\) and its slope. Thus the \(k-16\) equal strips in each coordinate respect the cap. The total mass is below \(k^2+k+r\) because
\[
 d(2k+v+d)<d(2k+154/3)=r+17/3<r+5+S.
\]
For \(7\le k\le27\) there are 189 pairs. For 56 of these, \(k\ge17\) and \(d\le9(k-16)/1024\), so the same mass check applies. For the other 133, compare the certified endpoints in `best.csv` directly with the claimed rational sides. These comparisons use only the supplied lower bounds.

Run `python3 -B frontier/strict/band.py` from the package root to recompute the coefficients, enumerate the pairs and check the finite arithmetic and receipts. Add `--replay` to discharge coverage for the 133 finite inputs, their predecessors and the mesh proof. The flags `--workers` and `--stock` work as for `uniform.py`. The wider result uses more finite coverage checks than the ten cases for \(r=-5\). Anyone who has already replayed the full `best.csv` with `--whole` and the mesh geometry can use the arithmetic check alone.

## Generic periodic witnesses

Markers 2305 through 2560 use the same signed periodic inputs, seam positions, mass calculation and wall-minimum check as [the earlier signed method](../polish/NET.md). Subtract 256 to decode the older marker format. The full interval calculation for these witnesses uses 16 slope bins, 48 offset bins and the original height denominator of 128. The entry point is `windows.joined_mass(w,k,d,A)`. Geometry is replayed for the original periodic witness once. Search proposals are unnecessary in the verifier.

For markers 2561 through 3072 use the same entry point and the [tilt-dependent branch selection](ASYMMETRIC.md).
