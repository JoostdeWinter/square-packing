# Directional charges for 94 squares

A computer-assisted proof of \(s(94)=10\) for freely rotated unit squares. The crucial additional constraint is that a collection of tiles whose projections all include the same prescribed scalar in every direction must intersect pairwise. The prescribed scalars need not be the projections of any point in the plane.

## Reproduction

Run this in the current directory using Python 3.10 or later and a C++17 compiler supporting signed 128-bit integers.

```sh
python3 -B verify.py
```

The optional `--sanitize` flag adds the undefined-behavior sanitizer. The optional `--quick` flag checks charge accounting and symmetry only. A proof requires a full replay. No solver, network or third-party Python module is required. The calculations are integer checks with assertions enabled.

## Why the inequality suffices

Suppose 94 unit squares with disjoint interiors fit a square of side \(L<10\). Dilate their centers by \(10/L\) about a corner without changing their orientations or sizes. They still fit. Any pair had a separating normal along which the projected centers were separated by at least the sum of their two strictly positive half-widths. This separation increases strictly. Thus the closed squares on side 10 are disjoint, even at their boundaries.

The following charges are nonnegative. Their combined cost is strictly less than 94 times the charge threshold \(T\). We show that every closed unit square on side 10 receives at least \(T\), while no charge can be used twice by disjoint closed squares. Summing gives the contradiction. The grid obtained by removing six tiles from a 10 by 10 grid attains the claimed side.

All table entries below are in units of \(10^{-9}\).

| Quantity | Value |
|---|---:|
| Lines in both directions | 92,479,884,200 |
| Directional selectors | 1,507,465,824 |
| Supplementary points | 1,906,552 |
| Total | 93,989,256,576 |
| Threshold per tile | 999,960,000 |
| 94 times threshold | 93,996,240,000 |
| Strict margin | 6,983,424 |

## Three types of charge

Every tile receives the measure of its intersection with each charged line segment and the weight of every covered point. These two kinds of charges cannot be counted twice in a disjoint family.

* `lines.txt` is a nonnegative 101 by 100 table. Entry \(i,j\), starting from zero, gives the mass uniformly distributed on \([j/10,(j+1)/10]\times\{i/10\}\). Add the transposed measure. The checker verifies both reflection identities directly.
* `points.txt` starts with the number of point seeds and \(T\). Each subsequent row gives \(i,j,w\), assigning mass \(w\) to \((i/20,j/20)\) and each of its seven images under the square symmetries. Multiplicities are retained. For a tenth-cell of tile centers the checker uses a point only when every corner of the cell has squared distance at most \(1/4\) to that point. The entire cell then has this property. Every tile contains the closed disk of radius \(1/2\) about its center.
* `selectors.txt` starts with the number of directional selectors. Each row gives the weight followed by 12 scalar values, in the order defined below. Add all eight symmetry images, retaining multiplicities.

## Directional selectors

Let \(q(v)\) assign a signed scalar to each direction vector \(v\), with \(q(\lambda v)=\lambda q(v)\) for every real \(\lambda\). A selector pays its weight to a tile \(K\) if
\[
 \min_{p\in K}v\cdot p\le q(v)\le \max_{p\in K}v\cdot p
 \qquad\text{for every }v.
\]
Two disjoint closed tiles have disjoint projected intervals for a strictly separating direction. They cannot both receive this selector's charge. This argument applies separately to each copy of each selector.

It suffices by homogeneity to specify \(q(1,z)\) and \(q(-z,1)\) on \(-1\le z\le1\). Both functions use linear interpolation on the knots
\[
 -1,\ -7/20,\ -2/20,\ 0,\ 2/20,\ 7/20,\ 1.
\]
The first six scalar entries in a row give the first function at the first six knots, and the next six give the second function at those knots. Scalar entries use denominator \(10^9\). At the final knot use \(q(1,1)\) from the first knot of the second list, and \(q(-1,1)=-q(1,-1)\) from the first knot of the first list. This gives a consistent homogeneous function. Symmetries act by \(p\mapsto Ap+b\), with \(A\) a signed permutation. The transformed selector is \(v\mapsto q(A^{\mathsf T}v)+v\cdot b\). The knot lists are preserved up to sign and permutation, and the interpolation agrees throughout each interval. Both checkers construct these transformed values.

By reflections and transposition one need only consider center coordinates \(x,y\in[0.5,5]\) and slope \(0\le t=\tan\theta\le1\). Write \(s=\sqrt{1+t^2}\). In the two directions \((1,z)\) and \((-z,1)\), the projected center coordinates are \(x+zy\) and \(y-zx\), respectively. Both projected half-widths are
\[
 \rho(z,t)=\frac{1+zt+|z-t|}{2s}.
\]
For fixed \(t\), both projected interval endpoints are piecewise linear in \(z\) with at most the break at \(z=t\). It suffices to check the knots and that one additional direction in each sector.

## Uniform selector tests on a box of poses

A box has a slope interval \([a,b]\) and moving center bounds as described in the [line proof](../eighteen/proof.md). The ranges `x.lo` through `x.hi` and `y.lo` through `y.hi` enclose all its centers in a rectangle. The checker uses this larger rectangle for the selector tests.

At a fixed knot \(z\), the minimum of \(\rho(z,t)\) over the interval occurs at \(a,b\), or at \(t=z\) if present. On each smooth piece the numerator is affine in \(t\) with nonnegative constant term, and the derivative has the sign of a nonincreasing affine function. The program uses the endpoint radii rounded down and, where applicable, the further lower bound \(\sqrt{1+a^2}/2\) at the interior break. The `Quick` test computes the intersection of the projected intervals over the center rectangle using these lower bounds. All 12 stored knot values must belong to these intersections. The two remaining endpoints follow by sign and permutation.

At the variable direction \(z=t\), the half-width is \(s/2\). The two `Rail` tests check the selector inequalities for every center of the rectangle at \(t=a,b\), using the fixed lower half-width \(\sqrt{1+a^2}/2\) rounded down. The knot tests above also use at most that same rounded lower half-width for each intervening knot. More precisely, at an intervening knot the radius in `Quick` is at most 20 times the integer radius in `Rail`, since `Quick` uses direction coordinates scaled by 20. For any fixed center in the rectangle the inequalities with this common half-width interpolate affinely through each subinterval. Thus they hold at \(z=t\) for every slope in the box. Together with the fixed knots this proves the selector pays every tile in the box.

The checker passes proved selector fees to descendants and considers each remaining selector at most once per child. It can discard a candidate at any stage because all fees are nonnegative. The initial coordinate filter, outer interval filters and traversal order therefore affect only cost. No filter can by itself award a fee. A selector that already paid in an ancestor is never inserted into its pending list. List entries refer to individual image copies, exactly as counted in the cost.

## Lines and pose coverage

For positive slopes the line calculation uses the chord interpolation in [proof.md](../eighteen/proof.md), without area terms. The checker factors each row into constant segments, checks the reconstruction and bounds the combined charges with eight interpolation coefficients per retained segment. Omitted line contributions are nonnegative. The point charge for the full tenth-cell is subtracted from the required threshold. A successful leaf meets the remainder using the line lower bound and selectors proved over the entire box. If the lines alone suffice, no selector lookup is necessary.

The roots consist of the 45 by 45 tenth-cells for the centers and the five slope intervals with endpoints \(0,1/16,1/8,1/4,1/2,1\), for a total of 10,125. The interval adjoining zero is further divided at the moving rails. The same board-boundary and subdivision rules as in the line proof apply. A failure to prove any root aborts the claim.

The zero-slope conclusion also follows by a limit. Approach each axis-parallel tile by positive tilts tending to zero, moving its center inward just enough for containment if necessary. For a finite line or point measure the mass of a closed tile is upper semicontinuous, since every point outside the limiting tile is eventually outside the approximating tiles. This also follows by applying the reverse Fatou inequality to the bounded indicators. The set receiving each selector is closed, being the intersection of the closed conditions for all directions. Its charge likewise cannot drop in the limit. The sum of the three types of charge at zero tilt is therefore at least \(T\).

## Arithmetic

The common scale for position, selector values and charges is \(G=10^9\). The slope denominator is \(D=2^{24}\). The [line proof](../eighteen/proof.md) gives the rounding details for the common geometric code. In particular the square root seed is corrected by integer comparisons, and the positive-line lower sums use signed 128-bit products. All credited values round downward. No floating-point result determines a certificate comparison.

The selector values after symmetry are bounded by \(22G\) in absolute value. The translation applied before that check is at most \(20G\). The fixed-knot numerator in `Quick` uses signed 128-bit multiplication, with \(G^2\) times an integer bounded by \(80D\). Its division uses a positive denominator. In `Rail`, the interpolation coefficients are nonnegative and sum to at most \(13D\), so the absolute interpolated numerator is at most \(22G\cdot13D<2^{63}\). The coordinate expressions use at most \((2\cdot 10+1)GD\cdot13<2^{63}\). There are at most 15,000 selector seeds and 10,000 point seeds, each of weight at most \(G\) and used with multiplicity eight. All costs and fees fit signed 64-bit arithmetic. The final margin is checked independently in Python with unbounded integers.

## Discovery and attribution

The line search began with the lower-left part of Poojan Vachharajani's published side-14 data, documented in the [source note](../eighteen/README.md) and distributed under the [Apache 2.0 license](../eighteen/Apache-2.0.txt). All line weights were reoptimized. Candidate selectors were found by identifying families of low-charge poses with common projected intervals. Alternating a numerical search for such families with constrained optimization gave the two main tables. An integer coverage search identified remaining deficits, which were used for another optimization pass and to choose small point supplements. Only the final integer data and proof checker are required for verification. Calculations and new code were prepared with OpenAI ChatGPT and Codex.
