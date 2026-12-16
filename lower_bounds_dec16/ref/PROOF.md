# Joining translated densities to exclude square packings

> **Historical scope.** This supplement treats the first 19 direct certificates and their 40 implications in bounds.csv. For the complete release, see [README.md](README.md), [results.csv](results.csv) and [SquarePacking.pdf](SquarePacking.pdf).

Research note, 13 December 2026. All terminating decimals in the claims are exact. The results are proposed as computer-assisted lower bounds for the unconstrained square-packing problem. The computations were performed in this workspace. They have not been independently reviewed or registered with The Squares Project.

## 1. What is being proved

Let s(n) denote the minimum side of a square containing n independently rotatable unit squares with disjoint interiors. The minimum exists. For bounded sides, both centers and orientations lie in compact sets, and containment and interior-disjointness are closed conditions. For the latter, two overlapping interiors would still overlap under small perturbations.

Suppose a nonnegative integrable density on a board has total mass M less than n, and every unit square contained in the board captures mass at least 1. Since boundaries have area zero, a packing would require at least n mass. This contradiction and attainment give the strict inequality s(n) > side. A density can also extend beyond the board, since counting the whole mass only weakens the test.

The new geometric step in this note is Section 3. Section 2 describes the change to the supplemental density. The inputs are Hakan Karakuş's two certified fields and finite measures in [issue 1228](https://github.com/jlevy/squares/issues/1228), building on work by Hiroaki Hosono and Joost de Winter. The case-by-case data in bounds.csv compare to the stronger of the 13 December Squaremath survey and that filing, including its transfers. The scope of the comparison does not imply worldwide priority.

## 2. A smaller region for the supplement

Use the periodic construction in Karakuş, [How little can half a unit cost?](https://github.com/Hakkush-07/square-packing/blob/f87a04859c27c63857464c8253254f3d59316ed0/papers/how-little-can-half-a-unit-cost.pdf), Sections 1–5. The length is L = k + 1/2. With m cells per unit, h rows of a corner, T = h/m and supplemental density β, the parameters are

| k | m | h | T | β |
|---|---:|---:|---:|---:|
| 12–15 | 8 | 42 | 5.25 | 0.0007 |
| 16–17 | 16 | 116 | 7.25 | 0.00056 |

Each entry in the supplied arrays is a density in units of 10⁻¹⁰. Inward cell indices i and j start at zero at the nearest two walls. When both are below h use C[i,j]. When only u = min(i,j) is below h, use W[u,(max(i,j) − h) mod m]. Otherwise use density one. The gap L − 2T is an integer at least two, and each wall row is symmetric under reversal. Thus folding at the midpoint gives the intended periodic wall on both sides.

The inherited geometry tests give the following local statements.

* If a tile meets no band of depth T it is in the constant center. If it meets just one band, the wall continued with density one inward gives it mass at least one, without the supplement.
* If it meets two adjacent bands, a local corner with the two adjoining periodic walls, density one in the center and a uniform supplement β throughout the tile gives mass at least one. Opposite bands are separated by at least 2, exceeding the tile diameter. The local base field agrees with the actual base on this tile.

The two tests are precisely the corner and wall checks in upstream/periodic.py. The center coordinates in the corner case are at most T + √2/2 < T + 3/4. The local array extends to T + 3/2. For the wall case one may translate tangentially by an integer into the checked period. The last rows are everywhere at least one. Separate exact checks for small tilt and the remaining angles overlap. The replay logs record both parts.

Use the following supplement **once on a union**, even where different corners qualify. In the inward coordinates x,y of any one corner retain the region

    max(x,y) ≤ T + √2,       x + y ≤ 2T + √5.

Why does this suffice? Let c ≥ s ≥ 0 be the magnitudes of the larger and smaller direction cosines of an edge. Then c² + s² = 1. The minimum x and y of a tile meeting the two bands are separately at most T. Both center coordinates are consequently at most T + (c+s)/2. Each point has both coordinates at most T+c+s ≤ T+√2. The support of the centered tile in direction (1,1) equals (|c+s|+|c−s|)/2 = c, also after reflection. Thus x+y ≤ 2T+2c+s ≤ 2T+√5 by Cauchy–Schwarz. This proves that the entire tile receives the required β. The one-band and center tests already work on the base.

To round outward to whole cells, keep β if the inward lower coordinates of a cell satisfy both inequalities. The test uses the distances to the nearest walls, which minimize both expressions over all four corners. This choice can only enlarge the union. Squaring the nonnegative excesses avoids irrational arithmetic. All cell boundaries are immaterial to the integrals.

## 3. Joining two copies

Let f cover every unit tile in [0,L] × [0,H] with mass at least one. Choose a displacement d > 0 and two positions d ≤ A < B ≤ L with B − A ≥ √2. On [0,L+d] × [0,H], use

* f(x,y) to the left of A,
* max(f(x,y), f(x−d,y)) between A and B,
* f(x−d,y) to the right of B.

Every unit tile has x-projection of length at most √2. If its rightmost point is at most B, the new density dominates f on the whole tile. Otherwise its leftmost point is at least A, and the density dominates the shifted copy on the whole tile. Translation by −d in x takes that tile back to the original board. In either case it captures at least one unit of mass. Choices on the two separating lines may be ignored.

Apply the same lemma in y on the enlarged rectangle. The second application requires only the coverage just proved. No compatibility between different tiles' chosen copies is necessary. Counting always uses the one final density on disjoint original tiles.

## 4. Exact integral

Take A = a/m + d and B = b/m. The following table fixes every parameter.

| n | k | m | a | b | d | Strict lower endpoint |
|---:|---:|---:|---:|---:|---:|---:|
|151|12|8|16|28|0.00018927|12.50018927|
|177|13|8|16|28|0.00002244|13.50002244|
|205|14|8|48|60|0.00002168|14.50002168|
|235|15|8|56|68|0.00002131|15.50002131|
|267|16|16|81|104|0.00359784|16.50359784|
|301|17|16|81|104|0.00336782|17.50336782|

In each case d < 1/m and (B − A)² > 2. In each coordinate split at all original and shifted mesh lines. If N = mL, there are N intervals of width r = 1/m − d on which the old and shifted mesh indices agree. There are also N+1 intervals of width d at j/m, j = 0,…,N. For each original row p, the latter values q are

    q[j] = p[j]                    for j ≤ a,
           max(p[j−1],p[j])        for a < j < b,
           p[j−1]                  for j ≥ b.

Write F for the sum of the original integer array after adding the single supplement, G for the sum after applying this rule across each row and Z for the sum after applying it in both directions. The original matrix is symmetric, so the two mixed sums coincide. The integral is exactly

    M = (r² F + 2rd G + d² Z) / 10¹⁰.

The file logs/arithmetic.txt records the exact masses. Every mass is strictly below n. The checker also verifies that increasing d by another 10⁻⁸ makes this particular mass test fail. That control says nothing about other densities or the true optimum. A second program, crosscheck.py, reconstructs the whole board from its four corners, visits every rectangle in the overlay of the two meshes, takes the appropriate maximum and sums integer products. It shares the field data, not the integration routine or the angular verification.

## 5. Additional finite certificates

Each row in finite.tsv is a separate calculation using the corresponding original rational rectangle measure, without the new periodic construction. The only parameter changed in the geometric verification is the side of the concentric board being tested. The frame, rectangle weights and subdivision depth are unchanged. Values of the board side greater than the frame side are allowed. The measure vanishes outside the frame, and the complete mass is still counted.

The unmodified code in upstream/finite.py checks nonnegativity, expansion under the eight symmetries with multiplicity and total mass less than n. Write S for the measure frame and L for the proposed board. Reflect the tile center into the lower-left quadrant. Transposition and quarter-turn symmetry allow angles 0 to π/4. For t = tan(θ/2), the half extent is (1+2t−t²)/(2+2t²), increasing on this interval. In each angle interval, using its lower endpoint u, both center coordinates range from (S−L)/2 + (1+2u−u²)/(2+2u²) to S/2, rounded outward. This includes every possible pose, even for an overhanging board.

The checker covers 84 initial angle intervals. It takes an inscribed polygon valid over each angle interval and bounds the captured mass on center boxes. The square root of the overlap area with a fixed rectangle is concave under translation on its positive support by Brunn–Minkowski. A triangle whose three vertex areas are positive therefore admits the squared barycentric lower estimate. Other rectangle contributions may be discarded. The checker uses exact integer lower bounds, subdividing unresolved boxes in position or angle. See upstream/README.md and the cited paper for details. Each accepted run in logs/finite.txt has least ≥ 2⁴⁸, the integer representation of unit mass. Failed search trials are excluded.

## 6. Consequences for other counts

Suppose s(m) > B, k = floor(√m), j = floor(√n) ≤ k and n + k² − j² ≥ m. A packing of n tiles in side B − (k−j) would have side at least j by area. Add a top strip of (k−j) rows of k tiles and a right strip of (k−j) columns of j tiles. The strips fit in side B and have disjoint interiors, filling k² − j² new positions. Delete any excess. This contradicts s(m) > B. Hence s(n) > B − (k−j). For j=k this reduces to deletion. The border transfer is due to [Joost de Winter, issue 1222](https://github.com/jlevy/squares/issues/1222).

The sheet bounds.csv retains the strongest consequence of the direct inputs at each improved count. Each row has one source count. The column prior_lower is the stronger comparison endpoint from issue 1228 or the survey (displayed precision). gain_approx is the difference of the two endpoints. The survey column is a snapshot for context only. No optimality claim follows.
