# Extending the half-integer lower bound

Let s(n) be the least side of a square containing n independently rotatable unit squares with disjoint interiors. The following proposed inequality is proved by exact integration from an existing geometric certificate. It applies for every integer k ≥ 18.

$$
s(k^2+k-5)> k+\tfrac12+
\frac1{3.884k+235.7}> k+\tfrac12+\frac1{4k+234}.
$$

A transition that varies with distance to the walls and a separate covering measure for each corner give this form. Using the variable transition alone gives the weaker denominator 4k+241. The actual finite endpoints are larger. For instance, s(337) > 18.503334966571. Karakuş's earlier Theorem 4 gives 18.5 + 1/1554 ≈ 18.5006435 as the strict lower endpoint. This is a further application of Karakuş's field and de Winter's joining method. The base fields and geometric checks are prior work. The variable transition and use of the second field as a corner supplement are the additional steps here.

## Reproduction

Run in this directory using Python 3.10+ without optimization.

- `python3 audit.py` checks integrity of the upstream files, reconstructs all rational integrals, checks the uniform inequality and compares every finite claim to `endpoints.csv`. This quick check uses the pre-existing geometric lemmas below.
- `python3 -B cross.py` checks six integrals directly over the overlaid grid and rechecks the geometry of each transition at its actual displacement. Optional count arguments select other rows.
- `python3 -B local.py` rechecks the Karakuş field and the de Winter 70-square field once each for the entire family under Unix. It uses the original Karakuş driver and the faster de Winter integer coverage engine. These checks were run separately, as recorded in `geometry.log` and `supplement.log`. To replay just the first field add `--field-only`. To replay just the second, run `python3 -B supplement.py`. A C++17 compiler with signed 128-bit arithmetic and undefined-behavior sanitizer support is required.
- As a slower alternative, `python3 audit.py --geometry` uses the original Karakuş geometry engine with the original driver for the first field and the de Winter engine for the second. The unrelated input checks it runs have no role in the new inequalities.

The table contains 126 candidate endpoints for n = k² + k − 5 + j, 18 ≤ k ≤ 31, 0 ≤ j ≤ 8. All are strict bounds, but **only j = 0…4 improve the stated public comparison**, for 70 distinct counts in total. Other parts of the search may supersede some or all of these. Do not add these counts to overlapping results from other methods. Each row gives either a straight pair (a,b) or the marker (0,0) and a variable-transition cap Δ in the cap column. The supplement column indicates either the trimmed β patch or a copy of the G70 field in each corner. The mass and slack columns give the exact total mass and its slack below n. Each side is an exact decimal. The script tests the largest multiple of 10⁻¹² allowed by the stated mass, overlap and cap tests for each of three straight and five variable transitions and both supplement types when applicable. Increasing the best value by 10⁻¹² fails at least one test for that choice. This says nothing about optimality over other constructions.

## The base measure

Put L = k + ½, mesh m = 16, h = 116, T = h/m, and β = 0.00056. The file `upstream/data/field16.txt` supplies the Karakuş corner array C and wall array W, in units of 10⁻¹⁰. Cell indices are counted inward from the nearest board boundaries. Both indices below h use C. With just one index i below h and the other index j at least h, use W[i,(j−h) mod m]. Where both indices are at least h use density one. Wall rows are symmetric in phase and the distance between opposite bands is an integer. The folded array therefore agrees exactly with wall continuation across the midlines.

We use the following local statements checked in `upstream/periodic.py`.

1. In a corner with two adjoining periodic walls and density one inward, adding β throughout a tile guarantees mass at least one whenever its center lies in [0,T+¾]² and the tile stays inside the two board walls. All such tiles lie inside the local array of side T + 3/2.
2. In a single wall continued periodically in its long direction and continued by density one inward, every tile has mass at least one even without β. Translation by an integer reduces the tangential center to [1,2]. The array has density at least one at depth 113/16 or more. The exact low-angle wall test and the other angle bins overlap.

In the actual board supplement the density by β **once** on the following union, rounding out to whole cells as in de Winter's [#1246](https://github.com/jlevy/squares/issues/1246). Keep cells whose lower inward distances x,y from some corner satisfy max(x,y) ≤ T + √2 and x+y ≤ 2T + √5. Squaring positive excesses implements both tests exactly. Opposite bands are separated by at least 4. A tile meeting no band is covered by the center, and one meeting only one band by the wall statement. For a tile meeting two adjacent bands write c ≥ s ≥ 0 for the absolute direction cosines of an edge, in decreasing order. Its projection half-width is (c+s)/2. Its center lies within T + (c+s)/2 of both walls, so every point lies within T + √2 of both. The maximum displacement from center along the functional x+y is c. Thus x+y ≤ 2T+2c+s ≤ 2T+√5 everywhere in the tile. The entire tile receives β, so the first local statement applies.

The unsupplemented wall period has mass T. For k ≥ 18 the four supplemental patches are disjoint, as their inward extent is at most 139 cells and the side is at least 296 cells. Their areas are constant, and the corner arrays are fixed. The difference between squared side and total mass is therefore constant for all these k. Exact summation gives the mass

$$
M_0=k^2+k-5-S,\qquad S=322028520139/640000000000.
$$

## The joining lemma with a variable transition

Let f cover every unit tile on [0,L] × [0,H]. Fix a displacement 0 < d < 1/16. At transverse coordinate y, choose A(y), B(y) with d ≤ A(y) < B(y) ≤ L. Assume that whenever |y−z| ≤ √2,

$$
B(y)-A(z)\ge\sqrt{2-(y-z)^2}.
$$

Enlarge the rectangle horizontally by d. Use f(x,y) to the left of A(y), f(x−d,y) to the right of B(y), and their maximum in between. This extends de Winter's joining lemma by letting the transition vary across the rectangle.

Take any contained unit tile. If every point (x,y) has x ≤ B(y), the new density dominates f on the tile, which also lies in the old rectangle. Otherwise some point (x,y) has x > B(y). Every other point (u,z) in that tile is at distance at most √2 from (x,y). Hence u ≥ x − √(2−(y−z)²) > A(z), and the shifted copy covers the entire tile after translating it back by d. Thus the enlarged rectangle has a covering density. Apply the same lemma vertically to enlarge the other dimension. The resulting density need not be symmetric.

### A discrete choice of transitions

Set N = mL, m = 16. For a transverse coordinate y use the index i = min(⌊my⌋,N−1), in both joins. On the second join the transverse span is L+d, so the final index includes the last interval of width d. Let A(y) = aᵢ/m+d and B(y) = bᵢ/m. For a **straight** transition the pair (a,b) is constant and (b−a)/m−d ≥ √2 suffices.

For a **variable** transition put u = min(i,N−1−i). Use this profile, found by a discrete minimum-cut search. Checking it requires no optimization.

| u | 0–127 | 128–129 | 130–131 | 132–133 | 134–138 | 139 | 140 | ≥ 141 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| aᵢ | 81 | 84 | 89 | 92 | 96 | 100 | 105 | 116 |

Choose a positive cap Δ ≥ d. For h = 0,…,23 let R(h) be the smallest integer r > mΔ satisfying

$$
(r-m\Delta)^2 + \max(h-1,0)^2 \ge 2m^2.
$$

Put bᵢ = max{aⱼ + R(|i−j|) : 0 ≤ j < N, |i−j| ≤ 23}. For indices i,j the transverse separation is at least max(|i−j|−1,0)/m, even on the extended final interval. If |i−j| ≥ 24 the two points cannot belong to a unit tile. Otherwise the definition of bᵢ ensures the required inequality. Since bᵢ ≤ 140 < N, neither join uses a copy outside its domain.

### Exact integral

In each coordinate the N ordinary intervals [i/m+d,(i+1)/m) have width 1/m−d and keep the original index. At positions j/m there are N+1 transition intervals of width d. For a row p and its chosen pair (a,b) their values J(p) are p[j] for j ≤ a, p[j−1] for j ≥ b and max(p[j−1],p[j]) between.

Let F be the sum of all integer densities in the base array. Apply J to each row i with (aᵢ,bᵢ) and call the sum of the resulting N by N+1 array G. Next apply J to each column j of this new array with the pair indexed by min(j,N−1). Call the final sum Z. Ordinary x intervals retain the original column index, so the two mixed sums coincide by transposition of the base array. With D = 10¹⁰ the exact enlarged mass is

$$
M(d)=\frac{(1/m-d)^2 F+2d(1/m-d)G+d^2Z}{D}
=M_0+c_1d+c_2d^2,
$$

where c₁ = 2(G−F)/(mD) and c₂ = (Z−2G+F)/D.

## Uniform bound using the trimmed β patch

With Δ = 0.0035, for every k ≥ 18 the coefficients are exactly

$$
c_1=2k+121.356498122575,\qquad c_2=15.0110722239.
$$

Here is a justification for all k, beyond the finite arithmetic tests. For any row p let Hᵢ(p) = sum J(p) − sum p using the index i. By cancellation this depends only on p[aᵢ],…,p[bᵢ−1]. The profile of bᵢ depends only on inward index u. Indeed, for each candidate j on the far half there is a reflected index on the same half with the same aⱼ and no greater distance. Also aᵢ is nondecreasing in u and constant from 141, so candidates past 141 cannot improve on the nearest point of this plateau when u < 141. For u ≥ 141 the maximum is attained at j = i. In this case (aᵢ,bᵢ) = (116,139), and always bᵢ ≤ 139.

To increase k by one, insert 16 rows and 16 columns starting at index 148 of the original array. There is room because N ≥ 296. This is a whole wall period in both directions, clear of the supplements. All old entries retain their values. All old rows retain their profile pairs, because both sides of the insertion are on the plateau. Now G−F is a sum of Hᵢ over the original rows. The terms for old rows are unchanged. Each new row contributes D because its entries at columns 116 through 138 are all unit density. Thus G−F increases by 16D.

Similarly, Z−G sums H over the N+1 columns after the first join. For column j ≤ 138 only original columns ≤ 138 matter, so its H is unchanged. For j ≥ 139 the first join simply copies original column j−1 in every row, since all bᵢ ≤ 139. After insertion the old transition columns 139 through 148 keep their indices, while 149 through N move forward by 16. Their transverse profile pairs stay fixed, including for the final clamped index. Their H values depend only on original rows ≤ 138, hence are unchanged. The new transition columns 149 through 164 each contribute D, again by the plateau and unit central density. Consequently Z−G also increases by 16D. This proves that c₁ increases by two and c₂ is constant. Exact summation at k = 18 determines both values. The audit repeats the sum through k = 31.

Put t = 4k+241 and d = 1/t. At k = 18, d < Δ and S t > c₁ + c₂/t by exact arithmetic. As k increases, S t−c₁ has positive slope 4S−2 and c₂/t decreases. Hence M(d) < k²+k−5. This proves the claimed bound for every k ≥ 18. As an additional consequence, combining it with the published T-403 strict endpoints for 105, 127, 151, 177, 205, 235, 267 and 301 extends the same inequality to all k ≥ 10. Those eight earlier cases have excess at least 0.006, whereas 1/(4k+241) < 0.004 for k ≥ 10.

In every case, disjoint tile interiors imply additive mass because boundaries have area zero. Each tile must receive at least one unit of mass, so a total below n excludes n tiles. Compactness of bounded centers and orientations and closedness of the packing constraints give strictness for s(n).

## A stronger supplement from a second certified measure

For small increases d we can discard the uniform β supplement and use another covering measure after joining. Let U = 8.68363 and μ be the de Winter T-403 field `G70_8.68363.txt` on [0,U]². Its mass is 1749999997464861106697/25000000000000000000 < 70. The grid verifier checks that each contained unit tile has μ-mass at least one. Merely knowing s(70) > U would not suffice. The argument uses the actual covering measure.

First join the **unsupplemented** Karakuş base using the same two transitions. Place a copy of βμ in each of the four corners of the enlarged board by suitable reflection and translation. Require

$$
T+\sqrt2+d\le U.
$$

To see why this works, take an arbitrary tile in the enlarged board. Undo the vertical join by the whole-tile comparison proved above, then undo the horizontal join. This selects a single translation of the tile into the original board, by either zero or −d in each coordinate. Its original mass in the unsupplemented field is a lower bound for its mass in the joined base. If the translated tile meets at most one wall band, that mass is at least one. Otherwise, the corner lemma gives mass at least 1−β. Every point of the translated tile lies within T+√2 of each of the two relevant walls. Undoing the translation and accounting for the enlargement raises each inward distance by at most d, including at the right and top walls. Consequently the original tile in the enlarged board lies in the corresponding copy of [0,U]² and gains at least β from this single corner. This proves coverage without making any assumptions about the side length of other tiles.

For the variable transition with Δ = 0.0035 the joined base, before the four new contributions, has exact mass

$$
k^2+k-5-\frac{429974120139}{640000000000}
+(2k+121.337038122575)d+15.0105122239d^2 .
$$

Indeed the same insertion proof applies to the unsupplemented field. All affected center entries used in the insertion argument are unit density in both cases. Add 4β times the exact mass of μ. For the uniform statement we may conservatively substitute 70 for that mass. Set

$$
S'=\frac{429974120139}{640000000000}-4\beta\cdot70,
\quad t'=3.884k+235.7,
\quad d=1/t'.
$$

At k = 18, d < 0.0035 and even T + √2 + 0.0035 < U. Exact arithmetic gives S′t′ > 2k + 121.337038122575 + 15.0105122239/t′. The left side grows faster in k than the right since 3.884 S′ > 2. Thus the enlarged mass is strictly below k²+k−5 for every k ≥ 18. Since 3.884k + 235.7 < 4k + 234 throughout this range, the simpler denominator 4k + 234 works too. As before, the previously established T-403 endpoints extend both bounds to the integers 10 ≤ k ≤ 17.

## Credits and source integrity

- Hakan Karakuş, [How little can half a unit cost?](https://github.com/Hakkush-07/square-packing/blob/f87a04859c27c63857464c8253254f3d59316ed0/papers/how-little-can-half-a-unit-cost.pdf), especially Sections 1–6, [issue #1228](https://github.com/jlevy/squares/issues/1228). The `upstream/` files including the original checks, sources and notices come from the #1246 archive and preserve the original project licenses.
- Joost de Winter, [issue #1246](https://github.com/jlevy/squares/issues/1246), [archive at 284c9ff](https://github.com/JoostdeWinter/square-packing/blob/284c9ff0e939c6b0ef180048f1b8eb0e6d02d604/attachments/SquarePacking-LowerBounds.zip), especially PROOF.md §§2–4. That calculation treats k = 12–17, including seam (81,104) at 16 and 17. Here we extend its integral and establish a variable transition lemma and bounds for larger k. The unmodified `quick.cpp`, its arithmetic notes, the grid verifier and the 70-square density are from the same package. See also the notices for Hiroaki Hosono, Joost de Winter and the Squares Project in `upstream/licenses/`.
