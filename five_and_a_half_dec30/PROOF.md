# Five and a half square units of unused area

29 December 2026 · Joost de Winter · Computer-assisted proof

Write $P(L)$ for the maximum number of unit squares that fit in a square of side $L$. The squares may rotate freely. Their interiors must be disjoint, and touching is allowed. Write $s(n)$ for the minimum side at which $n$ tiles fit.

## Theorem 1. Exact capacity on an interval

For every integer $7\le k\le31$,

$$P(L)=k^2\qquad\text{for all}\quad k\le L\le\sqrt{k^2+13/2}.$$

For example, exactly 49 tiles fit at side 7.45. They fit on a $7\times7$ grid, and the proof below excludes 50 there. At the other end of the range, exactly 961 tiles fit at side $\sqrt{967.5}$.

**Proof.** The grid supplies the lower bound on $P(L)$. If a larger packing existed, a subset of $k^2+1$ tiles would also fit. For $k=7$ and $21\le k\le31$, the area certificates listed below give $s(k^2+1)>B$. Each last numerical column is positive by exact rational arithmetic. The right endpoint of the interval is therefore strictly less than $B$. The same proof gives the exact maximum all the way up to $B$.

| $k$ | Count excluded | Test side $B$ | $B^2-k^2-13/2$ | Evidence |
|---:|---:|---:|---:|---|
| 7 | 50 | 7.45 | 0.0025 | additional |
| 21 | 442 | 21.1544 | 0.00863936 | additional |
| 22 | 485 | 22.1474 | 0.00732676 | #1501 |
| 23 | 530 | 23.141 | 0.005881 | #1501 |
| 24 | 577 | 24.1352 | 0.00787904 | #1501 |
| 25 | 626 | 25.1298 | 0.00684804 | #1501 |
| 26 | 677 | 26.1248 | 0.00517504 | additional |
| 27 | 730 | 27.1202 | 0.00524804 | #1501 |
| 28 | 785 | 28.116 | 0.009456 | #1501 |
| 29 | 842 | 29.112 | 0.008544 | #1501 |
| 30 | 901 | 30.1083 | 0.00972889 | #1501 |
| 31 | 962 | 31.1048 | 0.00858304 | additional |

The table can be checked directly with [capacity.py](capacity.py), using only area grids and the geometric code. The tags identify files also used in [#1501](https://github.com/jlevy/squares/issues/1501) and the additional files here. No historical numerical premise is needed to replay these twelve rows.

For $k=8$, [#1325](https://github.com/jlevy/squares/issues/1325) gives $s(65)>8.42350067$ and $8.42350067^2>64+13/2$. For $9\le k\le20$, [#1325](https://github.com/jlevy/squares/issues/1325) and [#1344](https://github.com/jlevy/squares/issues/1344) give $s(k^2+1)^2>k^2+1+49/8>k^2+13/2$. This supplies every remaining row.

**Uniform side increment.** The table for 962 alone implies $P(k+0.1048)=k^2$ for all integers $1\le k\le31$. A packing with one more tile would give 962 tiles at side $31+0.1048\le 31.1048$ by adding $31-k$ borders as described below.

## Theorem 2. Unused area below the next integer side

For $7\le k\le31$, let $k\le L<k+1$. If $n>k^2$ tiles fit at side $L$, then

$$L^2-n>11/2.$$

Equivalently, for a nonsquare $49\le n\le1023$, either $s(n)=\lceil\sqrt n\rceil$ or $s(n)^2>n+11/2$. In particular,

$$s(n)^2\ge\min\{\lceil\sqrt n\rceil^2,n+11/2\}.$$

**Proof.** Area forces $k^2<n<(k+1)^2$. There are 950 such counts in the stated rows, including 927 through 1,000. For each, the finite argument below supplies either the exact value $k+1$ or a lower bound $s(n)\ge B$ with $B^2>n+11/2$. The former rules out the hypothesis $L<k+1$. The latter gives the strict conclusion even when the lower bound on side is weak. Conversely the grid always gives $s(n)\le k+1$. The two formulations follow. Theorem 1 follows as a special case and also has the shorter verification above.

**Which counts can leave at most $11/2$ empty?** For each such side $L$ they are exactly the integers in

$$\lceil L^2-11/2\rceil\le n\le k^2.$$

The left inequality is the waste constraint. The right follows from Theorem 2. Every integer between them is attained by removing tiles from a $k\times k$ grid. The interval is empty if the lower endpoint exceeds $k^2$. This consequence concerns the possible counts. It implies no uniqueness of a packing or exact value of $s(k^2+1)$.

## What has changed since #1501

The [posted five-unit proof](https://github.com/JoostdeWinter/square-packing/tree/c94cd7679ba1e71d93152e3f64fc8ed097516d4b/five_units_dec29) treated $6\le k\le31$ with a correction of 5. The correction here is $11/2$ for $7\le k\le31$. The row $k=6$ retains its earlier status. The new proof does not rely on the reported equality at 43. The earlier theorem drew on Hakan Karakuş's [Five units above the area bound](https://github.com/Hakkush-07/square-packing/blob/67b915fc4a47e7d2af7c763e2f30c10cb22c62d8/papers/five-units-above-the-area-bound.pdf) and [#1494](https://github.com/jlevy/squares/issues/1494).

After applying the submitted results, their border consequences and the formulas included in [compare.py](compare.py), 24 counts still needed stronger evidence for the $11/2$ threshold. They comprise 50 and 23 counts in rows 21 through 31. This is a different set from the 24 exceptions to the older five-unit calculation. The comparison is against the specified sources and is separate from the proof.

## Why a table proves a bound

Put a nonnegative integrable density on a board of side $L$. Suppose every contained unit square has integral at least one, in every position and orientation, and the total integral is strictly less than $n$. An $n$-packing on that board would have integral at least $n$, since common boundaries have zero area. This is impossible. A smaller board embeds in this board. Compactness of the centers and angles, with non-overlap and containment closed under limits, gives attainment of the infimum. Hence **$s(n)>L$**.

A border step transfers a bound down one row. If $k^2+m$ tiles fit at side $\ell$ with $k\le\ell<k+1$, add $k$ tiles in $[\ell,\ell+1]\times[0,k]$ and $k+1$ tiles in $[0,k+1]\times[\ell,\ell+1]$. This gives $(k+1)^2+m$ tiles at side $\ell+1$. Taking the contrapositive transfers a strict lower endpoint $k+1+r$ to $k+r$. It also transfers a weak endpoint with the corresponding weak inequality. More tiles at the same side cannot be easier.

For a measure with line weights the same counting argument gives $s(n)\ge L$. If the original side were strictly smaller, dilate center coordinates by the ratio of the sides while preserving each tile's size and orientation. Distances from all walls grow. For any pair the projected distance of the centers on a separating axis strictly exceeds the sum of the half-widths after dilation. This makes the closed squares disjoint, so line mass is counted at most once.

## Verification of the area tables

### Exact mass and continuum coverage

Each file in `area` has three lines. The header gives $n,V,N,S,D$, with $S=10^9$ and $D=10^{10}$. The board side is $V/S$. The next line gives increasing integer knots $z_0=0,\ldots,z_N=V$, reflected about the midpoint. The last line represents nonnegative densities in units of $1/D$. Fold interval $i$ to $f(i)=\min(i,N-1-i)$. For interval pair $i,j$ set $a=\min(f(i),f(j))$ and $b=\max(f(i),f(j))$. Its integer entry $d_{ij}$ is at zero-based index $b(b+1)/2+a$. The checker sums

$$M=\frac{\sum_{i,j}d_{ij}(z_{i+1}-z_i)(z_{j+1}-z_j)}{DS^2}<n$$

twice, using the full board and folded multiplicities. The exact fractions are in `prices.csv`.

The remaining computer step is the universal lower integral. The code uses the geometric engine of #1290. Reflections put the center in the lower-left half of each coordinate. A swap of coordinates, if needed, brings the angle modulo a quarter turn into $[0,\pi/4]$. The 84 roots use intervals $[(2j-1)/400,(2j+1)/400]$ for $\tan(\theta/2)$, from $j=0$ to 83. They cover $[0,\sqrt2-1]$. Each refinement divides the parameter interval into thirds and retains every child meeting the target. For a lower endpoint $p/q$ clipped to zero the half-span is $(q^2+2pq-p^2)/(2(q^2+p^2))$. This increases over the angle range. The lower center constraint rounds down and the upper one rounds up.

The half-span is at most $\sqrt2/2<3/4$. For $L<22$ it is enough to keep cells beginning at most $L/2+3/4$ from the wall. Otherwise, in each coordinate split center space at 8. Centers up to 8 see only the window $[0,9]$. Larger centers see only $[7,17]$, since $L/2<16$. The high window is translated back by 7. Both mixed windows are checked. Cropping nonnegative integrals is conservative.

For every root the checker subdivides the continuous placement domain. It bounds cell intersections by inward polygons and credits whole cells only on certified enclosure. Shared geometry across translates retains distinct densities and separate pass tests. See [arithmetic](engine/ref/ARITHMETIC.md), [implementation](engine/accelerated/NOTES.md) and [translated boxes](engine/accelerated/TRANSLATIONS.md). All roots must return an affirmative bound at least $2^{48}$ in the checker units. An unresolved box never certifies anything. The wrapper retries an entire root with a finer angular subdivision if necessary.

### The near-horizontal interval on the side-7.45 board

The test for 50 tiles uses depth 10 at the angular root $j=0$ and depth 8 at $j=1$. The other roots use the usual adaptive levels. Each refinement replaces $(a,b)$ by $(3a+i,3b)$ for $i=-1,0,1$ and keeps every feasible child. For the deepest extension $b\le200\cdot3^{10}=11,809,800$ and $0\le a/b\le1/400$. For the other roots $b\le200\cdot3^8$ and $a/b<1/2$. Thus the integer direction denominator $E=b^2+a^2$ stays below $2\cdot10^{14}$. This replaces the earlier input limit $10^{13}$ in the Python angle generator and the C++ readers.

The direction integers $C=b^2-a^2$ and $H=2ab$ lie between zero and $E$. Their sums fit in 64 bits. The norm check has intermediate size below $2(2\cdot10^{14})^2<2^{97}$. For the exact supporting planes, $G=2^{30}$, $A_Q=10^7$, and the angular error numerator is at most $A_Q/20$. Each vertex coordinate has absolute value at most $G$. A bound of $8GA_Q(2\cdot10^{14})<2^{105}$ covers the dot products, scaled numerators and rounding in the direction calculation. These operations use signed 128-bit integers. Subsequent lattice area calculations keep the original scales. The test for coverage is unchanged.

Both the grouped and original ungrouped computations for this board gave a minimum lower bound of $2^{48}+91$ checker ticks. The two paths share mathematical estimates. A failed earlier subdivision was never used as evidence.

### Periodic covers with line weights

The historical and additional periodic tables allow nonnegative line measures. The placement check is on the base board of side $L_0$. With the tile threshold normalized to one, write $C$ for its mass, $S$ for the mass in a central strip of width one and $P_1$ for the mass in a central unit cell. Inserting $j$ unit periods along each coordinate produces the exact mass

$$C+2jS+j^2P_1.$$

Each central interval has length at least $1+\sqrt2$. Each tile projection has length at most $\sqrt2$. A projection meeting a wall region can be left in place or translated back by $j$ from the opposite wall. A projection wholly in the extended periodic region can be shifted by an integer to start in the first unit of that region. Its far end then still lies in the original periodic region. The two coordinate choices preserve tile orientation and measure, including line weights. The exact translation identities and half-open boundary conventions are in the [periodic proof](engine/periodic/PROOF.md). A mass strictly below $n$ gives $s(n)\ge L_0+j$ by the dilation argument.

The original program used a floating estimate for the curvature allowance in the interpolation step. [The present calculation](engine/periodic/INTEGER.md) bounds it by directed integer arithmetic. The distance from a grid knot is formed in fine coordinates before division by a slope. Square roots used in a bound are certified by squaring. Heuristics can still choose the order or direction of subdivision.

### Why the last row also covers counts above 1,000

The registered range of [#1461](https://github.com/jlevy/squares/issues/1461) ends at 1,000. For 1,001 through 1,015 we use the original geometric tables and the extension proof directly. The six cases 1,001, 1,002, 1,007, 1,008, 1,012 and 1,013 also appear in the scope discussion in [PR #1503](https://github.com/jlevy/squares/pull/1503).

For each row set $j=15$, so the extended board has side $B=L_0+15$ and total mass $M=C+30S+225P$. The third column is a weak lower bound on $s(n)$. The fourth is a lower bound rounded down to nine decimal places. Its positivity is the strict mass comparison. The final column is exact. Consequently every row gives $s(n)^2>n+11/2$. The values of $C,S,P$ and all exact mass differences are in [prices.csv](prices.csv) and [above1000.csv](above1000.csv).

| $n$ | Base side $L_0$ | $B$ | $n-M$ at least | $B^2-n-11/2$ |
|---:|---:|---:|---:|---:|
| 1001 | [16.75](historical/16.75.txt) | 31.75 | 0.00981468 | 1.5625 |
| 1002 | [16.7614](historical/16.7614.txt) | 31.7614 | 0.324245107 | 1.28652996 |
| 1003 | [16.7758](historical/16.7758.txt) | 31.7758 | 0.401489019 | 1.20146564 |
| 1004 | [16.7912](historical/16.7912.txt) | 31.7912 | 0.44518951 | 1.18039744 |
| 1005 | [16.806](historical/16.806.txt) | 31.806 | 0.511028249 | 1.121636 |
| 1006 | [16.8218](historical/16.8218.txt) | 31.8218 | 0.540218953 | 1.12695524 |
| 1007 | [16.84](historical/16.84.txt) | 31.84 | 0.382989995 | 1.2856 |
| 1008 | [16.857](historical/16.857.txt) | 31.857 | 0.285377553 | 1.368449 |
| 1009 | [16.872](historical/16.872.txt) | 31.872 | 0.255478648 | 1.324384 |
| 1010 | [16.8852](historical/16.8852.txt) | 31.8852 | 0.479690164 | 1.16597904 |
| 1011 | [16.8996](historical/16.8996.txt) | 31.8996 | 0.552081257 | 1.08448016 |
| 1012 | [16.92](historical/16.92.txt) | 31.92 | 0.260681895 | 1.3864 |
| 1013 | [16.933](historical/16.933.txt) | 31.933 | 0.400288532 | 1.216489 |
| 1014 | [16.9478](historical/16.9478.txt) | 31.9478 | 0.421554278 | 1.16192484 |
| 1015 | [16.96](historical/16.96.txt) | 31.96 | 0.563053259 | 0.9416 |

The mode `python -IB check.py --mode above1000 --threads 4 --trap` replays the 15 base covers as well as their extensions. The results for 1,016 through 1,023 follow from the earlier side-32 eight-deletion theorem by monotonicity.

## Finite accounting for Theorem 2

The file [family.csv](family.csv) gives every implication separately. Only the rows with $n\ge49$ enter this theorem. The 12 earlier nonsquares are retained for comparison.

* For $k=7,8$ use the new table at 50, [#1325](https://github.com/jlevy/squares/issues/1325) and the earlier exact values at [59](https://squaremath.org/cases/59.html) and [75](https://squaremath.org/cases/75.html), followed by monotonicity.
* For $9\le k\le20$ use the strict $49/8$ bound from #1325 and #1344 through $(k+1)^2-7$. From $(k+1)^2-6$ use the six-deletion result in [#1290](https://github.com/jlevy/squares/issues/1290) and the earlier $s(190)=14$.
* For $21\le k\le31$, the last eight entries per row follow from [#1416](https://github.com/jlevy/squares/issues/1416), [#1405](https://github.com/jlevy/squares/issues/1405) and [#1399](https://github.com/jlevy/squares/issues/1399). The other 484 counts are partitioned below.

| Source | Counts | Details |
|---|---:|---|
| [#1461](https://github.com/jlevy/squares/issues/1461) | 432 | 60 periodic profiles, with the extensions past 1,000 justified here |
| [#1344](https://github.com/jlevy/squares/issues/1344) | 2 | The direct proof at 731 and its border consequence at 678 |
| [#1494](https://github.com/jlevy/squares/issues/1494) | 16 | Karakuş’s tapered interpolation applied to six of the profiles |
| Area and periodic tables in this release | 34 | 23 counts require an update to the earlier bounds. The remaining 11 already follow from #1501. |

For 731 the older proof permits small local deficits. It adds their worst possible total to the mass before comparison with 731. Its [proof](prior731/V2.md) and [replay](prior731/check731.py) are included. For #1494, [taper_check.py](taper_check.py) derives the six profile descriptions from the raw witnesses. It checks each of 16 contractions through four rational secant steps using the formulas of the [interpolation theorem](https://github.com/Hakkush-07/square-packing/blob/67b915fc4a47e7d2af7c763e2f30c10cb22c62d8/papers/tapered-interpolation.pdf). The analytical theorem remains a premise.

### The 24 deductions requiring additional evidence

The 11 new area tables give strict bounds. The ten new periodic tables give weak bounds for 13 counts. The table shows the total number of periods inserted per axis and the resulting margin. Compare [update-counts.csv](update-counts.csv) for the corresponding earlier bounds.

| $n$ | Relation for $s(n)$ | Base side | Periods | Borders | $B^2-n-11/2$ |
|---:|:---|---:|---:|---:|---:|
| 50 | $>7.45$ | 7.45 | 0 | 0 | 0.0025 |
| 442 | $>21.1544$ | 21.1544 | 0 | 0 | 0.00863936 |
| 488 | $\ge 22.219$ | 21.219 | 1 | 0 | 0.183961 |
| 531 | $\ge 23.1638$ | 21.1638 | 2 | 0 | 0.06163044 |
| 579 | $\ge 24.1775$ | 21.1775 | 3 | 0 | 0.05150625 |
| 581 | $\ge 24.219$ | 21.219 | 3 | 0 | 0.059961 |
| 627 | $>25.1497$ | 25.1497 | 0 | 0 | 0.00741009 |
| 677 | $>26.1248$ | 26.1248 | 0 | 0 | 0.00517504 |
| 679 | $\ge 26.1638$ | 21.1638 | 5 | 0 | 0.04443044 |
| 732 | $\ge 27.1572$ | 21.1572 | 6 | 0 | 0.01351184 |
| 733 | $\ge 27.1763$ | 21.1763 | 6 | 0 | 0.05128169 |
| 734 | $\ge 27.1976$ | 21.1976 | 6 | 0 | 0.20944576 |
| 787 | $>28.1515$ | 28.1515 | 0 | 0 | 0.00695225 |
| 844 | $>29.1463$ | 29.1463 | 0 | 0 | 0.00680369 |
| 845 | $\ge 29.1636$ | 21.1636 | 8 | 0 | 0.01556496 |
| 902 | $>30.1249$ | 30.1249 | 0 | 0 | 0.00960001 |
| 903 | $>30.1415$ | 30.1415 | 0 | 0 | 0.01002225 |
| 904 | $\ge 30.158$ | 21.158 | 9 | 0 | 0.004964 |
| 905 | $\ge 30.175$ | 21.175 | 9 | 0 | 0.030625 |
| 962 | $>31.1048$ | 31.1048 | 0 | 0 | 0.00858304 |
| 963 | $>31.1209$ | 31.1209 | 0 | 0 | 0.01041681 |
| 964 | $>31.1369$ | 31.1369 | 0 | 0 | 0.00654161 |
| 965 | $\ge 31.153$ | 21.153 | 10 | 0 | 0.009409 |
| 969 | $\ge 31.219$ | 21.219 | 10 | 0 | 0.125961 |

For example, at $n=964$ the nonperiodic area grid has total mass $240999999738942213683768217/250000000000000000000000<964$. All 336 starting regions pass. Its side $31.1369$ satisfies $31.1369^2-964=5.50654161$. At $n=965$ the periodic certificate starts at side $21.153$ and adds ten periods. The exact cost in [prices.csv](prices.csv) is below 965. Hence $s(965)\ge31.153$, which gives $31.153^2-965=5.509409$.

## Construction and credit

GPT-6.3 Astra (OpenAI) carried out the search, checks and draft under the direction of Joost de Winter. The area search transferred cell masses between boards, keeping track of position within each grid unit and distance from each wall. For 50 the search started from the side-8.42350067 grid for 65 in [the earlier distribution](https://github.com/JoostdeWinter/square-packing/tree/2b8a0ac8d28a4c70e0114b2bccb360b3d5e08ad4/lower_bounds_dec18). The periodic search changed knot positions, tied all repeated weights and charged them according to their multiplicities on the enlarged board. The search used trial placements. The proof checks the resulting integer tables over the continuous domain independently of the search.

This is a computer-assisted proof. It uses earlier results, some still under project review. No Lean formalization or project acceptance is claimed. Earlier methods and code retain their authors’ credit. The [README](README.md) lists pinned sources.
