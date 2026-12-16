# Six missing squares at integer sides 12 through 31

The result is \(s(k^2-6)=k\) for **each integer \(12\le k\le31\)**, allowing independently rotated unit squares and boundary contact. The case \(k=14\) is already known from Poojan Vachharajani's [issue 1261](https://github.com/jlevy/squares/issues/1261). The other 19 counts in this interval are 138, 163, 219, 250, 283, 318, 355, 394, 435, 478, 523, 570, 619, 670, 723, 778, 835, 894 and 955. The claim is computer-assisted and is not a Lean formalization.

## Reproduction

Run in this directory with Python 3.10+ and a C++17 compiler providing signed 128-bit integers. No network, Lean, external solver or third-party Python package is required.

```sh
python3 verify.py
```

The optional `--sanitize` flag compiles the geometry checker with the undefined-behavior sanitizer. The `--quick` flag skips all positive angles and is only an arithmetic and axis-parallel audit. The complete positive-angle calculation has 32,135 roots shared across the 20 counts. Each integer in the arithmetic table is in units of \(10^{-9}\), except the first two columns for \(k\) and \(n\). The final column is the minimum axis-parallel lower charge from the lines and central patch alone. The receipt is for comparison. A complete replay rebuilds every input board, compiles the checker and reruns the geometry.

## The measure for sides 13 through 31

Use mass units of \(10^{-9}\) throughout this section. The measure comprises the following contributions, with all multiplicities retained.

1. Horizontal segments on grid lines in steps of a tenth, and their vertical transposes. The reference array \(A[p,j]\) is the integrated mass on \([j/10,(j+1)/10]\times\{p/10\}\) at side 14. It comes from the 4,549 codes in `FundedData.lean`. Decode successive least-significant base-141 digits as line, start and length, retaining the remaining integer as mass per elementary interval. Complete each segment by reflection in both midlines, counting identical images of each seed only once. Add the contributions of different seeds. This gives horizontal mass 92,046,836,362. Array entries are nonnegative.
2. Uniform area density 1,000,000,000 on \([5.8,k-5.8]^2\).
3. Uniform area density 495,000 on the side-7.5 square in each corner. Where these squares overlap, their densities add.
4. Mass 100,000 at each of the eight images of \((1.4,2.8)\) under the board symmetries.

To obtain the side-\(k\) horizontal array, put \(m=10k\). Map a row \(p\) and a column \(j\) separately to the reference indices

\[
 r(p)=\begin{cases}p&p\le60,\\p-m+140&p\ge m-60,\\70+(p\bmod10)&\text{otherwise},\end{cases}
 \quad
 c(j)=\begin{cases}j&j<60,\\j-m+140&j\ge m-60,\\70+(j\bmod10)&\text{otherwise}.\end{cases}
\]

The new weight is \(A[r(p),c(j)]\). The line at the end of a corner retains the corner's contribution. In particular rows and columns use different endpoint conventions. The result is checked to be symmetric in both midlines for every \(k\). Its total charge, including vertical segments, the patch, all four corner supplements and the point orbit, is

\[
 M(k)=184093672724 + 23200002328(k-14)
 +10^7(10k-116)^2+111375000+800000.
\]

The Python driver sums the actual arrays and checks the formula as well as \((k^2-6)\cdot999970000-M(k)>0\). The smallest margin is **5,462,700** at \(k=31\). It remains to show that each tile captures at least 999,970,000.

## Local reduction for sides 13 through 31

The geometry in [proof.md](proof.md) treats the lines and central patch as the **base**. Axes are checked directly at every board size. By symmetry, work in the lower-left quarter with the tilt in \([0,45^\circ]\). Every axial half-span is at most \(1/\sqrt{2}<0.75\).

For side 15, the checker proves the following base lower charges.

* On the center box \([0.5,7]^2\), the charge is at least 999,475,000 except for the two tenth-cells starting at \((1.5,3.0)\) and \((1.2,2.5)\). In those cells it proves 999,375,000. The distance from every center in either cell to \((1.4,2.8)\) is at most \(\sqrt{0.13}<1/2\), so the point contributes 100,000 at every tilt.
* For centers in \([0.5,7.5]^2\) with at least one coordinate in \([7,7.5]\), the base charge is at least 999,970,000.

For side 13 the checker also proves 999,475,000 for the base when at least one center coordinate is in \([6.2,6.5]\). The other coordinate lies in \([0.5,6.5]\). For both coordinates below 6.2 the entire tile lies below 6.95 in both coordinates, where the base agrees with the side-15 base. The side-13 corner square covers every such tile in the lower-left quarter, including the separately checked strip. The point applies to the two exceptional cells in the shared region. Thus the full threshold follows on side 13.

For \(14\le k\le31\), first consider centers with both coordinates at most 6.75. The entire tile lies in the lower-left side-7.5 square. The base here agrees with side 15 since \(k-6\ge8\) and \(k-5.8\ge8.2\). The corner supplement and point therefore give the full threshold.

For each coordinate \(u>6.75\) of a remaining center, its entire tile projection lies strictly inside \((6,k-6)\) because \(u\le k/2\) and \(k\ge14\). Inside this interval the base is periodic of period one in that coordinate, and it has reflection symmetry about integers. These properties follow from the residue maps and the reflection checks, including symmetry of line intervals, whose reflected start index is one less than the negated index. The patch membership in this coordinate is constant there. Send \(u\) by an integer translation and, if necessary, a reflection to \([7,7.5]\) on side 15, keeping the other coordinate unchanged if it is at most 6.75. This maps the full projection strictly into \((6,9)\), where the corresponding periodic pattern coincides, including all lines. If both coordinates move, the two operations commute. If needed, transpose to restore a nonnegative angle. The base charge is preserved. The second side-15 check gives the threshold without counting any supplement.

## A separate seam at side 12

The two corner patterns meet at the middle of side 12. The line weights in the seam were adjusted by solving a linear program with constraints contributed by low-mass sampled poses. Only the resulting integers are needed below. The sampling and solver play no role in the proof.

Build the lower-left horizontal array on \(0\le p\le60,\ 0\le j<60\). Use \(A[p,j]\) if \(\max(p,j)<56\), and the row \(p,j,w\) from [seam12.txt](seam12.txt) otherwise. The 524 rows of that file give individual nonnegative weights. Complete the array by both reflections, with the line at index 60 counted once. Add the vertical transpose and density 1,000,000,000 on \([5.8,6.2]^2\). Include the eight points in the orbit of \((1.4,2.8)\) with mass 100,000 each. Also include the eight points in the orbit of \((5.55,0.55)\) with mass 340,000 each. There is no corner area supplement in this case.

The side-12 threshold is **999,475,000**. For lower-left-quarter centers with both coordinates below 4.8, the tile lies strictly below 5.6 on both axes because \(4.8+1/\sqrt{2}<5.6\). The side-15 base and the side-12 base agree there. The first point orbit covers the same two cells as in the side-15 proof. For the other centers the checker runs directly on side 12 and proves the threshold for the base except on the cell \([5.5,5.6]\times[0.5,0.6]\). Here the certified base threshold is 999,135,000 and the second point orbit supplies 340,000. Its indicated point is within \(\sqrt{2}/20<1/2\) of all centers in this cell. The full axis-parallel computation also passes on side 12.

| Contribution | Mass units |
|---|---:|
| Lines, both directions | 137,763,313,388 |
| Central patch | 160,000,000 |
| First point orbit | 800,000 |
| Second point orbit | 2,720,000 |
| Total | 137,926,833,388 |
| 138 times the threshold | 137,927,550,000 |
| Strict margin | **716,612** |

The scaling argument in [proof.md](proof.md) now excludes every smaller side for these 20 counts.

## Sources and scope

* Poojan Vachharajani, [square-packing-proofs, version 1.0.0](https://github.com/pj-mathematician/square-packing-proofs/tree/3a9d064145b0b6581220d46845547bed0fd43ee0/s190), [Zenodo](https://doi.org/10.5281/zenodo.25241146), [issue 1261](https://github.com/jlevy/squares/issues/1261). The original `s190/lean/SqPack/SqPack/Draft/FundedData.lean` is supplied unchanged under Apache 2.0. See `Apache-2.0.txt`. Its SHA-256 is `3b253964687e9abe2e8d7640263b278ee6fbf7f2d25acdbc24bbd7803b346470`. Vachharajani published the source line weights, proved the side-14 case and identified periodic stretching as a route to larger sides. The previous base patch had density 999,600,000. The previous charge threshold 999,219,331 cannot by itself justify this extension.
* Joshua Levy and the Squares Project, [December 15 review of issue 1261](https://github.com/jlevy/squares/blob/main/docs/project/reviews/review-2026-12-15-vachharajani-1261-s190-lean.md). Its signed chord and moving-rail calculations informed this work. Our verifier uses a new implementation with the tangent of the full angle, interpolation in all three pose parameters and secant penalties.
* New calculations prepared with OpenAI ChatGPT and Codex. The measure changes here include a two-threshold local reduction, the increased patch density, a corner supplement and one orbit of point charges, plus a separate test for the short side-13 seam. The numerical source weights are Vachharajani's. At side 12, the seam weights and second point orbit are new. The claim is limited to the displayed finite range.

## Optional fractional bounds

The same wall profile also supports smaller noninteger sides. [fractional.md](fractional.md) gives the shift proof, its additional replay and the table of 76 strict endpoints in [fractional.csv](fractional.csv). [stronger.md](stronger.md) describes the revised corner weights and the table of 80 strict endpoints in [stronger.csv](stronger.csv). The stronger table supersedes every shared entry in the first table. These tables report mathematical bounds independently of any comparison to public records.
