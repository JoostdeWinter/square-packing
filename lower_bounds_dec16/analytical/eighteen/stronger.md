# Stronger shifted bounds by changing only the corners

The 80 entries in [stronger.csv](stronger.csv) use the shifted-wall calculation of [fractional.md](fractional.md) and a different corner pattern. For each row the conclusion is \(s(n)>\mathrm{lower}\). A comparison against external results is a separate step. For a full replay, run the three commands in order.

```sh
python3 verify.py
python3 fractional.py
python3 stronger.py
```

All three programs take `--sanitize` to enable the undefined-behavior sanitizer. Only the arithmetic and axis checks run with `--quick`, an incomplete mode. If the third calculation is omitted, the smaller improvements in [fractional.csv](fractional.csv) still follow from the first two.

## Measure

Retain the integer construction of [README.md](README.md) at \(16\le k\le31\), with the following changes before shortening.

* Replace the reference weights \(A[p,j]\) for \(0\le p,j<60\) with the 60 by 60 table in [corner.txt](corner.txt), whose first row corresponds to \(p=0\). Also replace their images by reflection in each midline. Use the same transposition as before to form vertical segments.
* Omit the corner-area supplements and all the point masses. Keep the central area density of one. As before, \(T=0.99997\).

The new weights came from a quadratic optimization on the side-15 board with a fixed line mass, iteratively adding constraints for poses with small captured mass. A final upward rounding and increases of 100,000 units at \((p,j)=(43,43)\) and 700,000 units at \((35,55)\) gave the table. All these weights are in units of \(10^{-9}\). Optimization and sampling are unnecessary for verification.

## Additional local check

[stronger.py](stronger.py) builds the new side-15 board and checks the axis-parallel poses. [stronger.cpp](stronger.cpp) covers all positive tilts with both center coordinates in \([0.5,6.8]\), by the rules of [proof.md](proof.md). This requires 19,845 roots.

An additional area bound accelerates the computation near a corner of the central patch. If the two upper patch edges are out of range, let \(E_x,E_y\) be the portions of the tile with \(x\ge5.8\) or \(y\ge5.8\), respectively. Then

\[
 |E_x\cap E_y|=|E_x|+|E_y|-|E_x\cup E_y|\ge |E_x|+|E_y|-1 .
\]

The checker adds the two one-edge marginal bounds to the same line contributions and tests against \(T+1\). If this test is insufficient, it uses the usual patch bound. The two tests are alternatives and no patch bound is counted twice.

On every integer board under consideration, centers with both coordinates at most 6.8 in the lower-left quarter have the identical local pattern to side 15. If either coordinate exceeds 6.8, the corresponding tile projection is more than 6 from both of the perpendicular walls. The corner weight changes are then invisible to the tile. The unchanged periodic wall check in [README.md](README.md) applies, giving \(T\) without supplements. This proves the unshortened covering property. The same wall profile occurs at both joins after shortening, so all the shifted-tile estimates in [fractional.md](fractional.md) continue to hold. The proof for noncrossing tiles uses translation to this modified integer board.

## Arithmetic

The new line mass in both directions is

\[
 207.206409204+23.200002328(k-15).
\]

Including the central patch, the total mass decreases by exactly \(0.199440848\) from the original integer measure. No changed line segment intersects a trimmed strip. Consequently the same decrease holds for every allowed shift, and the shifted mass is

\[
 M(k,\delta)-0.199440848,
\]

using the notation of [fractional.md](fractional.md). The columns in the two CSV files have the same definitions, with this modified mass used in the margin for [stronger.csv](stronger.csv). All shifts are strictly above 0.016, so the positive margins again exclude equality at the displayed endpoints.

The numerical seed and unchanged wall data are credited to Poojan Vachharajani in [README.md](README.md). The new corner weights, optimization, geometric checks and shifted bounds were prepared with OpenAI ChatGPT and Codex.
