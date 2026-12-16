# Lower bounds by shortening through two integer grid lines

This is an extension of the integer proof in [README.md](README.md) and [proof.md](proof.md). The reference array, periodic reduction, tangent bounds and covering argument there are prerequisites. Run both commands to check the base theorem and these shifts.

```sh
python3 verify.py
python3 fractional.py
```

The second command checks [fractional.csv](fractional.csv), compiles [fractional.cpp](fractional.cpp) and replays the extra geometry for a whole continuum of side lengths. The optional `--quick` flag checks arithmetic alone. The flag `--sanitize` enables the undefined-behavior sanitizer. The calculations use only the standard Python library and a C++17 compiler with signed 128-bit integers.

For every row of the table, the conclusion is the strict inequality \(s(n)>\mathrm{lower}\). The table includes every eligible count with at least seven missing squares and \(16\le k\le31\) for which the margin test below succeeds. A row is a bound irrespective of comparisons with other published lower bounds. The table makes no claim to a new record on each row.

## The modified measure

Use physical mass units in this note, dividing the integer weights in the other two notes by \(G=10^9\). Put \(T=0.99997\). Begin with the side-\(k\) measure for six missing squares, whose total mass in these units is \(M(k)\). For any real \(0.016\le\delta\le0.18\), the new board has side \(k-\delta\). Use the same one-dimensional change on each axis. Set

\[
 m=\lfloor k/2\rfloor,\qquad c=m-\delta/2.
\]

Delete the open interval \((m-\delta/2,m+\delta/2)\) and translate everything on its right by \(-\delta\). Both endpoints go to the join \(c\). Also keep the original grid line at \(m\), moving it to \(c\). In two dimensions, restrict each coordinate to the retained set, including \(m\), and push the old measure forward. No other parallel grid line lies in the deleted interval since \(\delta/2<0.1\). The central area patch becomes \([5.8,k-\delta-5.8]^2\). Corner densities and point masses have their original positions relative to their corners.

Add four line segments to the join at each of the four walls. At the bottom wall all four lie on \(x=c\). For each pair \((j,a)\) below, distribute total mass \(a\delta/1000\) uniformly on \([j/10,(j+1)/10]\) in the inward direction. At the top, measure the same distances from the top wall. At the other two walls transpose this prescription to \(y=c\).

| \(j\) | \(a\) |
|---:|---:|
| 11 | 2 |
| 20 | 58 |
| 49 | 32 |
| 57 | 95 |

These four charges were selected numerically by a linear program on low-weight trial positions. The optimization is independent of the verification.

## Local wall model

If neither coordinate projection crosses a join, translate each coordinate back to its corresponding side of the old board. The tile contains at least its old charge. This includes tangencies since the cut endpoints carry no normal grid lines and the copied parts of the old measure survive. It suffices to handle a tile crossing one join. Choose that join as the vertical one by exchanging axes if necessary. Its entire horizontal projection lies within \(\sqrt{2}<1.42\) of \(c\). The join is at least 7.91 from either wall, so this projection is more than 6 from both walls.

If the center is more than 6.6 from the other two walls, the whole tile lies inside the central area patch. Otherwise use distance \(y\) inward from the closer wall, so the center has \(0.5\le y\le6.6\). The entire tile lies below 7.31 in that coordinate. It avoids the horizontal join. Ignoring corner supplements and point charges gives a lower bound. In the remaining wall profile, use coordinate \(x\) parallel to the wall with the join at \(x=2\). The original integer pattern is periodic here. The shifted line positions are

\[
 X_i=i/10-\operatorname{sgn}(i-20)\delta/2,\qquad 0\le i\le40 .
\]

The new interval \([X_i,X_{i+1}]\) on line \(y=p/10\), \(0\le p\le58\), has linear density \(10A[p,70+(i\bmod10)]/G\). At \(x=X_i\), the vertical interval indexed by \(0\le j<58\) has linear density \(10A[70+(i\bmod10),j]/G\). These formulas follow from the residue maps at an integer join and remain valid on the shortened intervals. Only their intersections with the possible tile projections matter. The central transverse line also receives the four additions. The patch in this model is the half-plane \(y\ge5.8\). The profile is symmetric under reflection in \(x=2\), including the intervals, so it suffices to consider positive tilts \(0<\theta\le\pi/4\).

There is a useful extra shortcut. A copy of the left profile agrees with the unmodified horizontal line densities up to distance

\[
 e(\delta)=\min(\delta/2,0.1-\delta/2)
\]

beyond the join. In that strip both original and shifted horizontal weights are from one of the two consecutive intervals touching the old integer, which have identical densities by reflection. The original normal line at the integer can occur only at the far endpoint or beyond. At the far endpoint a positive-tilt tile tangent there intersects the line at a point of zero linear measure. All other old normal lines are preserved or outside the tile. The same holds for a copy from the right. Thus a tile reaching across by at most \(e(\delta)\) on one side inherits the old periodic wall bound \(T\) on its base alone. In particular for the local center range \(1.2\le x\le2.8\), the entire projection after translation lies more than 6 from either old wall, and the original center lies more than 6.75 from either wall. This invokes the wall part of the integer proof independently of any old corner supplements.

## Interpolation over all shifts

The additional checker treats the two intervals \([0.016,0.10]\) and \([0.10,0.18]\). It uses the original three pose interpolation coordinates and a fourth coordinate for \(\delta\), giving sixteen product weights. At each shift endpoint the position rails are affine in \(t=\tan\theta\), as in the integer proof. Between the two shifts, interpolate the rails linearly at the given tilt. The horizontal rail endpoints therefore vary affinely with shift at each fixed tilt. The vertical rails are independent of shift.

For fixed tilt and fixed center interpolation parameters, the signed chord length clipped to a segment is concave in the shift. All line heights, endpoint coordinates and center coordinates are affine in that variable. Taking a minimum of affine upper cuts minus a maximum of affine lower cuts gives the concavity. Apply the eight-number bounds in [proof.md](proof.md) separately at the two shift endpoints. The shift interpolation then supplies sixteen numbers, with the same subset of signed terms used at every vertex. The patch term is independent of shift, so its original eight numbers are duplicated.

For each of the four additions the density also depends on the shift. Let \(d_0,d_1\) be the endpoint shifts and \(w_0,w_1\) one matched pair of signed width estimates. For \(0\le u\le1\), multiplying the two interpolants gives

\[
 ((1-u)d_0+u d_1)((1-u)w_0+u w_1)
 =(1-u)d_0w_0+u d_1w_1-u(1-u)(d_1-d_0)(w_1-w_0).
\]

Thus subtract \((d_1-d_0)\max(0,w_1-w_0)/4\) from both products. This applies separately to each matched pair because the other three interpolation parameters have nonnegative weights. Multiply by \(a/100\) to get the mass estimate. In the code both widths and shifts are scaled by \(G\). Products round down, and the nonnegative penalty rounds up. Signed widths are allowed since the true component mass is nonnegative.

The center range parallel to the wall is partitioned at \(1.2,2.8\) and the interior endpoints \(X_i\pm0.5\). Coordinate order is tested at both shifts, which suffices by affinity. The other center range is divided into tenths from 0.5 to 6.6. The tilt cuts are \(0,1/128,1/16,1/8,1/4,1/2,1\). Use the moving rails from [proof.md](proof.md) in both coordinates on the first tilt interval and in the inward coordinate on the second. If an interval collapses at one shift endpoint, all three subintervals there collapse to that point. All other subdivided intervals are checked to have width at least \(1/128\), or width \(0.1\) in the inward coordinate. The shortcut using \(e\) holds throughout a box if it holds on the same side at the two shift endpoints with outward position and half-span bounds. This follows by affinity of the positions and concavity of \(e\).

Splitting a box in shift uses an interior even integer in units of \(1/G\), so all \(X_i\) remain integral in those units. To keep the cut inclusive, interpolate the lower rail's base and slope separately with downward rounding and the upper rail's with upward rounding. The resulting intervals contain the exact cut since \(t\ge0\). Affinity in shift gives containment throughout both children. All other splits share a common boundary as in the integer proof. At zero tilt, any contained axis-aligned tile is a limit of contained positive-tilt tiles, moving the center slightly inward when necessary. For a finite measure of closed tiles, the limiting tile has at least the limsup of the approximating masses. Indeed every closed neighborhood of the limiting tile eventually contains all approximants, and these neighborhood masses decrease to the limiting mass. This covers boundary-aligned and wall-touching positions.

The integer bounds in [proof.md](proof.md) suffice for the common routines. The extra shift interpolation of rails uses 128-bit products of inputs bounded by \(8G\) and \(G\). Outward rounding can enlarge a rail by at most two position units per shift split, at depth at most 55. For the added terms the signed widths have magnitude below \(64GD\) with \(D=2^{24}\), and \(a\le95\). Products before division are bounded by \(128G^2D\cdot95\), below \(2^{100}\). There are fewer than 5,000 factored line terms and fewer than 32 patch strips. Accumulation stays inside signed 128-bit range.

## Mass and the table

Write \(B=10\sum_{p=0}^{58} A[p,70]/G=1.58834958\). Each cut loses horizontal or vertical line mass \(B\delta\) at each of its two walls. The two cuts do not overlap on any positive line mass, since the affected central strip intersection has no original line mass. Each wall gains \(0.187\delta\) from the four extra segments. The central area decreases from \((k-11.6)^2\) to \((k-11.6-\delta)^2\). The total mass becomes

\[
 M(k,\delta)=M(k)-\big(2(k-11.6)+4(B-0.187)\big)\delta+\delta^2.
\]

For each row, \(d=\texttt{shift_1e9}\), \(\delta=d/G\), and \(\mathrm{lower}=k-\delta\). The column \(\texttt{margin_1e18}\) is \(G^2(nT-M(k,\delta))\), strictly positive. By the dilation and separation argument in [proof.md](proof.md), \(s(n)\ge k-\delta\). Since every reported \(\delta>0.016\) and the mass is continuous, some slightly smaller shift still has positive margin. Hence even equality at the displayed endpoint is excluded.

The line data and measure-cover principle are from Poojan Vachharajani as described in [README.md](README.md). The fractional join, corrective line charges and four-parameter interpolation were developed for these additional bounds.
