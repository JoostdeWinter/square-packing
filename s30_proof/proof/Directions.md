# Choosing a separating axis and tracking tile widths

Use the notation of Profiles.md, with longitudinal coordinate $x$, transverse coordinate $y$, $D=10^6$, $U=6D$ and $v=y-U/2$. This note describes the changes in choice.h, axis.h and the search routine. The original signed slopes are measured relative to the axis with larger absolute component. The crossing and polygon arithmetic remain as in the earlier notes.

## 1. Choosing an axis

For a pair of strictly separated closed squares, choose one separating side normal supplied by either square. Classify that normal as horizontal if the magnitude of the horizontal component is at least that of the vertical component, or vertical under the reversed inequality. Ties are allowed either way.

Mode bit 1048576 permits a binary split on this choice. Each child records the axis to be used for this pair only. A packing that admits both choices can be kept in both children. Each descendant copies the recorded choices. In the list of possible directions in `bends::Solver::init`, the other axis is skipped for this pair. Consequently each forced direction used along a path still has a separating normal that can be used there.

On the split itself use a version of the pair exclusion R4 in each order of the pair. Keep the two endpoint normals of every orientation bin, with quarter turns, if a normal with the chosen dominant component can occur in that turned bin. The test in `axischoice::init` keeps a mesh ray when it or either adjacent ray has that dominant component. This is sufficient since the angular width of a bin is less than a quarter turn. The complementary open sectors between two consecutive diagonals, in which the other component strictly dominates, each have width a quarter turn. A bin with both endpoints in this complementary set is either contained in one such sector or has width at least a quarter turn. Thus a true separating normal still lies between two kept endpoint rays.

Use the same offsets as in R4 for the retained rays. The seam tests are performed explicitly. The source rays not on a target seam use $T$ plus the target support lower bound. Restricting the list this way is valid because the proof of R4 requires just the two endpoints of the bin of an actual separating normal. A complete failure of all retained inequalities for a centre excludes that centre under the child's assumption. This deduction never uses a floating-point score. The chosen axis is enforced in this split and the propagation of slope bounds. Other routines are allowed to ignore the assumption, which only discards deductions.

The search chooses a pair by its two estimated separating slacks. It tries at most eight such splits on a path, using ordinary coordinate bisection when it makes no selection. A split counts once in the binary split column. A direct empty result at the split counts as an immediate terminal. The search must close both children, including any parts where two choices are possible.

## 2. A lower bound on the width for a fixed angular bin

For clarity take the horizontal reading. Let $c=\cos\theta$, $s=\sin\theta$ for the original angle in $[0,\pi/2]$. The width in direction $(1,p)$ is
$$
 H(\theta,p)=|c+ps|+|s-pc|.
$$
The vertical reading replaces $p$ by $-p$. In place of the local bound in section 3 of Profiles.md use the following construction of a continuous piecewise linear lower function $H_k$ of $p$ for each tile bin $k$. The knots in thousandths are zero and both signs of
$$
 7,15,34,65,115,185,280,406,566,775,1000.
$$
The other slope inequalities from Profiles.md apply to these knots with the same proofs.

Initially the value at a knot is the smaller width at the two angular endpoints. Consider any segment between knots and the full angular bin. If each of $c+ps$ and $s-pc$ has a constant weak sign on the four corners, that sign holds on the whole rectangle. The expressions are linear in $p$ and each intermediate frame is a positive combination of the endpoint frames. With the signs fixed the width is affine in $p$ and concave in the angle, as its angular second derivative is its negative. Linear interpolation of the initial lower values therefore gives a lower bound everywhere on this segment.

If either sign may change, use the inscribed disk. With $z$ the knot of smaller magnitude on the segment,
$$
 H(\theta,p)\ge\sqrt{1+p^2}\ge\frac{1+zp}{\sqrt{1+z^2}} .
$$
Decrease both knot values if necessary to lie below this affine bound. Repeating on all segments never invalidates an earlier lower bound. The code stores values multiplied by $1000D$. For $z$ and $p$ now represented by their integer numerators $a,b$ over 1000, the denominator used for division of $1000D(10^6+ab)$ is the least integer at least $10^6\sqrt{1+z^2}$, computed by integer bisection. All numerators are nonnegative. At angular endpoints the code divides the scaled support by the exact frame denominator and takes the floor.

## 3. Carrying these bounds along a path

Let $A_j$ be the lower function from the preceding tile, or use the wall at $p=0$. Let $[l,r]$ be the transverse interval of the present tile in bin $k$. For its outgoing support $A_i$ in the notation of Profiles.md, strict separation implies
$$
 A_i(q)>A_j(p)+D H_k(p)+D H_k(q)+2(q-p)(y_i-U/2).
$$
A weak lower bound suffices at the wall. Minimize the right side over allowed $p$ and $y_i\in[l,r]$. The minimum for fixed $p$ is at one of $l,r$. At either endpoint the minimum over $p$ is at a permitted knot, since the incoming function and the width lower bound are affine on each segment. For a fixed $q$-segment every such choice gives an affine lower expression in $q$. Taking the minimum over these choices and all live bins gives a concave function on that segment. Hence the interpolated knot minima are valid. This is the array called `side` in `ray`.

The other two arrays are the local lower bound and the inherited path bound from Profiles.md. The latter uses the common transverse bounds $Y,Z$ for the tile. The minimization of this inherited bound can be performed once per tile, outside the loop on angular bins. Dropping additional information specific to a bin can only lower this bound. The three arrays combine by the same rule as in section 3 of Profiles.md. Starting with the maximum value at zero, proceed separately in each direction. At each next knot only arrays whose preceding value was at least the preceding chosen value are eligible. At least one qualifies. Choose the largest eligible value. On that segment both chosen endpoints are bounded above by one valid affine lower function.

The one-sided cuts in `axial` now use the new width table. On a two-sided path, add the two strict inequalities for the centre of tile $i$, minimizing the incoming and outgoing contributions independently. With $A_a,A_b$ from the opposite readings define
$$
 F(y)=\min_p\{A_a(p)+D H_k(p)-p(2y-U)\}
      +\min_q\{A_b(q)+D H_k(q)+q(2y-U)\}-2U.
$$
A valid centre has $F(y)<0$. Each minimum is attained at a knot for the same reason as above. Their sum is concave in $y$, so the secant on $[l,r]$ is a lower bound. If both endpoints are nonnegative, discard the bin. If they have opposite signs, discard only the end on which the secant is nonnegative, rounding the crossing outward to whole ticks. Keep the subsequent two-sided test of Profiles.md on the resulting interval.

## 4. Integer sizes

For the additional endpoint table each mesh normal component has magnitude at most $2\cdot256^2$. The support numerator is bounded by $4\cdot10^3 D\cdot 2\cdot256^2<6\cdot10^{14}$. The tangent numerator is at most $2\cdot10^{15}$. Each entry passed along a path changes by less than $2\cdot10^{10}$ per tile, including the transverse term, and a directed path uses at most 33 tiles. Local bounds have magnitude below $2\cdot10^{10}$. No finite sum of two paths reaches $2\cdot10^{12}$. For a secant crossing where endpoint signs differ, each endpoint magnitude is at most $4000(r-l)$ in the stored scale by the Lipschitz bound on the two minima. The product with $r-l$ is then at most $4000 U^2$, below $1.5\cdot10^{17}$. All these products fit signed 64-bit integers. The polygon routines retain their existing wide products for crossing and redundancy comparisons.
