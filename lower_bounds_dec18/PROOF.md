# Strict lower bounds from area densities

## 1. A certificate for a single board

Fix a square of side $L$. The question is whether $n$ unit squares can be placed inside it with arbitrary rotations and disjoint interiors. Let $f$ be a nonnegative integrable function on the plane. We verify

$$
\int_{\mathbb R^2} f < n
\qquad\text{and}\qquad
\int_Q f \ge 1
\quad\text{for every closed unit square }Q\text{ inside the board.}
$$

If a packing existed, summing its $n$ integrals would contradict the first inequality. Shared boundaries have area zero. Feasibility is closed, since an interior overlap persists under small changes, and a sequence of packings on bounded boards has a convergent subsequence of centers and angles. The minimum is attained, so the contradiction proves **$s(n)>L$**. The argument with line charges has a different endpoint convention and is given in [CHARGES.md](CHARGES.md).

The finite list of rectangles defines $f$. The computation proves only the elementary one-tile inequality above. It does not enumerate packings. No optimality claim about the density or the numerical search is needed.

### Storing the density

For a grid, line one of the witness is `n V N S D`. The next line gives $N+1$ integer knots $z_i$ from $0$ to $V$. Cell $i$ in either coordinate spans $[z_i/S,z_{i+1}/S]$, with $L=V/S$. Reflect both indices by replacing $i$ by $\min(i,N-1-i)$ and sort the resulting indices as $p\le q$. The cell density is the entry at zero-based position $p+q(q+1)/2$ on line three divided by $D$. The program checks reflection symmetry of the knots, nonnegativity and the exact integrated mass.

A compressed rectangle witness gives a reference frame of side $F$, possibly larger than $L$. Each seed of mass $m$ contributes a uniform rectangle of mass $m/8$ under each of the eight symmetries of that frame. Coincident images are added. The board of side $L$ is concentric with the frame. We pay for all the mass, including anything outside the board. For grids put $F=L$.

Reflect each center into the lower left quarter and transpose if necessary, as in the line proof. The frame, board and density have these symmetries. The center coordinates are at most $F/2$ and the tilt lies between zero and $\pi/4$. Omitting a nonnegative contribution is always safe. This permits the checker to drop rectangles far from that quarter.

## 2. One polygon for a whole interval of angles

Use $t=\tan(\theta/2)\in[0,\sqrt 2-1]$. The initial intervals have centers $a/b$ with $b=200$ and $a=0,\ldots,83$ and half-width $1/(2b)$. They meet at their endpoints and $167/400>\sqrt 2-1$. Trisection gives children $(3a-1,3b),(3a,3b),(3a+1,3b)$ in numerator-denominator notation. A child wholly outside the required range can be discarded by an integer comparison. `src/cover.cpp` generates these trees. The 84 integers in the `depths` string limit the search. Hitting a limit has no force as a proof.

For the central angle write $C=b^2-a^2,\ H=2ab,\ E=b^2+a^2$. Its orthonormal axes are $(C,H)/E$ and $(-H,C)/E$. If the angle error is $\delta$ and $|\sin\delta|\le\epsilon$, every rotated tile at the same center contains the polygon

$$
|u|+\epsilon|v|\le\tfrac12,\qquad |v|+\epsilon|u|\le\tfrac12
$$

in these central axes. This follows by expanding the two projections and bounding $|\cos\delta|$ by one.

A safe choice is $\epsilon=m/A$ with $A=10^7$, $m=\lceil A/b\rceil$, by the derivative of $2\arctan t$. The accelerated path uses the following sharper bound rounded up to the same lattice. Put $r=\lfloor Aa/b\rfloor/A$. At a true parameter $t$ in this interval,

$$
|\sin\delta|\le 2|\tan(\delta/2)|
=\frac{2|t-a/b|}{1+ta/b}
\le\frac{m/A}{1+r\max(0,r-m/(2A))}.
$$

Only a common polygon contained in every eligible tile is required. Its central orientation can lie just outside the feasible interval.

Each coordinate half-span is $(1+2t-t^2)/(2+2t^2)$, nondecreasing on the required range. Add the concentric shift $(F-L)/2$ to its lower-endpoint value to get a necessary lower bound on the center coordinates. The driver rounds that shift down first, the program rounds the resulting lower bounds down, and the upper bound $F/2$ is rounded up. Children may tighten these necessary bounds. Covering a larger box also suffices.

## 3. Translating a tile over a continuum of centers

Fix the common polygon $P$ and a rectangular cell $R$. For a center $p$ write $A(p)=R\cap(p+P)$. If $p=\sum_j\lambda_j p_j$ is a convex combination and all relevant intersections are nonempty, then

$$
\sum_j\lambda_j A(p_j)\ \subseteq\ A(p).
$$

Indeed both $R$ and $P$ are convex. By the planar Brunn–Minkowski inequality, the square root of the area of $A(p)$ is at least the weighted sum of the square roots at the vertices. The same is true of mass for a constant nonnegative density. A cell lacking a positive bound at a required vertex is omitted from that estimate.

**Two triangles.** Split a center rectangle across a diagonal. In either triangle let $v_R$ be the three downward-rounded square roots of the credited integer masses for cell $R$. Put $H_0=\sum_R v_R v_R^{\mathsf T}$. The credited mass at barycentric coordinates $\lambda$ is at least $\lambda^{\mathsf T} H_0\lambda$, plus any inherited whole cells. Since $H_0$ is positive semidefinite, for every vector $z$,

$$
\lambda^{\mathsf T}H_0\lambda
\ge 2\min_j(H_0z)_j-z^{\mathsf T}H_0 z.
$$

The checker tries vectors with denominator $2^{16}$ and tests the inequality using integers. Both triangles must pass. Different vectors can be used for each.

**Shared area calculations.** Many translated boxes have the same inward-rounded cell geometry but different densities. For one such geometry, let $v_j$ be the four downward-rounded square roots of intersection areas in units of $2^{-48}$, computed with unit density. Put $q=\lfloor(\sum_jv_j)/4\rfloor$ and $T_j=q(2v_j-q)$. By nonnegativity of $(\sum_j\lambda_jv_j-q)^2$, the convex combination of $T_j$ is bounded above by the true intersection area in the same units. This works for any convex coordinates of a point in the box, chosen once for all cells.

For a density $d/2^{32}$ rounded down, the program uses per-cell shift $h$, weight $w=\lfloor d/2^{26-h}\rfloor$ and coefficients $\lfloor T_j/2^h\rfloor$. Some are negative. For true area $A_0$ in the above units,

$$
\sum_j\lambda_j w\lfloor T_j/2^h\rfloor
\le (w/2^h)\sum_j\lambda_j T_j
\le (w/2^h) A_0
\le (d/2^{26}) A_0 .
$$

The last inequality uses $A_0\ge0$. The final quantity is mass in units of $2^{-54}$. The minimum of the four sums, plus inherited credit in these units, bounds the mass throughout the box.

Only the intersection calculations are shared. Each translation has its own membership mask, cell weights, inherited mass and pass test. The lower edge from the necessary center bound to one and the successive unit intervals up to the upper bound cover each eligible axis. A final interval may extend beyond the upper bound. A translation can be dropped only after its required range is empty or it has passed. Where grouping is unavailable, the individual traversal handles the box.

## 4. Exact lower estimates of the intersections

Use $G=2^{30}$ for lengths and $M=2^{48}$ for masses. `area.py` encloses each rectangle outward for a full-containment check and inward for partial intersections. For mass $m$ and area $B$, the integer density is $d=\lfloor 2^{32}m/B\rfloor$. An outward rectangle inside the common tile polygon everywhere in a box earns $\lfloor Mm\rfloor$ once and is removed from the branch. Its descendants may retain that credit because the actual poses form a subset. For an inward cell with a lower bound $A_2$ on twice the intersection area in lattice units, credit

$$
\left\lfloor \frac{A_2 d M}{2G^2\,2^{32}}\right\rfloor .
$$

**Single cut.** Supporting coefficients rounded nearest after multiplication by $G$ incur error at most $|x|+|y|$ in the support test at lattice displacement $(x,y)$. For coordinates bounded by $2G$ in absolute value the threshold $G^2/2-4G$ pays for this error. Once all but one support inequality hold, and the sign of its absolute term is fixed, a reflection reduces the remaining one to $Ax+By\le z$ on $[0,w]\times[0,h]$, with $A,B\ge0$. In the partial case with $AB>0$, twice the retained area is

$$
\frac{z^2-(z-Aw)_+^2-(z-Bh)_+^2}{AB}.
$$

This is the area of a triangle with the two excess pieces removed. Zero coefficients give one-dimensional cuts. The optimized four-vertex test uses extrema over the whole displacement rectangle to establish the same conditions and then translates the slack $z$ exactly.

**Multiple cuts.** The checker constructs an inward lattice octagon and checks its vertices against the true polygon inequalities and its directed edges for convexity. For a rectangle with horizontal range $[l,r]$ integrate $(x-l)_+-(x-r)_+$ along the polygon with respect to $y$ in the rectangle's vertical range. At almost every such height the upward right and downward left edges give exactly the horizontal overlap. Horizontal edges contribute zero. Clip each other edge to the required heights. With full rise $d_y>0$, horizontal change $d_x$, clipped heights $a,b$ and signed endpoint distances from the chosen vertical boundary scaled by $d_y$ equal to $z,w$, twice the positive-part integral is

* zero if both are nonpositive,
* $(z+w)(b-a)/d_y$ if both are nonnegative,
* $\max(z,w)^2/(d_y|d_x|)$ if they have opposite signs.

These are a zero area, a trapezoid and a triangle. Round positive contributions down and subtract ceilings for negative ones. Truncate the resulting lower bound at zero.

## 5. Range and termination

The verifier uses signed 64-bit and 128-bit integer arithmetic with the input restrictions in `area.py` and `src/batch.hpp`. The original full density has total mass below $325$, every retained rectangle has mass below four, and the density times its doubled outer area is checked below $2^{126}$. In the triangle clipping formula a crossing distance is at most $|d_x|d_y\le G^2$, so its square is at most $2^{120}$. The one-cut span is bounded by $4G(1+1/20)\sqrt2G+8G<2^{63}$. The exact-direction products use the 128-bit type. Gram entries are at most $325M$ by Cauchy–Schwarz. The dyadic support tests use 128-bit intermediates.

For grouped areas the whole-cell unit-density integer area $B_0\le M$ bounds the absolute values of the four signed coefficients before shifting. The shift makes $\lfloor B_0/2^h\rfloor<2^{27}$. The rounded weights must fit a signed 32-bit integer. A 128-bit precheck sums absolute bounds for all possible contributions in each translation before allowing 64-bit accumulation. The grouped path is optional. See `src/translations.hpp` for the guards and `src/spatial.hpp` for the individual tests.

Integer square roots are corrected by exact squaring. Floating point can suggest subdivisions, discard nonnegative mass, or suggest trial vectors. Successful lower estimates are certified by integer tests. Spatial children share the cut. A cached corner is reused only for the same cell and direction. Trisection covers the retained angular range. The driver requires a successful exit and all 84 ordered root records. A failed traversal may be discarded and its full root retried. Neither a time limit nor a recorded search log counts as a pass.

## 6. Implications between counts

Each entry in `direct.csv` has its own proof. The main table also allows a stronger implication. If $j=\lfloor\sqrt n\rfloor$, a board fitting $n$ has side at least $j$ by area. Adding a unit border on the top and right fits at least $2j+1$ further unit squares. Repeating $t$ times adds at least $(j+t)^2-j^2$. Deleting excess tiles shows that if $m\le n+(j+t)^2-j^2$, a lower bound for $s(m)$ at $B$ implies the same strict or weak lower bound for $s(n)$ at $B-t$. The case $t=0$ is ordinary deletion. The driver checks the count inequality, endpoint and sense of every claim using exact fractions.

