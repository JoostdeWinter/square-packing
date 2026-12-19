# Strict lower bounds from area densities and center separation

Let $s(n)$ be the minimum side of a square containing $n$ unit squares with disjoint interiors. Rotations are unrestricted and boundary contacts are allowed. Each row of `bounds.csv` or `prior.csv` is a separate computer-assisted proof that $s(n)>L$, subject to verifying the certificate as described here.

## 1. Paying for the few placements with insufficient mass

Write $B=[0,L]^2$. The certificate is a nonnegative integrable density $f$ supported on $B$, invariant under the eight symmetries of $B$. Let $A=\int_B f$. The ordinary one-tile test asks that $\int_Q f\ge1$ for every eligible unit square $Q$. For most of the domain the checker proves exactly this. Where it proves a smaller value we can still use the following argument.

Reflect the center into the lower left quarter using horizontal and vertical midlines. Transposition about the diagonal preserves that quarter and reverses the signed tilt modulo $\pi/2$. Thus the tile can always be assigned one of eight isometries of $B$ which puts its center $(x,y)$ in that quarter and its tilt in $[0,\pi/4]$. Resolve any ties by choosing one isometry. The density integral is unchanged.

Assign that normalized center to the half-open cell indexed by

$$
i=\lfloor 3x/2\rfloor,\qquad j=\lfloor 3y/2\rfloor.
$$

Two distinct tiles of a packing have center distance at least one, since each contains the open disk of radius $1/2$ at its center. The diameter of a cell is $2\sqrt{2}/3<1$. We can account for the two possible signs of the tilt together, as follows.

Set $M=2^{48}$. For each cell the verifier finds an integer $d_{ij}\ge0$ such that all eligible normalized tiles with center there satisfy

$$
\int_Q f\ \ge\ 1-\frac{d_{ij}}{M}.
$$

For counting only, stop the center reduction after the two possible midline reflections and before the optional transposition. There are four possible reflection maps, including the identity. For a fixed map, centers remain at least one unit apart, so a cell can contain at most one of them. At most four tiles therefore have reflected centers in cell $(i,j)$. Each gets sent to either $(i,j)$ or $(j,i)$ by the last step. Its loss is at most $D_{ij}/M$ where
$$
D_{ij}=\max(d_{ij},d_{ji}).
$$
The sum is over ordered pairs, including each diagonal cell once. This accounts for either tilt sign even on the diagonal. The inequality $4\sum D_{ij}\le 8\sum d_{ij}$ follows by replacing the maximum by the sum. This version can reduce the debit when both members of a transposed pair have losses.

If a packing existed then

$$
A\ \ge\ \sum_{a=1}^n\int_{Q_a} f
\ \ge\ n-\frac{4}{M}\sum_{i,j} D_{ij}.
$$

The first inequality uses nonnegativity and the fact that shared boundaries have area zero. The checked margin $n-A-4\sum D_{ij}/M$ is strictly positive in every row. This excludes the endpoint itself. The minimum packing side is attained by compactness of centers and orientations in a bounded board and closedness of the non-overlap and containment constraints. Hence $s(n)>L$.

### What the checker charges

The code follows the individual placement test in `src/spatial.hpp` and the simultaneous translation test in `src/translations.hpp`. A node is a rectangle of centers and an interval of angles. A certified lower bound $b$ is in integer mass units. A node with $b\ge M$ needs no charge. The simultaneous test handles only such successes. Unresolved regions pass to the individual test or are partitioned further.

In that individual test a node with $b<M$ may close by debiting $M-b$ to **every** cell that its closed center rectangle meets. Ranges of indices are computed by applying the floor function to both endpoints, inclusively. Lower bounds from either full diagonal partition of the rectangle remain valid even if they fall below the ordinary cutoff. The `bound(1)` calls retrieve such estimates. For a given angular root we keep the largest debit to each cell. The driver takes the maximum again for each cell over all 84 roots. The final calculation combines each ordered cell with its transpose and applies the four-map bound proved above. A cell absent from the log has zero debit.

Rule 0 demands the full one-tile test throughout. Rule 1 permits the local debits described above. Rule 2 uses the same reasoning with optional upward rounding, storing $\min(M,d+\lfloor d/25\rfloor+\lfloor M/10^6\rfloor)$ when a new debit $d$ exceeds the current entry. This saves subdivisions at nearby poses. The cap $M$ is valid since $b$ is nonnegative. Every successful node has either paid its full debit or has been covered by a previous debit at least that large. Extra debits from abandoned subdivisions can only decrease the final margin.

Rule 3 uses the same upward rounding as rule 2. On the angular roots with positive central angle it permits a debit after the last angle trisection once both center widths are at most $2^{-13}$ instead of $2^{-16}$. The region still has a rigorous lower bound, which determines the debit. The angular root centered at zero keeps the finer threshold. Earlier closure can increase a debit and damage the margin, so the exact final test is essential.

### Storing the density

For a grid, line one of the witness is `n V N S D`. The next line gives $N+1$ integer knots $z_i$ from $0$ to $V$. Cell $i$ in either coordinate spans $[z_i/S,z_{i+1}/S]$, with $L=V/S$. Reflect both indices by replacing $i$ by $\min(i,N-1-i)$ and sort the resulting indices as $p\le q$. The cell density is the entry at zero-based position $p+q(q+1)/2$ on line three divided by $D$. The program checks reflection symmetry of the knots, nonnegativity and the exact integrated mass.

The reference frame has $F=L$ and zero shift. Nonnegative contributions from cells beyond reach of this quarter can always be omitted from lower estimates. The full integral $A$ includes those cells.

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

The verifier uses signed 64-bit and 128-bit integer arithmetic with the input restrictions in `area.py` and `src/batch.hpp`. The original full density has total mass below $1024$, every retained rectangle has mass below four, and the density times its doubled outer area is checked below $2^{126}$. In the triangle clipping formula a crossing distance is at most $|d_x|d_y\le G^2$, so its square is at most $2^{120}$. The one-cut span is bounded by $4G(1+1/20)\sqrt2G+8G<2^{63}$. The exact-direction products use the 128-bit type. Gram entries are at most $400M$ for the retained cells by Cauchy–Schwarz and the separate $400M$ retained-mass check. The dyadic support tests use 128-bit intermediates.

For grouped areas the whole-cell unit-density integer area $B_0\le M$ bounds the absolute values of the four signed coefficients before shifting. The shift makes $\lfloor B_0/2^h\rfloor<2^{27}$. The rounded weights must fit a signed 32-bit integer. A 128-bit precheck sums absolute bounds for all possible contributions in each translation before allowing 64-bit accumulation. The grouped path is optional. See `src/translations.hpp` for the guards and `src/spatial.hpp` for the individual tests.

Integer square roots are corrected by exact squaring. Floating point can suggest subdivisions, discard nonnegative mass, or suggest trial vectors. Successful lower estimates are certified by integer tests. Spatial children share the cut. A cached corner is reused only for the same cell and direction. Trisection covers the retained angular range. The driver requires a successful exit and all 84 root records in disjoint ordered subsequences. A failed traversal may be discarded and its full root retried. Neither a time limit nor a recorded search log counts as a pass.


## 6. Reproduction

The inputs are the density files, sides and subdivision parameters. The text files in `logs` contain the receipts from the original proof runs. A root line gives the root number, nodes, leaves, minimum bound, angular splits and maximum depth. A `D` line gives root, cell indices, debit, four center coordinates in units of $1/G$ and the central direction numerator pair $H,C$. These last six integers locate an example box for diagnostics. A receipt ends with `END offset stride`. The driver validates every root index, recomputes the total integral and the maximum debits, and compares their sum with the available budget using exact fractions.

A full replay rebuilds the subdivision and derives its own debits directly from the arrays. Different valid partitions may yield different margins. The replay requires a positive recomputed margin even if the historical receipt was successful. The fast audit checks the recorded values and file integrity only. It cannot certify geometric coverage on its own.

Separate [line-measure proofs](lines/Proof.md) cover the supporting endpoints at 351 to 353, 391, 392, 432 and 433. These use a different argument for boundary contacts because segments may carry positive mass on a tile edge.
