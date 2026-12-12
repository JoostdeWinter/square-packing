# From the continuum to 62 branches

## 1. Strict separation

Assume a packing with side $S<5$. Dilate the board and tiles by $5/S$, then shrink each tile about its new center to unit side. Each closed unit tile lies strictly inside its enlarged copy, so there is positive clearance between tiles and from the walls. The rest of the argument uses only this strictness. No numerical lower bound on clearance is imposed. Throughout, the half-side is $1/2$ and the board side is five.

## 2. Point covers and orientations

For the primary red marks take rows at ordinates $0.9,1.7,2.5,3.3,4.1$. At the first, third and fifth use abscissae $1,2,3,4$. At the other two use $0.5,1.5,2.5,3.5,4.5$. Sort lexicographically. The blue marks are their images under $(x,y)\mapsto(5-y,x)$ in the same index order. These are the Bentz marks and their quarter-turn. A point cover here means that every permitted closed unit square contains at least one mark from that set.

The necessary covers are verified as follows. In tile axes let $t=\tan(\theta/2)$. The cosine and sine are $(1-t^2)/(1+t^2)$ and $2t/(1+t^2)$. Reflection and square symmetry reduce the checks to both signs of tilts up to $\pi/4$. The upper endpoint $5/12$ for $t$ exceeds $\sqrt2-1$.

* Near zero, each mark covers an axis-parallel unit box of centers in the moving frame. The order of their projected edges is certified on $[0,a]$ by clearing positive denominators. For a polynomial $p$ of degree at most $m$, nonnegative coefficients of $(1+w)^m p(aw/(1+w))$ certify nonnegativity on the interval, including its endpoint by continuity. The check subdivides by these ordered edges. Every open cell outside the boxes is separated from the interior of the feasible center board by an axis of one of the two rectangles. This is sufficient for the closed cover. An uncovered point would have an open neighborhood outside the finite union of closed boxes, including points in the interior of the feasible board. The algorithm decreases $a$ if the certificate fails.
* Away from zero, a parameter interval $[l,h]$ uses axes at the parameter midpoint. The angular discrepancy is at most $h-l$ because $|(2\arctan t)'|\le2$. Thus a concentric square in the midpoint frame with half-side $1/(2(1+h-l))$ lies within every unit square of the interval. The minimum board margin $(\cos\theta+\sin\theta)/2$ occurs at an endpoint. Split the resulting outer center board into vertical strips at its vertices and at covering-box edges. Every strip's outer vertical range is checked against the union of box ranges valid across that entire strip. All rounding enlarges the tested board or shrinks a covering box. Bisect if necessary.

The cover check includes 141 uses across 41 symmetry classes. These include the base set, 68 individual displacements of one point, and auxiliary sets in groups of 2, 6, 14 and 50. The 50-set group is an extra control. The calculation uses the smaller groups. The first two screens omit the translated covers. Later steps use them with the additional wall points justified below. The depth program repeats a fixed-frame strip test with narrower boxes. A width below one is used only when coverage at that width was demonstrated on every relevant subinterval. Width one always falls back on the separate proof above.

## 3. Complete enumeration of identities

Assign to each tile the closest mark of each color in its own rotated infinity norm. A cover ensures that each assigned mark is inside its tile. Different tiles cannot share an assigned mark because the closed cores have positive clearance. Thus 20 marks of each color are selected. Each pair of 20-element masks has a bijection from red to blue. Ties can be resolved arbitrarily and transported by symmetries.

There are $\binom{22}{2}^2=53\,361$ ordered mask pairs. The eight isometries of the board permute the two sets, possibly exchanging colors. The orbit program constructs this action from the 44 coordinates, checks closure, removes whole orbits, and selects the lexicographically first pair of masks in each. Orbit counts by size are 3 of size 1, 11 of size 2, 212 of size 4 and 6,561 of size 8. This yields 6,787 representatives. A symmetry is applied to a whole assignment. No symmetry of the physical packing is assumed.

For a proposed label $p$ and center $x$, choose one of the four signed tile normals $n$ maximizing $n\cdot(p-x)$. For every signed tile normal $m$ require
$$
(n-m)\cdot x\le(n-m)\cdot p.
$$
For each competing mark $q$, at least one signed tile normal $m$ satisfies
$$
(m-n)\cdot x\le m\cdot q-n\cdot p.
$$
For fixed $x$, each inequality is homogeneous linear in sine and cosine after moving all terms to one side. Each direction in the interval is a positive combination of its endpoints, allowing a zero coefficient at an endpoint. An inequality true at that direction is therefore true at one of the endpoints. The program clips using the union over endpoints and choices, then takes an outer convex hull. Omitting a comparison that already has an admissible endpoint only enlarges the set. Six subintervals are used for each initial bin.

For each selected mask, build a profile giving outer center polygons by tilt bin and inner polygons guaranteed to be in each tile. Intersect the red and rotated blue domains to make possible matching edges. A quarter turn preserves a square's orientation modulo $\pi/2$. Reject empty intersections, incompatible required points and edges that cannot participate in a perfect matching. The matching test uses augmenting paths. Fixing an edge means removing that row and column before matching the rest. The depth-first search visits every surviving option for its chosen row and removes only already used partners or incompatible edges. The replay starts from all mask pairs each time.

## 4. Invariants for geometric pruning

A state holds an outer polygon $C_{ik}$ for the possible centers of tile $i$ at angle bin $k$, and a convex polygon $P_i$ contained in that unit tile in every surviving realization. Empty outer polygons remove a bin. A tile with no bin contradicts feasibility. Two forced polygons meeting even at a point contradict positive clearance.

**Rounding.** Coordinates are in millionths. The grid parameter is $k/g\le t\le(k+1)/g$. Direction numerators are $g^2-k^2,2gk$ with denominator $g^2+k^2$. The midpoint direction uses $2k+1,2g$. Polygon clipping keeps vertices on the allowed side and adds the corners of the integer box enclosing every rational edge crossing. Taking their convex hull is an outer operation. For inner operations, floating-point intersections only propose integer points. A point is admitted by the routine safe only after every defining half-plane is checked with integers. Empty proposals weaken the result.

**Supports and inner shapes.** If the midpoint frame differs by $\alpha$ from an actual tile, write $b=\cos\alpha+|\sin\alpha|$. Over a bin its maximum is at an endpoint. A square of half-side $b/2$ in that frame encloses the unit core. One of half-side $1/(2b)$ lies within it. Inward rounding reserves two millionths before rounding corner coordinates to nearest integers. The extra four radial points use the inscribed disk. The hull $K_k$ of these points is centrally symmetric. If $n\cdot y\le d$ is a facet inequality for $K_k$, then
$$
 n\cdot y\le d+\min_{x\in C_{ik}}n\cdot x
$$
suffices for that facet at every possible center. Intersect all these inequalities across live bins to find new guaranteed points. Conversely every required point must be in the translated outer square. Different possible alternatives contribute a union for outer centers and an intersection for guaranteed points.

**No overlap.** The open interior of $P_j+K_k$ is forbidden to the center of tile $i\ne j$ in bin $k$. Central symmetry accounts for the sign of the moving summand.

For a single convex obstacle, the outer hull after removing its open interior needs only outside vertices and the first exits of edges joining inside to outside. For edges with both endpoints outside, the hull already contains the full edge. Equivalently, take the hull of the clips by all complementary half-planes. For a union of obstacles, the program follows the edges of the domain and every obstacle, removes intervals strictly covered by another obstacle, and encloses all remaining endpoints with outward boxes. All extreme points of the remaining polygonal set occur on those edges. For a lower-dimensional domain the joint filter conservatively returns the domain unchanged.

**Pairwise separation.** For squares to be disjoint, some signed edge normal of one must separate their projections. For a nonzero normal $n$ and a square of half-side $r$ with unit axes $u,v$, its support about the center is $r(|n\cdot u|+|n\cdot v|)$. The tested radius is $1/2$ throughout. Consider the normal of the first square varying between two grid rays. Its own support on a unit normal is $r$. On each endpoint ray $n$ use the lower bound $r\, n\cdot m$ for midpoint unit normal $m$. The positive linear combination at the true direction is still bounded by its own support.

If the other square has a distinct angle bin, there is no change of the signs in its support function inside the first cone. Its support is linear in that normal throughout the cone. At each endpoint ray the minimum over the other orientation interval is bounded below using the smaller endpoint projection, since the nonnegative sinusoid is concave between successive axis crossings. For an identical bin use twice the midpoint lower bound, since either square contributes at least $r$ in a unit direction. Center projections use their minimum over the other center polygon. Take the smaller thresholds across all other bins, and include normals of both possible owners. Strict satisfaction of every resulting upper inequality on the moving center precludes every separating axis. Only this forbidden intersection is removed. A redundant ray can be dropped when its inequality is implied by a nonnegative linear combination of its neighbors. The implementation uses integer cross products to check that implication.

**Line lengths.** For a line parallel to a board edge at transverse distance $d$ from a tile center, put $c=|\cos\theta|$, $s=|\sin\theta|$. Clipping the line by the four tile faces gives length
$$
\max\left(0,\min\left(\frac1{\max(c,s)},\frac{(c+s)/2-d}{cs}\right)\right)
$$
with the axis case treated by the rectangle limit where needed. For a lower estimate use the smallest height and plateau, the largest product and the largest possible distance in the bin. Include the maximum of this estimate and a chord of the guaranteed inner polygon, then minimize over possible bins as appropriate. The lengths contributed by all tiles sum to at most five. A fifth chord of length at least one is impossible in the presence of four such chords, by positive clearance. The radius guaranteeing length at least one is $(c+s)/2-cs$, minimized at the diagonal when present. Its rounded lower bound there is 0.207106. The program discards only strips forced to exceed the available length.

## 5. Extra points and local refinements

For each extra covering set the graph from tiles to possible marks must admit an injection. The rectangular version of the matching check is used. If a tile contains no other primary mark of its color besides the selected one, moving that selected mark alone in a certified cover forces the tile to contain the moved point. Otherwise the tile contains one of the two unselected marks of that color, because no selected mark belonging to another tile may occur. These alternatives are considered in both colors. Whenever the displaced point is forced by uniqueness, a certified narrower covering width forces its distance in tile coordinates to be at most half that width. The same applies to the closest primary point. A bound on this distance supplies an inscribed disk about that point. The depth code adds only points within that disk. The auxiliary files contain point coordinates, never the outcome of a coverage test.

**The 37-site condition.** A unit square with positive clearance from the walls either contains an integer lattice point in $\{1,2,3,4\}^2$ or its center is in a gap about a half-integer point. For an angle in $(0,\pi/2)$ the gaps are open squares parallel to the tile of half-side $d=(c+s-1)/2$. Here is an area proof.

At a half-integer point, each nearby integer corner has one tile coordinate of absolute value $(c+s)/2$. Moving the center by less than $d$ in each tile coordinate keeps all four out. More distant lattice points cannot enter, since their original distance is at least $\sqrt{5/2}$ and the center moves at most $\sqrt2d$. These proposed gaps have disjoint closures under integer translations. For a random center modulo the lattice the mean number of covered points is one, by integrating the tile indicator. A tilted unit square can cover at most two lattice points, and any such pair must be horizontal or vertical neighbors. A diagonal pair would require opposite corners and alignment with the board. The area for each neighbor direction is $(1-c)(1-s)$ from the intersection of two translated unit squares. Thus the probability of zero hits equals that of two hits, which is $2(1-c)(1-s)=(c+s-1)^2$. This uses the entire proposed gap area. On the boundary of each proposed gap one of the four corners lies in the tile, since the other coordinate has absolute value at most $|c-s|/2+d\le1/2$. Any remaining uncovered point would give an extra open set. At zero tilt no gaps exist.

A tile missing all integers contains its half-integer point and must have center in its corresponding rotated gap. Corner cells are impossible. At the lower left, both board-coordinate displacements from $(1/2,1/2)$ would have to exceed $d$ to clear the walls, whereas their sum is at most $2d\max(c,s)$. Reflect for the other corners. This gives 16 integer and 21 noncorner half-integer sites with distinct representatives and the extra restricted center regions for the latter.

**Conditional regions.** To handle correlations between orientation and center, subdivide the other tile's domain into four coordinate parts and two angle groups. For each nonempty part derive its own inner polygon. A center can be discarded if it lies in the forbidden region for every part. The local frame routine also splits each angle interval, rotates into rational midpoint coordinates, clips the outer center polygon against required anchors, and removes the union of open obstacles before returning to global coordinates. Outward projections enclose each rational vertex with a unit box in millionths. Inward half-sides lose two millionths to accommodate rounding. If a run stops at its iteration limit, a remaining domain stays open. It is never treated as a contradiction.

## 6. The first two screens

The 6,787 mask classes yield 8,400 bijections after the compatibility tests. Of these, 594 survive 32-bin geometry and 88 survive 64-bin geometry. The unit calculation in `shortcut.py` removes a further 41 whole assignments. The remaining 47 assignments give 62 branches because some of the chord tests split an assignment. The next rules explain the reduction.

## Why the shortcuts apply

### Five chord intervals

For a tile at tilt $\theta$, let $c=|\cos\theta|$, $s=|\sin\theta|$. On a vertical line at distance $d$ from the center, the length inside the tile is at least one whenever
$$
 d\le r(\theta)=\frac{c+s}{2}-cs.
$$
This follows by clipping the line against the four faces. The central plateau has length $1/\max(c,s)$ and the sloped part has length $((c+s)/2-d)/(cs)$. For axis alignment the interval has radius $1/2$. Exchange coordinates to use horizontal lines.

Choose **any five** tiles. Their intervals $[x_i-r_i,x_i+r_i]$ cannot have a common point, since five disjoint chords of length at least one would require more than five units once the positive gaps are included. Consequently there are distinct $i,j$ with
$$
 x_i-r_i>x_j+r_j.
$$
One can take the greatest left endpoint and the least right endpoint. This tests at most 20 ordered pairs. The choice of five uses proximity to a grid line as a heuristic. There is no assumption that the tiles form a grid.

Within each angle bin use the rounded lower bound $\rho_{ik}\le r_i$ from the chord code. For each tile define $L_i=\max_k(\max x_{ik}-\rho_{ik})$ and $U_i=\min_k(\min x_{ik}+\rho_{ik})$, with maxima and minima taken over its surviving center polygons. An ordered pair with $L_i\le U_j$ is impossible. Otherwise in the corresponding bins one must have $x_i\ge U_j+\rho_{ik}$ and $x_j\le L_i-\rho_{jk}$. These weak inequalities retain the boundaries. The code clips the two center regions accordingly and propagates. If no useful group is selected the whole domain is passed forward. See `src/stripe.cpp`.

### Marks and wall segments

If none of the 20 tiles can own an unselected mark, the contraction explicitly excludes it. The possible owners form an outer list, obtained by imposing containment of the point in a tile and checking incompatibility with other guaranteed points. A zero mask justifies the exclusion. No nonzero mask is treated as selecting a particular owner.

For each additional shifted cover translate a known point cover by $\delta$ in a board-axis direction. For a tile which can be shifted back within the board, coverage follows by translation. Otherwise reflect or turn the board so that the distance $y$ of its center from the relevant wall lies in $[h,h+\delta]$, where $h=(c+s)/2$. The new points lie on the line at distance $\tau$ from the wall. The code checks $\delta+1/2\le\tau\le\sqrt2-1/2$. Since $cs\le1/2$ and $2h-cs\ge\sqrt2-1/2$, we have $|y-\tau|\le h-cs$. The chord has length at least one, so it contains one of the four marks at integer coordinates on the line. Restricting these extra marks to the wall-crossing alternative preserves at least one assignment. Points shifted outside the board cannot be needed.

For the additional wall test take $c\ge s\ge0$ by reducing the tilt to the nearest axis. If $h\le y\le2-h$ then $|1-y|\le1-h$. A point on the line $y=1$ with horizontal displacement $u$ belongs to the tile whenever
$$
 |u|\le\min\left(\frac c2,\frac{1/2-s(1-h)}c\right).
$$
Indeed $c|u|+s|1-y|\le1/2$, and $s|u|+c|1-y|\le c-c^2/2\le1/2$. The integer implementation uses conservative endpoint bounds and intersects the resulting guaranteed segments over every bin. The test works at all four walls. Two tiles cannot share even one guaranteed point.

The joint obstacle calculation takes the forbidden half-planes from the original contact test, builds inner polygons from integer points checked against every inequality, then subtracts the union of their open interiors. This retains feasible points. See `src/joint_routines.hpp` and the baseline argument.

### Splitting and merging

Pick a center coordinate and cut at its current midpoint, using both closed half-planes. Apply the constraints to each half. If both are impossible, the parent is impossible. If one is impossible, use the other. If both remain, take the convex hull of their possible centers in each bin and retain points guaranteed inside the tile on both halves, together with all of the original guaranteed points. The resulting domain contains every feasible realization. Repeat with another cut. The angle version partitions the list of bins in two, retaining every index on exactly one side. Shared endpoint directions remain covered. This avoids growing a full binary tree. See `src/combine.cpp` and `src/turns.cpp`.


## Stronger wall bounds and conditional angle tests

If the distance of a center from the bottom wall is at most $1/2+d$, let $c\ge s\ge0$ denote its reduced direction cosines. Then $s\le4d$ because $1-c=s^2/(1+c)\le s/2$. For $d\le1/4$ the chord at height one contains all offsets of magnitude at most $1/2-2d$. Indeed $c/2\ge1/2-d$ and
$$
 \frac{1/2-s(1-h)}c\ge1/2-2d,\qquad h=(c+s)/2,
$$
using $h\ge1/2$ and $s\le4d$. For larger $d$ the existing wall test is used. Intersect the guaranteed segments across all bins before adding their endpoints to the inner polygon. The other walls follow by symmetry.

The later screens use conditional deductions. Select any subset of the angle bins of one tile. Copy the state, restrict that tile to the subset, and apply the geometric rules. If infeasible, these bins are deleted. Otherwise one may replace the center polygons for the selected bins of that same tile by their smaller outer enclosures. The other bins remain possible. Inner points learned only under the restriction are never made unconditional. Subdividing and merging a bin uses the convex hull of all surviving subdomains. A branch is counted as closed only on a geometric contradiction or a checked analytic inequality.

The special tests use the following partitions. All tile labels start at zero in the ordered matching. Assignment numbers are local identifiers in `certs/routes.json`.

* For 6 and 31, the position cuts in `finish.py` recurse into both closed half-spaces. The two sides overlap at equality.
* For 9, partition the 64 bins of tile 13 at indices $0,5,13,28,49,57,64$. Every group has a path contradiction.
* For 19, test $x_7\ge1.8$, $x_{12}\le3.2$, $y_9\ge1.8$ and $y_{10}\le3.2$ separately. The first two are impossible geometrically. The other two give paths. Intersect all four reverse weak inequalities for the remaining region and use another path. This covers all equality cases.
* For 26 use the arm argument in `corner/Proof.md`. For 1, 4, 7 and 25 use `grid/Proof.md`. The latter includes both sides of one height split. All other final exclusions use the common tests and `Paths.md`.
