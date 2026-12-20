# Why the chord check suffices for s(31) = 6

Here s(n) is the least side of a square containing n unit squares of arbitrary orientations with pairwise disjoint interiors. The upper bound follows by occupying 31 of the 36 cells of a six by six grid. The lower bound below needs a finite computation. Run the entire verifier as described in README.md.

## 1. Scale once and assign the marks

If a packing existed at side L < 6, enlarge it by 6/L, then take the concentric **closed unit square** inside each enlarged square, with unchanged orientation. Each lies strictly inside the interior of its enlarged square. These closed unit squares are pairwise disjoint, including their boundaries, and lie in (0,6)². Hence touching can be excluded for this auxiliary packing. This is the only use of strict slack in the side of the original container.

Take the 33 marks of Bentz, in rows indexed by r from 0 to 5. Their heights are 7/8 + 17r/20. On even rows x runs from 1 through 5 in unit steps. On odd rows x runs from 1/2 through 11/2 in unit steps.

The exact rational check by wlo2, data/cover6.py (downloaded by get_data.py), proves that every closed unit square in the container contains a mark. In the square's own frame this asks whether the axis-aligned squares of half-width 1/2 around projected marks cover the allowed centres. Reflection reduces the angles to [0,π/4]. For t = tan(θ/2) near zero, order comparisons in a sweep are polynomial signs checked by Bernstein bounds. The endpoint t = 0 follows by continuity and closedness. On the other subintervals a fixed inner square in the middle frame is used over a whole interval and the allowed centre box is enlarged. The successful sweep and strip pieces cover [0,5/12], which includes [0,√2−1]. The checker uses rational arithmetic.

Assign each square a nearest mark in the maximum norm of its own frame, breaking ties arbitrarily. Its distance is at most 1/2, so the assigned marks are distinct. A tile below means the square assigned a given mark. There are two vacancies. In the supplied order, mark i has column floor(i/3) and row within that column i mod 3. Vertical reflection sends i to 3(10−floor(i/3)) + (i mod 3). Of 528 vacancy pairs, 15 are reflected pairs off the axis and 3 are pairs on the axis. These 18 are fixed, leaving 255 two-element orbits, or **273 representatives** in total. Both Python and C++ enumerate them. The program compares all 273 masks with data/classes.csv.

On each of the 18 fixed masks there is an occupied mark on x = 3. Reflect the whole assignment if necessary so the centre of one specified such tile satisfies x ≤ 3. The other masks receive no extra restriction. We use this allowed cut on all 18 fixed masks. The published trees used it on 17.

## 2. Establish outer polygons for all possible centres

Use integer units D = 10⁶, so U = 6D. Coordinates of actual centres remain real. The orientation parameter t lies in [0,1] up to quarter turns and has 64 closed bins [k/64,(k+1)/64]. The frame is

    u = (1−t², 2t)/(1+t²)     v = (−u_y, u_x).

At all stages the polygon P(i,k) is a convex **outer** enclosure for the true centre of tile i if its orientation lies in bin k. An empty polygon rules out that bin. A tile losing every bin is impossible.

The supplied initial-64 table is checked against cert-64 using start.py. Only the marks and the outer centre polygons enter the new geometry program. The original core and axis records are skipped. The verifier checks the header, marks, integer range, convex polygon orientations and inclusions, and exhausts both files. The following justify the checks.

* A valid initial row a·p ≤ c holds on the centre box allowed by the walls, or on every rotated square of possible centres about the owned mark M. For the box, take the largest value of a·p on the box with margin D(u_x+u_y)/2. For the mark, substitute the four corners M + D(±u ±v)/2. Clearing the positive denominator gives quadratics. Check both endpoints and any interior minimum.
* A nearest-mark split chooses a competitor Z and one signed frame normal a. Check a·(Z−M) > 0 at both endpoints. If (b−a)·p < b·Z−a·M for all three other signed normals b at both endpoints, then b·(p−Z) < a·(p−M) for all four normals throughout the bin. Indeed, the frame at an intermediate angle is a nonnegative linear combination of the endpoint frames with the same coefficients for every turn. This would make Z strictly nearer. Hence the six weak reverse inequalities, taken as alternatives, cover every legitimate centre, including ties. These are exactly the six children in start.py.
* For every edge of the rational intermediate polygon, each terminal certificate gives a nonnegative linear combination of two rows implying its inequality, or a nonnegative combination of three rows giving 0 ≤ a negative number. Cramer's rule with signed determinants checks the multipliers by integer cross multiplication. All edges together imply containment in that polygon. It lies inside the supplied outer polygon by a vertex check. For each polygon all of its vertices lie on the inner side of every listed edge, and successive turns are strict, so the listed edges describe its convex hull.

The C++ pass also clips each initial polygon using a downward-rounded lower bound on the half-width at a wall. It recomputes the bound from the endpoint supports below.

## 3. A pairwise exclusion

This is a new implementation of the arc-pair argument in wlo2's ENGINE_SPEC §5.4 (rule R4). The rule itself comes from the geometry kernel of Mira Cult's 18-square proof, which wlo2's proof runs. No code of that kernel is used here. It uses the same discrete directions with possibly different positive integer scaling. There is no dependency on the old geometry executable.

For bin k write E(k) for the eight directions formed from its two endpoint frame normals and all their quarter turns. There are 256 unique rays. Representatives n are quarter turns of (64²−j²,128j), for j = 0,…,63. The endpoint j = 64 uses the corresponding turn of j = 0. For a centred square with frame u,v put

    H(n) = (D/2)(|n·u| + |n·v|).

For each ray n, λ(k,n) is the floor of the smaller endpoint value of H over bin k. This lower-bounds the support throughout the bin. The absolute-value signs do not switch in its interior, since n itself is an endpoint direction modulo a quarter turn. Between endpoints the support is a positive sine-cosine sum with second derivative equal to its negative, hence concave. For n in E(k), also set w(k,n) = floor((D/2)n·μ), where μ is the unit normal for the midpoint in t turned like n. This μ is common to the two endpoints of a turned bin.

Fix source tile j and target tile i in bin k. For every live source bin l put m(l,n) = min over p in P(j,l) of n·p. Construct a forbidden **open** region for the target centre x by intersecting the inequalities below for every live l.

| Directions | Required strict inequality inside the forbidden region |
| --- | --- |
| n in E(l) | n·x < m(l,n) + w(l,n) + λ(k,n) |
| n in E(k) | n·x < m(l,n) + λ(l,n) + w(k,n) |
| l = k and n in E(k) | n·x < m(k,n) + 2w(k,n) |

Arcs::start groups the minima in the first two rows as T and A, respectively. C supplies the last row. Arcs::make uses the smallest applicable offset.

To see why a true centre x is outside, take the actual source bin l and centre y. Two disjoint closed squares are strictly separated along a side normal e of one square, oriented from source to target. Indeed the difference polygon of two centred squares has only edge directions from those squares, and x−y lies outside that polygon. Let the square owning the normal have bin b, and let G be the support of the other square. Then

    e·(x−y) > D/2 + G(e).

Write e as a nonnegative combination of the two integer endpoint normals of its turned bin. When l differs from k, G is linear on this wedge because its changes of sign are outside the open wedge. The corresponding first or second row above implies at both endpoints n that n·(x−y) < (D/2)n·μ + G(n). Combining gives e·(x−y) < (D/2)e·μ + G(e) ≤ D/2 + G(e), a contradiction. When l = k, combine the third row instead to get e·(x−y) < D e·μ ≤ D. Every square has support at least D/2 in a unit direction. Both cases contradict separation.

## 4. Enclosure and acceleration

**Removal.** Keep every vertex of the target polygon outside or on the boundary of the forbidden region. On each edge with one strictly inside endpoint, retain the first exit towards the outside endpoint. The convex hull of these points contains the entire allowed remainder. For each closed complementary half-plane, the clipped polygon has old surviving vertices and intersections on old edges. If both endpoints survive, their entire segment is in the hull. If one survives, the segment from its first exit to that endpoint is included. Two interior endpoints cannot yield such a clipped point. This also handles a point or a segment. Enclose each rational crossing by the corners of its coordinate-wise floor/ceiling box before taking the integer convex hull. Boundary-only intersections survive. A simple coordinate cut uses the same outward rounding.

**Redundant planes.** The default Arcs::coarse filter considers three ordered rays a,b,c spanning less than a quarter turn. Write n_b = α n_a + β n_c with α,β > 0. A direction b may be omitted when

    T_b − 1 ≥ α T_a + β T_c.

Restore it if the target bin lies in the angular sector from a to c modulo quarter turns. Always retain all target endpoint directions. For any other bin, each of its two endpoint supports is linear throughout that sector. Their minimum is positively homogeneous and concave there. Thus λ(k,n_b) ≥ αλ(k,n_a)+βλ(k,n_c)−1 after flooring. Adding the two estimates shows that the strict constraints in a,c imply the one in b, including any tighter constraints in a,c. Induction in reverse deletion order covers subsequent omissions. The determinant test uses integer cross products. The option --plain instead tests every finite plane and bypasses this filter.

**Scheduling.** Distance filters, early skips, queued sources, thresholds and round limits only omit potential reductions. Omitting an entire update preserves an outer enclosure. A child copies its parent's tile before changing it. The two ordering scores and other floating-point choices select lines or splits only. A timeout, missing direction for a needed split, node limit or exhausted depth cannot certify a class.

**Arithmetic.** All retained coordinates are in [0,6·10⁶], and the absolute components of representative normals are at most 8192. Centre determinants are bounded by 7.2·10¹³, dot products by 9.84·10¹⁰ and finite plane offsets by 1.3·10¹¹. The infinity sentinel 2⁵⁶ is used only for absent directions. Dot products and the support numerators fit signed 64 bits. Products for crossing comparisons, interpolation and plane implication use signed 128 bits. The initial certificates and the cover use Python arbitrary-precision integers and rationals. A polygon exceeding the implemented size limit raises an error.

## 5. Branch on a common line

The chord condition of this section is wlo2's band guard, restated for closed unit squares. Branching on its first exception and the restriction from five chords are new here.

For an angle θ put c = cos θ, s = sin θ, w = c+s. For a horizontal or vertical line at distance d from the centre of a unit square, the chord length inside the square, when positive, is

    min(1/max(c,s), (w/2−d)/(sc)).

Intersect the two intervals cut out on the line by the frame inequalities to obtain this formula. For an axial square use length 1 when d < 1/2. Hence length at least 1 is guaranteed for

    d < H(θ) = w/2 − sc = (1+w−w²)/2.

Since H decreases as w increases from 1 to √2, take h(k) = floor(D min H) at the larger-w endpoint of each bin, or 207106 for the bin containing π/4. The latter is floor(D(√2−1)/2). This is a sufficient half-width. Six disjoint closed chords of length at least one cannot fit on a line of length six, since there must be positive gaps.

For the projected coordinate of a tile, let [L(k),R(k)] be its polygon projection in each live bin. Its guaranteed interval of line positions is

    ( max_k (R(k)−h(k)), min_k (L(k)+h(k)) ).

The sweep in cap5 closes a state on a six-fold overlap. End events precede start events at a tie. If five intervals cover an open interval (a,b), the centre coordinate of a sixth tile in bin k must avoid (a−h(k), b+h(k)). Where only one side can survive, clip to that side. When both sides can survive the checker can safely keep both in one convex enclosure.

**The main change in the search** is to branch on where the first exception to a six-tile chord condition occurs. Select a line v and six distinct occupied tiles. In each bin of each tile cover the whole coordinate axis by three closed alternatives, with p in integer coordinate units but allowed to be real.

| Alternative | Constraint |
| --- | --- |
| Low | p ≤ v−h(k)+1 |
| Central | v−h(k)+1 ≤ p ≤ v+h(k)−1 |
| High | p ≥ v+h(k)−1 |

The central strip guarantees the strict chord condition. The one-unit inset and shared endpoints leave no gap. Try both side alternatives for the first tile, then keep it central for all remaining trials. Repeat for the next tile. A tile already forced at v needs no exception. If all six stay central, check distinctness, occupancy and strict containment explicitly, then close by the chord argument. If a cut empties a tile it closes immediately. When this choice is ineffective, an ordinary coordinate split p ≤ v or p ≥ v covers all possibilities. Every recursive branch either closes or makes the run fail.

## 6. What a pass establishes

For one class, if there are S nonempty side trials, E immediately empty side trials and B binary splits, then the number of terminal states must equal 1 + S + E + B. Each line node has one central continuation plus its side trials. A second identity accounts for all terminals by reason. These checks complement the geometry, and the launcher repeats the identities. The per-class CSV includes each count.

A full pass excludes each of the 273 representatives. The reduction in section 1 then excludes every smaller side, and the grid gives equality. The computation depends on the soundness of the arithmetic and programs above. It is a computational argument with shared premises from wlo2. It supplies neither a Lean proof of the new code nor a verdict-by-verdict audit of the earlier trees. See SOURCES.md for attribution.
