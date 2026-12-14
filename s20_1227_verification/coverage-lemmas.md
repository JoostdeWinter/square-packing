# Short proofs for each rejection rule

Notation: tile = closed unit square with centre x and angle θ (taken modulo a quarter-turn, θ ∈ [0, π/2]).
Bin k = [θ_k, θ_{k+1}], θ_e = 2 atan(e/N); d_e = (N²−e², 2Ne) has length L_e = N²+e², so cos θ_e and sin θ_e are
exact rationals. Every rule below shows that the true centre of a tile of a strictly separated packing (after the
dilation/shrink of the brief) stays inside the computed set; all roundings move bounds outward.

0. Outer clipping. P ∩ {n·x ≥ t} for convex P is the hull of the vertices of P that pass and the crossings of edges
   with the line. Replacing a crossing by the integer corners of its grid cell (mathematical floor, also for negative
   values) gives a superset of that hull. For a union of closed half-planes H_n with forbidden convex region
   R = ∩{n·x < t_n}: every vertex of P ∩ H_n is a vertex of P in H_n (hence outside R) or a crossing on ∂P. A crossing
   on an edge with both ends outside R lies on that edge; an edge with both ends in R lies in R (R convex); on a mixed
   edge each H_n meets the edge in an initial segment from the outside end, and the longest such segment (compared
   exactly by 128-bit cross products) contains all crossings. Hence hull(kept vertices, farthest crossings) ⊇ P ∩ ∪H_n.
   Polygon ∩ polygon is done by clipping with the edge half-planes of the second operand, or with its bounding box if
   it is a point or segment. Empty result ⇒ no admissible point.

1. Walls. The half-width of a unit square in an axis direction at relative angle θ is (cos θ + sin θ)/2, concave on
   [0, π/2], so its minimum over a bin is at an endpoint. The tile lies strictly inside the board, so each centre
   coordinate lies in [h_min, 5 − h_min]; h_min is rounded down (box grows).

2. Assigned mark p. If p ∈ tile then x lies in the congruent square about p. Its half-width in the direction m of
   parameter (k+½)/N is h(α) = (|cos α|+|sin α|)/2 with |α| < π/4 over the bin; h is increasing in |α| there, so the
   maximum is at an endpoint; scaled exactly by L_m it is (|m·d_e|+|m×d_e|)/(2L_e), rounded up. Diagonals m ± rot(m)
   have length √2 L_m and |x − p| ≤ 1/√2, giving the exact bound L_m·U0.

3. Nearest mark. The chosen mark p minimises the frame infinity norm among marks of its colour, ties allowed. For a
   rival q pick a signed axis u with u·(q−x) = ‖q−x‖_frame; then u·(q−x) ≥ v·(p−x) for every signed axis v. For fixed
   x this difference is linear in (cos θ, sin θ), and (cos θ, sin θ) is a nonnegative combination of the two endpoint
   directions, so one endpoint satisfies it. Multiplying by L_e gives exact integer half-planes (no rounding).
   v = u reduces to u·(q−p) ≥ 0, again true at some endpoint. Result: union over u of the intersection over v of the
   union over endpoints; each union is replaced by a hull. Rivals with |q−p| ≥ √2 are omitted: since
   ‖q−x‖_frame ≥ |q−x|/√2 ≥ (|q−p| − 1/√2)/√2 ≥ 1/2 ≥ ‖p−x‖_frame, they never beat p (the code keeps all rivals up to
   distance 2 anyway).

4. Other selected marks. A mark p′ chosen by another tile lies in that tile, hence outside this one: some signed face
   normal u has u·(x−p′) > 1/2. Write u = a n₀ + b n₁ with n₀, n₁ the endpoint normals (a, b ≥ 0). Projection on the
   bisector gives (a+b) cos(δ/2) ≤ 1 with δ ≤ 2/N, and cos(δ/2) ≥ 1 − 1/(2N²). If both n·(x−p′) ≤ c with
   c = (1 − 1/(2N²))/2 then u·(x−p′) ≤ (a+b)c ≤ 1/2, a contradiction. So x lies in the union of the eight closed
   half-planes n·(x−p′) ≥ c (c·L_n·U0 rounded down). Marks farther than √2 from p are skipped (they cannot lie in a
   tile that contains p); the code applies the rule to all marks within distance 2. In the joint pass the marks of
   the other colour of every other tile are added.

5. Separation. As in the brief: strict separation gives a face normal u of one tile with u·(x−y) > h_x(u)+h_y(u).
   For the tile supplying u, the weighted endpoint bounds b(n) = (1−1/(2N²))/2 satisfy a b(n₀)+b b(n₁) ≤ 1/2 = h(u).
   For the other tile in the same bin the same holds; in a different bin, no face normal of it lies strictly inside the
   cone (n₀, n₁), so its support function is linear on the cone and a h(n₀)+b h(n₁) = h(u); its lower bounds b_j(n)
   are endpoint minima of a concave function within one closed quadrant, so b_j(n) ≤ h(n). Adding the two endpoint
   inequalities with weights a, b then contradicts strict separation unless some endpoint normal n satisfies
   n·(x−y) > b_k(n)+b_j(n). Since y ∈ D_j gives n·y ≥ min_{D_j} n·y, and flooring only lowers the bounds,
   n·x > lo_F(n) + ⌊b_k(n)⌋. Hence x lies in the union over the 4N rays of
   {n·x ≥ lo_F(n) + ⌊b_k(n)⌋}, lo_F(n) = min over live bins j of (min vertex n·y + ⌊b_j(n)⌋). This is applied with
   rule 0 (union trim). Using fewer neighbours or sweeps only leaves more points.

6. Matching graph. A tile containing red p and blue q has |p − q| ≤ √2 (tile diameter) and its centre in both
   colour polygons of its true bin; an outer intersection that is empty in every bin excludes the pair. Every perfect
   matching of the remaining bipartite graph is enumerated (exhaustive backtracking, all blue choices).

7. Chords. On a horizontal or vertical line at distance d from the centre, the chord length of the tile equals the
   density of the projection, i.e. overlap of a centred width-A interval and a width-B interval displaced by d,
   divided by AB (A = max(cos, sin), B = min). Hence chord ≥ λ whenever λA ≤ 1 and S − 2d ≥ λ(S² − 1) (S = A+B,
   S² − 1 = 2AB). Using A_max over the bin and checking the concave function S − 2d − λ(S² − 1) at both ends of an
   enclosure [S_lo, S_hi] of S (S_hi = 1.41422 ≥ √2 if the bin contains 45°) gives a valid λ for every centre at
   distance ≤ d_max of the bin polygon; the tile bound is the minimum over live bins, rounded down. Strictly separated
   tiles inside the open board meet the line in disjoint intervals of total length < 5, so Σλ ≥ 5 rejects. For one
   tile, chord < τ = 5 − Σ(other λ); where the guaranteed chord is ≥ τ (d ≤ r, r from the same two inequalities,
   rounded down) the centre is impossible. If only one side of the closed strip remains in a bin polygon, clipping to
   that side (boundary included) is exact up to rounding; if both remain the polygon is kept.

8. Splits. Bisecting one tile's centre range with both closed halves retained covers the parent; a parent is kept if
   either child is kept, and every child left at the depth limit counts as kept.

9. Symmetry. The eight board isometries preserve the board, map the mark set to itself (four exchange the colours)
   and preserve the nearest-label rule including ties, so each labelled packing maps to one whose mask pair is the
   orbit's least pair. All matchings at the representative are enumerated, so no stabiliser reduction is assumed.
