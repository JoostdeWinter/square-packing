# Targeted review of the W1b verifier (Gemini, w1b_verifier_frozen.zip)

Reviewer: Claude Opus 5.5, 14 December 2026. Scope: the parts whose failure could let an invalid
certificate pass. Each item was read against the cited specification. Verdict per item: OK means the
code implements a sound rule; outward rounding was checked in each case.

## Geometry kernel (src/poly_geom.hpp)

- Angular grid. Endpoint rays (b²−a², 2ab, b²+a²) for t = a/b give exact cos and sin of 2·atan(t).
  The nonuniform map f has slopes 1/4, 2/4, 9/4 on the first half and f(1/2) = 1/2, f(t) = 1−f(1−t),
  as specified. OK.
- clip_disjunction. Keeps vertices that satisfy at least one closed cut. On a mixed edge it keeps the
  crossing farthest from the surviving end (fractions compared exactly) and encloses it by its
  floor/ceiling corners. This is a superset of P ∩ (union of cuts). Zero cuts give the empty set, which
  is correct for an empty disjunction. OK.
- Per-bin constants. Wall margin H(c+s) and unit-chord radius H(c+s) − U·c·s are minimised over the bin
  endpoints and, across 45°, the exact diagonal value (both are concave in c+s), then floored. Plateau
  bound U/max(c,s) floored at the worse endpoint. Assigned-mark support uses the larger endpoint value,
  rounded up. Slope caps rounded up, 1 across the diagonal. OK.

## Starting polygons (ops_engine.hpp, get_init_tile_bins)

- Each bin is split into 6 (g ≤ 64) or 2 subintervals whose union is the bin, and the results are hulled. OK.
- Containment of both assigned marks along the subinterval's middle ray and its rotations. OK.
- Other selected marks of either colour within √2 of the assigned mark are excluded with eight endpoint
  half-planes at threshold H·cos(angle to middle ray). This follows from u·m ≤ 1 for the middle ray m,
  a slightly sharper form of the cos(δ/2) argument. Marks farther than √2 cannot lie in the tile. OK.
- Nearest-mark cuts against unselected marks within √2: (w−v)·x ≥ w·p − v·q at one endpoint, sign test
  for w = v, hull over v. Matches PROOF.md. OK.

## Operations

- Contraction 20j+i (op_contract). Same bin: offset 2H·cos α at each endpoint. Different bins: H·cos α
  for the tile that owns the separating face plus the source's endpoint minimum of its half-width,
  taken for both possible owners. The disjunction runs over all source bins, combining equal normals
  by the smallest threshold. This is the separating-axis argument with the middle-ray bound. OK.
- Chord sweep 400. Tile::interval is the set of lines on which every possible centre guarantees a
  chord ≥ 1. Five such tiles on one line contradict the length budget. With four, every other tile is
  pushed outside [a − r, b + r] (closed, floored radius). The Rev 4 change accepts target 0 when a
  five-tile overlap already holds on the pre-sweep intervals: that overlap is itself a contradiction. OK.
- Variable chord 401. Guaranteed chord λ ≤ min(plateau, (H(c+s) − d)·U/(U·c·s)) at the bin endpoints and
  the diagonal, with half-width floored and c·s rounded up; concavity in c+s covers the bin. A total of
  at least 5 contradicts; otherwise each tile's room removes the open strip |x − line| < r_cut. Bounds
  from the pre-sweep extents stay valid (PROOF.md line 224). OK.
- Displaced points 404. Per bin, hull of: contains unselected mark 1, contains unselected mark 2, or
  contains all seven displaced points (COVERS.md "Consequence for one assignment"). If no unselected
  alternative survives, the displaced points are excluded from every tile whose assigned mark is within
  2√2 (a tile containing a displaced point has its mark within √2 + 1/2). OK.
- Grid doubling and rebinning to 256. Children copy the parent polygon (finer bins are subsets); each
  new bin hulls all old bins with positive overlap, which covers boundary angles. Wall and mark cuts
  are then re-applied. OK.
- Split 403. Both closed halves, each with a complete child proof. OK.
- Gap split 405. Children for every ordered pair with A_i > B_j, imposing x_i ≥ B_j + ρ_i and
  x_j ≤ A_i − ρ_j per bin; no child means an immediate contradiction. Matches PROOF.md and is valid
  because five guaranteed unit-chord intervals cannot share a point. OK.
- Path terminal 402. Step test (l > a·w, forced if h ≥ a and (w + a·h)² ≤ 1 + a²), range ≤ G(e) per arm
  with the opposite switch tile in the slope bound, the three offset tests and the two-path switch rule
  are implemented as Paths-v2.md states, in exact integer arithmetic. OK as an implementation.
- Replay control. A target 0–19 branch passes only if the first emptied tile equals the target (with
  the target-0 exception above); terminals 402/403/405 require a nonempty state; trailing tokens,
  wrong ops and malformed records raise errors and count as FAIL. OK.

## Cover proof (src/verify_covers.cpp)

Moving-frame rectangles over t = (a+bw)/(d(1+w)), certified coefficientwise for all w ≥ 0. Subtraction
keeps outward pieces when endpoint order is uncertain; discards need nonpositive width or certified
separation from the open wall-compatible domain in x, y, u or v. Cell or depth limits force failure,
never a pass. OK. This also covers the base-cover premise that the W1a run assumed.

## 37-cases and 11-cases commands (replay_text_proof)

- M (split, sweep both halves, keep the survivors or their hull), A (refine an angle range under the
  assumption that the tile lies in it; clear it if that empties a tile, else keep only that tile's
  refined bins), T and S (branches whose union covers the parent), G (same gap split as 405), P (same
  path check), E (requires an empty tile), Q (at most one export per tree, never on an empty state),
  F and B 256 (as above). Each is sound. OK.

## Grid witnesses (scripts/verify_grid_and_corner.py)

- Rows are linear forms in nonnegative unknowns (Grid-rows.md line 81), coefficients rounded up, which
  keeps each necessary inequality valid. A witness must use increasing row indices, positive integer
  weights, at least one strict row and give a nonpositive sum in every column: a Farkas contradiction.
  The regenerated 76,606 rows reproduce the published hash. OK.

## Path lemma (Paths-v2.md), checked separately

Reduction: for a straight path, summing the two wall and four step inequalities and subtracting five
unit widths gives exactly the stated sum of L terms, with p_1 = q_5 = 0 (checked by hand).
Symbolic check (sympy): the monotone-case expansion L = F(z) + (Y−H')(z−p) + (Y+f)(q−z) is an identity.
Numerical checks on fine grids: φ(2A) − φ(A) ≥ e(1 − 3e/2 − e²/2)/(1+e²) for 0 ≤ e < 0.5616 (where
G(e) > 0); u ≤ F(z); F(z)/2 ≤ z²/4; 1/√2 − 1/2 = 0.2071 < 0.208; the offset-test-3 bound
((1+a)c−1)/2 + F(p) − Dp ≥ F(a)/2 for 0 ≤ p ≤ a ≤ 0.44 and D = 1/2 − a²/4. All hold (margins down to
rounding at the degenerate end points).
Adversarial minimisation (SLSQP, hundreds of random starts) of the arm sum ΣL over tile slopes, normal
slopes, switch slope b and offsets Y in [F/2, 1 − F/2] with Y range ≤ G(e): minimum 0 (reached only
at e = 0) for arms of 1–4 tiles and for the straight 5-tile path. See path_lemma_check.txt.
This is strong evidence for the lemma, not a proof of it.

Power check: the same search finds clearly negative sums once the range bound is loosened to 3·G(e).

## Corner argument (Corner.md, row 6431), checked numerically

With the table's bounds and the pose inequalities as premises, the two-arm sum and the inner-tile claim
L ≥ 0.19(q₋ − p₋) have minimum 0 (reached at zero slopes). Not covered: the step slope beyond 1 on
(2,7), the small-tilt strip argument that supplies the pose inequalities, and a loosened Y bound on
tile 9 still gave no violation, so this search has not shown power there.

## Not reviewed

- The analytic argument behind the four grid rows (11-cases/grid/Proof.md, B1–B4) as mathematics, and
  the premises of the corner argument listed above. Together these close 5 of the 403 rows.
- Integer overflow is guarded by 128-bit intermediates and checked conversions; no formal bound proof.

## Conclusion

No soundness error was found in the code. The path lemma passed symbolic, numerical and adversarial
checks. The remaining unchecked mathematics is the grid argument for 4 rows and parts of the corner argument for 1 row.
