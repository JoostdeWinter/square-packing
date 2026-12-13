# Assignment coverage for s(20) = 5

Version 2 · 13 December 2026 · [Issue #1227](https://github.com/jlevy/squares/issues/1227) · [Original specification](https://github.com/JoostdeWinter/square-packing/blob/c8020eab41e1dc688701e0ff80b0476015bcc625/s20_enumeration_check/SPEC.md)

## Why this revision exists

An earlier attempt reportedly retained about 4.9 million assignments. That result was inconclusive. A separate author-side replay recovered the published list using the submission’s geometric filters. It checked the final enumeration conditional on those filters. Both outcomes were known when this revision was written with OpenAI Codex.

Section 5 adds optional guidance on propagating constraints among all twenty tiles, reusing work across masks and testing complete matchings. The mathematical premises, symmetry convention and coverage criterion are unchanged. This document proposes a new check and makes no claim that an independent implementation has already succeeded.

## Purpose

Check whether the published list L of 8,400 assignments covers every assignment that could arise from a hypothetical packing after the symmetry reduction in section 4. Construct a certified superset L′ of all such assignments. Test each member of L′ for coverage by L, allowing the stabilizer images defined in section 6. Exact equality is unnecessary.

For a fresh implementation, start with this document alone. Record any prior exposure to the submission, its code, exported graphs, intermediate results or checkers. Keep the repository, earlier implementations and their results outside the working environment. Retrieve only the reference list, after the freeze in section 6. If the implementer has previously seen the submitted code, label that run source-informed. Preserve any earlier run separately.

Use integer or rational arithmetic for every exclusion. Floating point may suggest a candidate calculation if exact arithmetic then verifies it. Guard against overflow.

## 1. Setting

Assume twenty closed unit squares ("tiles") with arbitrary rotations lie in a square board of side S < 5 with disjoint interiors. Scale the board to side five and shrink each tile about its centre back to unit side. The tiles then lie in the board [0,5]² with positive clearance between any two tiles and between each tile and the walls. Everything below uses only this strict separation.

## 2. Marks

The red marks occupy rows at y = 0.9, 1.7, 2.5, 3.3, 4.1. The first, third and fifth rows have x = 1, 2, 3, 4. The second and fourth rows have x = 0.5, 1.5, 2.5, 3.5, 4.5. That gives 22 points. Sort them by x, then by y, and number them 0–21.

Blue mark i is the image of red mark i under (x, y) ↦ (5 − y, x). The blue set is the red set turned a quarter turn about the board centre.

## 3. Labels (premises you may use)

The following facts are proved elsewhere in the submission and are not part of this check.

1. Every tile contains at least one red mark and at least one blue mark.
2. For each colour, assign to each tile the mark of that colour that is closest to the tile centre in the infinity norm of the tile's own frame (the maximum of the absolute components of the displacement along the tile’s two axes). Ties may be broken in any way. The assigned mark lies in the tile.
3. Because tiles have positive clearance, two tiles never share an assigned mark. So each colour has exactly 20 assigned marks and 2 unassigned ones.

An assignment is therefore a red mask a (20 of 22 red marks), a blue mask b (20 of 22 blue marks), and a bijection between the selected red and selected blue marks (red mark ↔ blue mark of the same tile).

For a tile with assigned red mark p and blue mark q, a sound filter may use these facts.

- the tile is a closed unit square inside [0,5]² (you may relax "strictly inside" to "inside").
- p and q lie in the tile.
- no red mark is strictly closer to the centre than p, and no blue mark is strictly closer than q, in the tile-frame infinity norm.
- no other selected mark of either colour lies in the tile, because it belongs to another tile and tiles are disjoint (you may relax this to "not in the open interior").
- two different tiles have disjoint interiors.

A tile's orientation matters only modulo a quarter turn.

## 4. Masks and symmetry

There are C(22,2)² = 53,361 ordered mask pairs (a, b). Encode a mask as an integer with bit i set when mark i is selected.

The eight isometries of the board [0,5]² map the 44 marks onto themselves. Some keep the colours and some swap them. Under an isometry g, the image of (a, b) is formed by mapping the selected marks. If g keeps colours, use the images of a and b in that order. If g swaps colours, use the images of b and a in that order.

Partition the 53,361 pairs into orbits and take as representative the pair that is lexicographically smallest as an integer pair (a, b). The expected census is 6,787 orbits, with 3 of size 1, 11 of size 2, 212 of size 4 and 6,561 of size 8. Construct the action yourself from the coordinates and check that it is a group.

When transporting an assignment, apply the same isometry to all 20 pairs. For a colour swap, reverse the two images within each pair so red comes first. Sort the transformed pairs by red index. Distances in the transformed tile frame and ties are preserved. Every packing can therefore be moved to a representative mask pair.

Enumerate all surviving bijections for that representative. Do not silently identify different bijections under symmetries fixing the representative mask pair. If you use those symmetries for speed, expand the surviving orbits before the set comparison.

## 5. The filter

For each representative, retain a superset of every possible bijection, including all admissible tie choices. Every exclusion needs a proof valid for the whole region it removes. Keep unresolved regions or mark the run incomplete. Include all boundary orientations, including endpoints shared by adjacent bins. A timeout, numerical failure or memory limit cannot justify a rejection.

The following approach is optional. Choose the numerical representation, subdivision and stopping rules independently. Record them before opening L. The desired runtime is five minutes on two CPU cores for a full enumeration from the marks. Report actual wall time, CPU time, thread count and any preprocessing separately. The time target has no bearing on whether a result establishes coverage.

### 5.1. Start with one colour

There are at most 231 masks for one colour. For each mask, use one tile variable for each of its 20 selected marks. For each variable and orientation interval, enclose all possible centres in an outer set. Test board containment, containment of the assigned mark and the nearest-mark inequalities against all 22 marks of that colour, including the two unassigned ones. Another selected mark belongs to another tile. An unassigned mark may lie in this tile.

A rational parameter is t = tan(θ/2) in [0,1], with cosine (1 − t²)/(1 + t²) and sine 2t/(1 + t²). The closed interval includes both representations of the axis orientation. Bound every test over the full interval. A sample at the midpoint alone cannot certify an exclusion.

### 5.2. Propagate across the 20 tiles before pairing colours

For each tile j, maintain a set Hⱼ contained in every remaining possible placement of that tile. Its selected mark is an initial choice. Convexity allows the convex hull of points individually guaranteed to belong to the same tile. If a guarantee depends on the orientation, take the intersection of guarantees over all live bins before using it unconditionally.

For example, let K be a centrally symmetric polygon contained in every unit square of a particular bin when centred at the origin. A tile i in that bin with centre x contains x + K. If x belongs to Hⱼ + (−K) for some j different from i, then x + K meets Hⱼ. This contradicts positive clearance. A certified inner approximation of that forbidden region is sufficient for pruning.

Conversely, if a convex polygon D encloses the centres in one bin, every point in the intersection of v + K over its vertices v belongs to the tile throughout that bin. Indeed, each centre in D is a convex combination of those vertices and K is convex. Skip this construction for an empty bin. A tile with no live bin rules out the mask if each removal was certified.

Repeat these operations as useful. Outer enclosures of surviving centres may be enlarged. Guaranteed tile subsets and forbidden regions may be shrunk. A fixed number of rounds is sound if all unresolved possibilities survive. Additional lemmas such as auxiliary point covers need their own justification if used.

### 5.3. Reuse profiles and join the colours

Cache each single-colour result by mask. A quarter turn maps red marks to blue marks with the same indices and preserves the orientation of a square modulo a quarter turn. Rotate the geometric sets as well as the marks. Reuse only deductions whose premises are preserved by that rotation. Keep contractions specific to a mask pair separate from the shared profiles.

For each representative, form a bipartite graph. A red and blue label on the same tile must allow a common centre and orientation. Retain the edge if any orientation remains unresolved. An edge can be removed if fixing it leaves no perfect matching. A whole graph without a perfect matching rules out that representative.

For a surviving edge, combine the two required tile subsets by convex hull. They belong to the same tile under that edge hypothesis. If two edges on different tiles have intersecting required subsets, they cannot coexist. More generally, a deduction for one possible partner may be used unconditionally only if justified for every surviving partner. Propagate these restrictions as useful.

### 5.4. Enumerate exhaustively

Branch on an unmatched red label and try every unused blue neighbour. Prune a branch only by a justified exclusion. Logging graphs and conflict witnesses makes this final traversal easier to audit. Any saved graph still needs a justification for its missing edges.

The pure distance condition |p − q| ≤ √2 leaves 41,119,361,500 bijections over the 6,787 classes. This diagnostic and the size of L must never be used to decide exclusions.

## 6. Output and comparison

Use one line per surviving assignment in the following format.

`a_b j0 j1 … j19`

where a and b are the decimal masks of the representative, and jk is the blue mark index paired with the k-th selected red mark in increasing index order. Call this set L′.

Before consulting L, freeze the source, dependencies, exact run command, logs and L′. Record SHA-256 digests and the per-representative counts, including those with no survivors. If saving all rows is impractical, freeze an exact, exhaustively traversable representation and its deterministic comparison procedure. Mark incomplete runs explicitly.

Only after that freeze, retrieve the [assignment file at commit a01a436](https://github.com/JoostdeWinter/square-packing/blob/a01a436750ce728bb87e968eb0d0ee1996b48a68/s20_w1_review/v3/assignments.txt). Record its digest. Strip only its final comparison label. Parse both lists as integer tuples. For each row check the mask range, 20 set bits per mask, representative status, and 20 distinct blue indices whose set is precisely the blue mask. Report duplicates before deduplication. Expect 8,400 unique rows over 3,177 distinct mask pairs in L. Investigate any input mismatch before interpreting the result.

Let A denote the assignments genuinely possible under the stated premises after reduction to representative masks. The filter must establish A ⊆ L′.

- Count a row of L′ as covered when it lies in L, or when it is the image of a row of L under a symmetry that fixes its mask pair. Such an image describes the same packing after that symmetry, so it needs no separate elimination. There are nine additional distinct images outside L under these symmetries.
- If every row of L′ is covered, then A is covered. This establishes coverage conditional on the premises and the soundness of the implementation.
- If L′ contains rows that are not covered, report the comparison as inconclusive. Such a row may survive because of a looser approximation. It is not evidence by itself of a feasible packing or an error in the original enumeration. Report these rows or a reproducible representation of them. Record further exclusions as a follow-up.
- Report L ∖ L′ as well. If the new exclusions are sound, these rows do not undermine coverage. Audit unexpected discrepancies for possible over-pruning or indexing mistakes.
- If you refine the method after opening L, retain the first frozen result and document the follow-up separately. Disclose access to the list when reporting that follow-up.

## 7. What to hand back

- Source, build instructions, run command, environment, digests and a short argument for each rejection rule and for exhaustive traversal.
- Orbit census, per-representative counts at each stage, total survivors, any unresolved work, both set differences and the final inclusion result.
- Tests of ties, boundary orientations, colour swaps and symmetry stabilizers. Include a small matching example checked by brute force and a comparison test that detects a deliberately omitted survivor.
- A statement of scope. This checks assignment coverage only. It does not validate the subsequent geometric eliminations or establish the full theorem on its own.
