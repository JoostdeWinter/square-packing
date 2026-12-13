# Independent check of the 8,400 assignments for s(20) = 5

## Purpose

A proposed proof that twenty unit squares do not fit in a square of side less than five reduces the problem to a finite list L of 8,400 labelled assignments. Your task is to check that, after the symmetry reduction in section 4, every assignment arising from a hypothetical packing is represented in L. Build a set L′ that provably contains all such assignments, then test whether L′ ⊆ L. You need not recover exactly 8,400 rows or decide which survivors are geometrically realizable.

Start in a fresh environment with this document alone. Record any prior exposure to the submission or its checkers. If you have already seen the implementation, describe the result as a source-informed check. Do not read the code or data of the submission (the folder `s20_proof` in JoostdeWinter/square-packing). The only file of the submission you may open is the list L itself, and only after freezing the calculation in step 6. Avoid indexing or cloning the repository into the working environment.

Use exact integer or rational arithmetic for every decision. Floating point may guide a search, but it may never decide that something is impossible.

## 1. Setting

Assume twenty closed unit squares ("tiles") with arbitrary rotations lie in a square board of side S < 5 with disjoint interiors. Scale the board to side five and shrink each tile about its centre back to unit side. The tiles then lie in the board [0,5]² with positive clearance between any two tiles and between each tile and the walls. Everything below uses only this strict separation.

## 2. Marks

Red marks: rows at y = 0.9, 1.7, 2.5, 3.3, 4.1. The first, third and fifth rows have x = 1, 2, 3, 4. The second and fourth rows have x = 0.5, 1.5, 2.5, 3.5, 4.5. That gives 22 points. Sort them by x, then by y, and number them 0–21.

Blue mark i is the image of red mark i under (x, y) ↦ (5 − y, x). The blue set is the red set turned a quarter turn about the board centre.

## 3. Labels (premises you may use)

The following facts are proved elsewhere in the submission and are not part of this check.

1. Every tile contains at least one red mark and at least one blue mark.
2. For each colour, assign to each tile the mark of that colour that is closest to the tile centre in the infinity norm of the tile's own frame (the maximum of the absolute components of the displacement along the tile’s two axes). Ties may be broken in any way. The assigned mark lies in the tile.
3. Because tiles have positive clearance, two tiles never share an assigned mark. So each colour has exactly 20 assigned marks and 2 unassigned ones.

An assignment is therefore a red mask a (20 of 22 red marks), a blue mask b (20 of 22 blue marks), and a bijection between the selected red and selected blue marks (red mark ↔ blue mark of the same tile).

Facts that a sound filter may use for a tile with assigned red mark p and blue mark q:

- the tile is a closed unit square inside [0,5]² (you may relax "strictly inside" to "inside");
- p and q lie in the tile;
- no red mark is strictly closer to the centre than p, and no blue mark is strictly closer than q, in the tile-frame infinity norm;
- no other selected mark of either colour lies in the tile, because it belongs to another tile and tiles are disjoint (you may relax this to "not in the open interior");
- two different tiles have disjoint interiors.

A tile's orientation matters only modulo a quarter turn.

## 4. Masks and symmetry

There are C(22,2)² = 53,361 ordered mask pairs (a, b). Encode a mask as an integer with bit i set when mark i is selected.

The eight isometries of the board [0,5]² map the 44 marks onto themselves. Some keep the colours and some swap them. Under an isometry g, the image of (a, b) is formed by mapping the selected marks: if g keeps colours, the new red mask is the image of a and the new blue mask the image of b; if g swaps colours, the new red mask is the image of b and the new blue mask the image of a.

Partition the 53,361 pairs into orbits and take as representative the pair that is lexicographically smallest as an integer pair (a, b). Expected: 6,787 orbits, with 3 of size 1, 11 of size 2, 212 of size 4 and 6,561 of size 8. Construct the action yourself from the coordinates and check that it is a group.

When transporting an assignment, apply the same isometry to all 20 pairs. For a colour swap, reverse the two images within each pair so red comes first. Sort the transformed pairs by red index. Distances in the transformed tile frame and ties are preserved. Every packing can therefore be moved to a representative mask pair.

Enumerate all surviving bijections for that representative. Do not silently identify different bijections under symmetries fixing the representative mask pair. If you use those symmetries for speed, expand the surviving orbits before the set comparison.

## 5. The filter

For each representative (a, b), retain a superset of the bijections that could occur, including all admissible tie choices. Design the method yourself. The one requirement is soundness: an assignment may be discarded only if no configuration satisfying section 3 produces it. Keep every unresolved region or flag the run incomplete. Include all boundary orientations, including the shared endpoints of adjacent bins. A timeout, resource limit or numerical failure cannot justify a rejection.

A natural approach:

1. For each pair (red mark i, blue mark j) and each orientation, bound the set of tile centres that satisfy the single-tile facts of section 3. Remove the pair if this set is empty for every orientation. Rotation angles form a continuum, so cover [0, π/2) with closed intervals and use bounds valid over each whole interval.
2. Remove pairs that cannot be part of any perfect matching.
3. Enumerate all perfect matchings of the remaining bipartite graph.
4. Optionally, discard matchings in which two tiles would be forced to overlap.

The pure distance condition |p − q| ≤ √2 is sound by itself, but it leaves 41,119,361,500 bijections over the 6,787 classes. This count is a diagnostic only. Stronger geometric tests or a compact exhaustive search are advisable.

## 6. Output and comparison

Write your result as one line per surviving assignment:

`a_b j0 j1 … j19`

where a and b are the decimal masks of the representative, and jk is the blue mark index paired with the k-th selected red mark in increasing index order. Call this set L′.

Before consulting L, freeze the source, dependencies, exact run command, logs and L′. Record SHA-256 digests and the per-representative counts, including those with no survivors. If saving all rows is impractical, freeze an exact, exhaustively traversable representation and its deterministic comparison procedure. Mark incomplete runs explicitly.

Only after that freeze, retrieve the [assignment file at commit a01a436](https://github.com/JoostdeWinter/square-packing/blob/a01a436750ce728bb87e968eb0d0ee1996b48a68/s20_w1_review/v3/assignments.txt). Record its digest. Strip only its final comparison label. Parse both lists as integer tuples. For each row check the mask range, 20 set bits per mask, representative status, and 20 distinct blue indices whose set is precisely the blue mask. Report duplicates before deduplication. Expect 8,400 unique rows over 3,177 distinct mask pairs in L. Investigate any input mismatch before interpreting the result.

Let A denote the assignments genuinely possible under the stated premises after reduction to representative masks. The filter must establish A ⊆ L′.

- Count a row of L′ as covered when it lies in L, or when it is the image of a row of L under a symmetry that fixes its mask pair. Such an image describes the same packing after that symmetry, so it needs no separate elimination. L is not closed under these symmetries: in 9 cases L contains a row but not its image.
- If every row of L′ is covered, then A is covered. This establishes coverage conditional on the premises and the soundness of the implementation.
- If L′ contains rows that are not covered, report the comparison as inconclusive. Such a row may survive because of a looser approximation. It is not evidence by itself of a feasible packing or an error in the original enumeration. Check conventions and attempt further certified exclusions for these rows.
- Report L ∖ L′ as well. If the new exclusions are sound, these rows do not undermine coverage. Audit unexpected discrepancies for possible over-pruning or indexing mistakes.
- If you refine the method after opening L, retain the first frozen result and document the follow-up separately.

## 7. What to hand back

- Source, build instructions, run command, environment, digests and a short argument for each rejection rule and for exhaustive traversal.
- Orbit census, per-representative counts at each stage, total survivors, any unresolved work, both set differences and the final inclusion result.
- Tests of ties, boundary orientations, colour swaps and symmetry stabilizers. Include a small matching example checked by brute force and a comparison test that detects a deliberately omitted survivor.
- A statement of scope. This checks assignment coverage only. It does not validate the subsequent geometric eliminations or establish the full theorem on its own.
