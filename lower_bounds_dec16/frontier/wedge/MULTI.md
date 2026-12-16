# Repeated parallel strips

Use the [signed phase choice](PHASE_PERIOD.md) with the same profile at several parallel seams. Write x=d/S for the total signed displacement, with 0 < |x| ≤ 1/8, L=k+α and b for the wall depth. Choose the same knot in each central period. Take all positions c₁ < … < cₙ congruent to that knot modulo one and in [b+1,L−b−1]. There is at least one, since L ≥ 2b+3. Consecutive positions differ by one.

## The comparison

Make the horizontal changes in **decreasing** order of position. At every seam use signed displacement x/N, where N is the number of chosen positions, and set h=|x|/N. Each operation has exactly the old row data in the slab |u−cᵢ| ≤ 4/5 needed for its comparison. Indeed changes already made are entirely to the right of that slab, starting no earlier than cᵢ+1−h, and h≤1/8. Both end distances are still at least b+1. The left end is unchanged. The distance to the right end at the next seam increases by 1+x/N > 0. Thus the same two directed profiles apply, even when the intermediate board is asymmetric. The tile comparison in the strip lemma depends on values outside this slab only through the cancellation of unchanged or translated pieces. Apply the inequalities successively to carry the charge bound back to the original board.

Perform the vertical changes in the same order. Their transverse span is L+x. In their comparison slabs the horizontal operations preserved the uniform central density wherever both inward distances are at least b. Each horizontal replacement there acts on density u with M=m=u and g=0, since the vertical comparison slabs stay clear of both end profiles. Distances from the nearer wall in the outer bands were preserved by translation. The two vertical profiles therefore apply exactly as before. The separation, central reduction and endpoint coverage checks in the signed proof remain valid, since the total displacement is still bounded by 1/8.

## Mass and replay

For the selected phase and cap, let E have the signed meaning in [the mass calculation](SIGNED.md). Each horizontal operation contributes

$$
 (x/N)\big[(L-2b)u+2E\big].
$$

Each vertical operation similarly contributes (x/N)[(L+x−2b)u+2E]. Summing and applying the central reduction gives precisely the old signed mass formula, with the cap condition now applied to the smaller width h. The extra charge needed in each profile can decrease at the smaller cap.

The integer marker is 641 + 32i + s, where s is the zero-based period knot index and i indexes the cap numerator list 1, 2, 4, 8, 16, 32, 64, 128. Divide the numerator by 1024. The checker `multi.joined_mass(w,k,d,A)` recovers the number of strips, tests the total width and per-strip cap and recomputes the signed coefficient. Its input has the same units as the other joins. The search helper `multi.refine(w,table)` uses earlier phase choices for convenience. They are unnecessary in verification. This is a tightening of a supplied set of choices and carries no claim of optimality.
