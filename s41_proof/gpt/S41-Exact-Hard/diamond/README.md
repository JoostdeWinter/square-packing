# The tilted central block

The three inputs in inputs are the three remaining comparisons with the turned mask 802080200. At side 6.92669309446881, all three are excluded. The numerical certificate uses only 15 tilted squares and boundary information. The code counts labels from zero in increasing order of the occupied partner marks. This is a separate numbering from the reference packing.

Run `bash replay.sh` to regenerate the four final domains from the preceding paired run and verify the four proofs. Run `python3 check.py` to check just the final inequalities over the saved domains. Neither command needs an optimizer. The arithmetic in check.py uses exact fractions. The preceding geometric reduction uses the same conservative polygon engine as the paired comparisons and has the same dependency on that engine.

## Reduction before the rational check

There is one partner per source mark on these three inputs. Keep each angle bin with its own convex polygon of possible centres. For a selected pivot, split the possible angles into consecutive groups, run the usual non-overlap propagation in each child, then combine the survivors. For every other square, at every bin, the convex hull of all surviving child polygons encloses every possible solution in that bin. A bin missing from all children can be dropped. A weak improvement can be ignored. If a hull exceeds the allowed vertex count, the code keeps the parent polygon or takes an enclosing rectangle. The same argument applies to the later position splits, whose two adjacent intervals share their integer threshold. Each parent has at most eight children and each polygon at most 16 vertices. The input of a hull has at most 128 points. This form of conditioning lets us use the restrictions on other squares without carrying every branch forward.

The fixed pivot lists and sweep counts are in replay.sh. Single labels denote angle pivots. Adding 100 or 200 selects a horizontal or vertical coordinate. The terminal 9120000 branch is split at bin boundary 33 of label 16 and both children are retained for proof. The file names 1 and 3 refer to the first and third comparisons. The numbers 5 and 6 are the two parts of the middle comparison.

## Chords

Put H = 6.92669309446881/2. For an angle θ let uθ = (cos θ,sin θ) and J be a positive quarter turn. We use the rational reference direction e = (63,16)/65 and its rotations. For a square of centre p with angular deviation α from e write t = tan α. For face k choose n = J^k e. The coordinate along n of the forward face at transverse coordinate s is

    D + h − t s,   D = (n+t Jn)·p,   h = sqrt(1+t²)/2.

This follows by dividing the actual face equation by cos α. The parallel slice at s traverses both opposite faces when |Jn·p−s| < (cos α−|sin α|)/2. The checker verifies this on every active angle polygon with endpoint bounds, since the right side is minimized at an endpoint. It also checks the normal centre separation exceeds 0.5. The midpoint shifts are individually below 0.225, so the two chords occur in the claimed order. Consequently each row with two square indices has the nonpositive left side

    D_i + h_i − t_i s + D_j + h_j + t_j s,

where the normal for j is −n. The transverse coordinate is recorded as an integer in millionths.

## Six boundary rows

For a fixed point w we use D + h − (n+t Jn)·w ≤ 0. It is enough to exhibit a point of another square that lies strictly within the transverse strip in the actual frame, on the positive side of the centre, with normal projection at most that of w. It cannot be interior to the first square because interiors are disjoint. The routine strip checks these conditions except for the comparison with w, proved below.

For the strip test, fix one bin of the other square and take a point on its boundary. Extremize centre projections over the stored vertices. The point offset rotates through that bin with second derivative of norm below one. Linear interpolation at the two endpoint angles therefore needs an allowance of at most (68/4096)²/8 < 0.000035. The angle table is checked. For the testing square the forward projections at both angle endpoints are positive. All intervening normals are positive combinations of those endpoints. The transverse projection decreases with this angle since its derivative is minus the forward projection. Thus checking its extremes at the two endpoints suffices.

### Endpoints 3, 10, 37 and 30

Apply a half turn in the latter two cases so the chains run to the right and top walls. Let m and l count the squares in the row and column starting from the endpoint. The anchor is w = (H−m,H−l). Take chords at offsets ±rₓ from the endpoint centre for the horizontal row, and ±rᵧ for the vertical column. The chain members, radii, full-chord and order tests are in contact. The centre gaps exceed 0.7 and the midpoint shifts are each less than 0.175. Counting chord lengths to the walls gives

    X ≤ H−m+1/2 − rₓ|t| − (sec α−1)/2,
    Y ≤ H−l+1/2 − rᵧ|t| − (sec α−1)/2,

where here α is the endpoint square’s angle from upright. For the lower left corner, use sec α−1 ≥ 1−cos α and |sin α| ≤ |t|. The projection in the direction (1,r) of its displacement from w is at most −M|t| with M = rₓ + r rᵧ − (1−r)/2. Here 0 < r < 1 is the actual slope of the testing square. We check M ≥ 0 at both endpoints. For 3 and 37 only, if the lower bin sine is at least 0.12 move the boundary point 0.04 up the left edge. The possible increase in projection is at most 0.04 max(0,r−0.12) ≤ 0.12M. This ensures the transverse condition even when the lower corner is near the end of the other face.

### Endpoints 28 and 12

For 12 apply a half turn. The anchor now has coordinates (−a,H−1), tested along (−r,1) with 0.25 < r < 0.5. We use the actual lower right corner. For an endpoint of angle β put c = cos β and b = sin β. If its centre x coordinate is at least x₀, the top wall gives the following upper bound on the corner projection relative to the anchor.

    1−c+min(b,0) − r(x₀+a+(c+b)/2).

Test both extrema of r and both bin endpoints. The function is convex in β within each bin. Its second derivative is (1+r/2)c + (r/2)b for b ≥ 0, and (1+r/2)c + (r/2−1)b otherwise. Both are positive by the bounds in cap. The bin table splits at zero. For 1 and 3 this proves the required anchor with a = 0.471.

For 5 and 6 take a = H−3. For small or negative slopes strengthen the lower bound on x using three horizontal chords through y = 2.642, verified in cap. The left edge at this level is at least 2−H. Hence

    x ≥ 2−H + 1/(2c) − (Y−2.642) tan β.

Here 0 < Y−2.642 < 0.324. For 0 ≤ t = tan β ≤ 0.084 the lower right corner has x coordinate at least −a + (c/2−0.324)t, since sec β+c ≥ 2. Its y coordinate is at most H−1 + t²/2. The checker compares r(c/2−0.324) with t/2 using extreme values. For negative β the lower right corner has x coordinate at least −a−|b|/2, and the loss of height at least |b|−(1−c) exceeds |b|/2 for c > 0.99. Larger slopes use the previous bin endpoint test.

## Rational contradiction

Each record in weights.json contains the first index, a second index (negative for an anchor), the face index, the transverse coordinate for a chord pair and a positive integer weight. Add the weighted nonpositive rows. For each square collect the result as

    A(X+tY) + B(Y−tX) + C t + F + W sqrt(1+t²)/2,

in the e, Je frame, with W ≥ 0. For a fixed polygon, the minimum over positions occurs at a vertex. For each vertex the only curved term has second derivative between zero and W/2. On the slope interval [p,q] the line between its endpoint values shifted down by W(q−p)²/16 is a lower bound. Thus take the minimum over both endpoints and all vertices, then over the retained bins. All endpoint rotations and slopes are rational by the half-angle formula. Sum these minima over the different squares. A positive result contradicts the required nonpositive sum. The reported margins are divided by the total row weight. They are margins of inequalities, not improvements in side length.
