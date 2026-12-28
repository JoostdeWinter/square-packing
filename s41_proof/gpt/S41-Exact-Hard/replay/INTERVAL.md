# Checking the twelve SQT1 trees by interval arithmetic

The input format and tree instructions come from the supplied solver. The verifier for the geometric boxes and their nonnegative multipliers is a new implementation in bounds.h. The paired replay and the two supplementary trees use identical copies. The verifier uses no optimizer. It never credits a Q step, rejects envelope multipliers in the contraction routine, and takes the upper endpoint of the allowed side to be the binary64 value nearest 6.92669309446881. The construction proof compares the exact root with that binary number.

## Arithmetic and boxes

Build for IEEE binary64 with correctly rounded basic operations, square root, round to nearest, gradual underflow, no reassociation and contraction turned off. The interval routines round each bound outward with nextafter. All interval endpoints must be finite. Integer multipliers are checked against 10100000000 and therefore have exact double conversions. Every edge point is a true point of a unit square, including when its tangential coordinate is a binary approximation to a decimal number. Only corners need the exact offsets ±1/2.

For the rational cut parameter t, let \(x=t/(1+\sqrt{1+t^2})\). The angle is \(4\arctan x\). Here \(t^2\) and \(1+t^2\) are exact binary fractions before the square root. The argument x is below 0.415, so after odd degree 39 the omitted term in arctangent has magnitude below \(0.415^{41}/41<10^{-16}\). For the quarter turn we use the binary interval with endpoints 1.5707963267948965 and 1.5707963267948968. The ancillary script constants.py proves this bracketing using Machin's identity.

Each square receives a box in x, y and a real, unwrapped angle. To initialize its angle, remove the largest gap between occupied bins and verify that the remaining arc covers all of them. Allow angles to differ by quarter turns. To obtain sine and cosine at an angle centre, subtract an integer multiple of a quarter turn, check the reduced argument is within 0.8, and use Taylor polynomials through degree 20 for cosine and 21 for sine. Each remainder has magnitude less than \(10^{-20}\). The code forms an interval for each new centre direction afresh. Recentring a box uses an arbitrary binary midpoint and an outward upper bound on the larger distance to the two interval ends.

For intersections of angular boxes, the sum of radii is below 0.701 and the chosen difference of centres has magnitude at most 0.80. All other differences exceed 0.77 in magnitude. For discarding a bin, the analogous bounds are 0.60 and 0.90. A more distant translate is therefore irrelevant in either operation. The tests relax when they cannot make this check. Cutting a continuous angular box into two is done at an arbitrary common point, with both children covering that point. The atan2 call only proposes this point. It plays no role in an enclosure. Constraints on which normal can separate a pair use the fixed labelling of the parent box. Intersection with the polygon ranges preserves this frame.

## Linear and quadratic rows

At the centre of a box take n to be one of square a's outward unit normals, J a positive quarter turn, d the vector of centres from a to b, and w the vector from the centre of b to one point of b. Let the unknown centre displacement difference be z and let the angle changes be \(\alpha,\beta\). Set \(\delta=\beta-\alpha\). For that point of b to be at or beyond this face of a is precisely
\[
 (n\cdot(d+z))\cos\alpha+(Jn\cdot(d+z))\sin\alpha+
 (n\cdot w)\cos\delta+(n\cdot Jw)\sin\delta-1/2\ \ge 0.
\]
At least one face works, by disjoint interiors. If an alternative face has a strictly negative upper bound we remove it. A row is used when all three alternatives fail. Another sufficient condition for a corner row is that the indicated face is the only remaining separating axis of the pair. For the latter test we can remove a candidate axis when even one corner fails. A D split partitions the allowed set of directed normals into two complementary subsets, before any such removal.

Write \(A,B\) for the angle radii and \(D=A+B\). Let \(P,T\) bound the magnitudes of \(n\cdot z,Jn\cdot z\) using the coordinate radii. Form.possible keeps constant and linear terms and uses the following upper bound on the rest,
\[
 \tfrac12 A^2(\max(0,-n\cdot d)+P)+\tfrac16 A^3|Jn\cdot d|+AT
 +\tfrac12 D^2\max(0,-n\cdot w)+\tfrac16 D^3|n\cdot Jw|.
\]
For a multiplier row keep terms up to degree two, moving all nonconstant terms to the left with negative sign. Form.rhs adds the following upper bound to the constant,
\[
 \tfrac12 A^2 P+\tfrac16 A^3(|Jn\cdot d|+T)
 +\tfrac1{24} A^4(|n\cdot d|+P)+
 \tfrac16 D^3|n\cdot Jw|+\tfrac1{24}D^4 |n\cdot w|.
\]
These follow by Taylor's theorem and \(|\sin u|\le |u|,\ 0\le 1-\cos u\le u^2/2\). The wall version uses the appropriate signed coordinate of a corner, expanded through degree two with the same cubic and quartic remainders for its two rotating components.

## Certifying a contraction

Sum the rows with the supplied positive weights. Merge repeated products, including pairs of angles generated in opposite orders. Write the resulting inequality as
\[
 Gv+\sum_{a,j} Z_{aj}\alpha_a v_j\le R.
\]
With component magnitudes bounded by \(h_j\), an upper bound on the negative of the left side is
\[
 T=\sum_j |G_j|h_j+\sum_{a,j}|Z_{aj}|A_a h_j,
\]
where for squares replace \(|Z_{aj}|\) by \(\max(0,-Z_{aj})\). A strictly negative upper bound for \(R+T\) suffices for exclusion. Otherwise, for each linear coefficient of verified sign, subtract from T the same stored upper contribution previously added for that coefficient. Divide the resulting right bound by \(|G_j|\), with interval division. This bounds the signed coordinate from above. Each accepted update follows separately from the original box and is rounded outward. A failed row or a skipped update makes no inference.

In the 40010440 tree, the different interval computations led to a surviving child at node 187, side 0. The supplied tree had no child there. The routine retryLeaf now applies fresh propagation, intersection and, if needed, further checked rows. An unresolved child still fails the replay. The successful run required no additional search. The other ten small paired trees and the 4005080 tree passed directly.
