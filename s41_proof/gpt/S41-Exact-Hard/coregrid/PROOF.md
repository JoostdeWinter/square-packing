# The tilted contacts and exclusion of option B

Take the labelled enclosure in `united/E.remain` as a hypothesis. We work on a centred board of half-side \(H=6.92669309446881/2\), using this decimal as an exact rational upper bound. This step proves necessary contact inequalities for the fifteen tilted squares, including two vertex inequalities, and eliminates one of the two options at the 38–24 contact. At the end of this stage the remaining cases are AA and AB.

Run `python3 -B coregrid/check.py` from the result directory. The script reads `united/E.remain`, `grid_192_48.h` and `coregrid/B.json`. It uses integer and rational arithmetic for all proof tests. Files with the extension `.remain` have records of four little-endian 32-bit integers giving the label, angle bin, vertex count and a copy of the label. Two arrays of binary32 values hold integral x and y coordinates in units of \(1/4{,}000{,}000\). For each bin the centre belongs to the convex hull of these vertices. If \(u\) is an angle cut in the header, the corresponding boundary angle is \(2\arctan(u/4096)\). Both endpoints of each interval are included.

## Fixed constraints

Write \(P_i\) for the centre of square i and \(e_i=(\cos\theta_i,\sin\theta_i)\) for its first normal. Let \(J(x,y)=(-y,x)\). A point constraint C with indices \((i,k)\) is

\[
 (J^k e_i)\cdot (P_i-T)+\tfrac12\le0 .
\]

The wall constraint W with these indices is

\[
 (J^k(1,0))\cdot P_i+\tfrac12(\cos\theta_i+\sin\theta_i)\le L .
\]

The tilted angles are in the first quadrant. The half-width term in W therefore applies to every signed board direction. The deductions in `CAPS.md` give the following table, supplemented by three ordinary board walls.

| Type | Indices | Target \(T\) or limit \(L\) | Scope |
|---|---|---|---|
| C | 26, 3 | \((H-1,1-H)\) | Both options |
| C | 26, 0 | \((H-1,H-5)\) | Both options |
| C | 30, 0 | \((H-3,H-4)\) | Both options |
| C | 36, 0 | \((H-5,H-1)\) | Both options |
| W | 27, 1 | \(H-4\) | Both options |
| W | 31, 3 | \(H-1\) | Both options |
| W | 28, 3 and 37, 2 and 40, 2 | \(H\) | Both options |
| C | 38, 0 | \((H-4,H-2)\) | Option A |
| W | 38, 0 | \(H-4\) | Option B |

At least one option holds. The first letter of a case records the option used for 38. Only for option B can we now discard every bin of 38 outside 86–91, as shown by `caps.possible_B`.

These C and W inequalities become weaker when H increases. For each C row the derivative of \((J^k e_i)\cdot T\) with respect to H is \(\cos\theta_i+\sin\theta_i>0\), and each W limit has derivative 1. The proof in `CAPS.md` applies throughout its stated range. In particular exclusion of B at the rational upper endpoint excludes B at any smaller half-side in that range. The corresponding A inequality then holds at the smaller half-side itself.

## Allowed separating normals

Disjoint interiors imply separation along a face normal of either square. This follows by considering the Minkowski difference, whose edges are parallel to original edges. For each of the 25 triples \((i,j,k)\) in `PAIRS`, the only possible directed separating face normals from i to j are \(J^k e_i\) and \(J^k e_j\). For 29 and 31 there are two sets of possible face normals. The second case letter A allows \(k=2\) and B allows \(k=1\). If both work, either choice suffices. These statements hold on the entire initial enclosure.

To see why `fine_axis` certifies the exclusions, a proposed unit normal \(u=J^k e_i\) must satisfy

\[
 2u\cdot(P_j-P_i)\ge1+|\cos(\theta_i-\theta_j)|+|\sin(\theta_i-\theta_j)|.
\]

For overlapping angle intervals, weaken the right side to 2. For disjoint intervals, cosine is positive and sine has fixed sign. For fixed \(u\) the two absolute terms sum to a positive concave function of \(\theta_j\), so replacing the angle of j by one of its endpoints can only ease separation. For each such choice the sum is linear in \(u\) throughout the bin of i. Moving it to the left gives a linear expression in \(u\) bounded below by 1.

A unit vector in a bin of width \(w\) is a nonnegative linear combination of its two boundary vectors with coefficient sum at most \(1/\cos(w/2)\), by projecting onto the bisector. Here \(w\le68/4096\) and \(\cos(w/2)\ge 1-(34/4096)^2/2>.9999\). A feasible linear expression would therefore attain at least .9999 at a boundary, or twice that in the overlap test. The script checks strict failure for both endpoints after maximizing over both centre polygons. It also checks the reversed pair with opposite directions.

## Facing edges

Fix \(e=(4/5,3/5)\). Define \(\alpha_i=\theta_i-\arg e\), \(t_i=\tan\alpha_i\) and \(h_i=\sqrt{1+t_i^2}/2\). The script checks \(|t_i|\le.29\) at the endpoints and \(\cos\alpha_i>0\). These bounds hold throughout each bin. For a triple \((i,j,k)\) let \(n=J^k e\), \(v=Jn\), and set

\[
 D_i=(n+t_i v)\cdot P_i,\quad Y_i=v\cdot P_i,
 \qquad d=t_i-t_j,\quad F=D_i-D_j+h_i+h_j.
\]

The edge facing j on square i has equation \(n\cdot X+t_i v\cdot X=D_i+h_i\). The opposite edge on j has equation \(n\cdot X+t_j v\cdot X=D_j-h_j\). The transverse endpoint positions, with the smaller one listed first, are

\[
 b_i,u_i=Y_i+\tfrac12\sin\alpha_i\mp\tfrac12\cos\alpha_i,\qquad
 b_j,u_j=Y_j-\tfrac12\sin\alpha_j\mp\tfrac12\cos\alpha_j.
\]

For a separator normal to the edge of i, both endpoints on j lie beyond or on this edge's supporting line. Substitution gives \(F\le d b_j\) and \(F\le d u_j\). For a separator normal to the edge of j the same bounds hold using \(b_i,u_i\).

The function `Pose.projection` computes maxima of b and minima of u using polygon vertices and angular endpoints. Indeed \(\cos\alpha\pm\sin\alpha\) are both positive and monotone on this range, since \(|\tan\alpha|<1\). The same endpoint test gives the minimum of b used in `corners`. All the endpoint sines and cosines are rational by the half-angle formula.

### Two vertex inequalities on the initial enclosure

For \((i,j)=(34,39)\) and \((35,40)\), take \(k=1\). Vertex 1 of j is

\[
 W=P_j+(e_j-Je_j)/2 .
\]

It has transverse coordinate \(b_j\). The script checks \(\max b_i<\min b_j\) and \(\max b_j<\min u_i\) on the initial enclosure. For the two pairs the respective differences in millionths exceed 209339 and 481577, then 195909 and 476707. Thus there is a point Q on the actual upper edge of i with \(v\cdot Q=v\cdot W\). If i supplies the separator, W is already beyond or on that edge. If j supplies it, \((n+t_jv)\cdot Q\le(n+t_jv)\cdot W\), since Q is in i and W belongs to the lower face of j. In either case

\[
 (Je_i)\cdot(W-P_i)\ge\tfrac12 .
\]

This is an inequality in the original coordinates and is independent of the choice of common frame. It applies before any further narrowing.

## Linear bounds for the B certificates

Let \(C=\max(\sup b_i,\sup b_j)\), \(R=\min(\inf u_i,\inf u_j)\). The separator argument gives

\[
 F\le\begin{cases} Cd& d\ge0,\\ Rd& d\le0.\end{cases}
\]

The routine `upper` returns a linear upper bound \(s d+b\). A known sign selects the corresponding line. For \(C\le R\), either line also works on the full interval. Otherwise the piecewise-linear function is convex and the chord over the interval for d suffices. An F row is \(F-sd-b\le0\). A C row in these coordinates reads \(D_i+h_i-(n+t_i v)\cdot T\le0\).

Each row of `B.json` contains a positive integer weight, a type, then indices. F rows additionally use a final bit selecting one of the two lines where both apply. In each case `certificate` accepts only the permitted contacts, combines their left sides and minimizes separately over each square's enclosing polygons and angle intervals. Its seven coefficients for each square correspond in order to \((e+t_i Je)\cdot P_i\), \((Je-t_i e)\cdot P_i\), \(t_i\), \(h_i\), the two centre coordinates, and the W half-width.

At fixed centre the F and C terms are affine in t apart from nonnegative multiples of \(h(t)=\sqrt{1+t^2}/2\). Its second derivative is at most \(1/2\), so a lower bound is the chord minus the squared t-interval length divided by 16. The W half-width equals \((7+t)/(10\sqrt{1+t^2})\), with second derivative \((14t^2-3t-7)/(10(1+t^2)^{5/2})<0\) on this range. Its chord is a lower bound. After these estimates, minimization in t reduces to endpoints. At each endpoint the dependence on the centre is affine, so taking the minimum over vertices is valid.

Each feasible packing would make the weighted sum nonpositive. Dividing the computed lower bounds by total weight gives **more than 108331 billionths for BA and 24978 billionths for BB**. These strict positive margins exclude option B. No assumption on contact 36–7 enters these certificates.

## Optional regeneration

`python3 -B coregrid/generate.py` uses NumPy and SciPy to solve two linear programs for the multipliers. Each program maximizes a sum of lower bounds, one per square, over nonnegative weights of total one. A lower bound must hold at every angle endpoint and polygon vertex for its square. The script rounds the weights to integers, checks them using `certificate` and writes `B-new.json` in the current directory. Different solver versions can return different valid weights. The exact checker needs only Python 3.9 or later and its standard library.
