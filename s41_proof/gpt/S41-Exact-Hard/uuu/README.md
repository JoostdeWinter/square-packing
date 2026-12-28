# Eliminating the UUU stratum

At side **6.92669309446881**, no packing has its 41 poses in the UUU
rectangles supplied here. In the consolidated paired run this excludes
**111 of 321 open branches**, leaving **210 in 70 orbits**. The exclusion
assumes the reduction to the input rectangles. It is independent of the
propagation arithmetic once those rectangles are given.

Run the consolidated check using standard Python 3.

    python3 paired.py /path/to/paired/result

It needs about three CPU seconds on the test machine. It verifies all
111 domains from the input run against the exact rational outer bounds in
bounds.json, using the symmetries and bijections in paired-map.csv. It
then verifies the geometric reduction and all 777 positive rational
combinations. No optimization software is required.

## Relationship to the earlier split runs

The earlier runs used separate files for narrow, cross-grid and twenty-mask
comparisons. The first certificate proves the combined bounds of 16 narrow
and 62 cross-grid branches. The second covers 34 additional branches from
the twenty-mask list. There are 112 distinct branches in covered.csv.
One earlier branch, joint81000840_1140040000_-1_1, is absent from the
consolidated run. Thus only 111 are counted there. All of these counts
overlap and must not be added.

To reproduce the earlier results independently, run

    python3 check.py
    python3 supplement.py

The second includes the first 78 branches and uses 34 further files under
domains/. The first and second runs here used about 1 and 2 CPU seconds
respectively. Both checkers use only integers and rational arithmetic.

To compare the copies of the input bounds to the earlier stage outputs,
give their directories to the optional source check in this order.

    python3 sources.py /path/to/narrow/package /path/to/orbit/checker /path/to/raise/twenty

This checks containment of each first-stage leaf rectangle in the supplied
UUU aggregate, the membership of the other 34 branches in the unresolved
list, the angle tables and the saved input files. It does not rerun
the preceding geometric search.

## Inputs and matching of labels

All labels below start at zero. The first input is the outer box obtained
by taking the coordinate-wise extremes across the UUU rows of narrow.csv
and orbit.csv. Both agree on label meanings. The pose intervals of
different squares may be independently enlarged in this way.

The second input enlarges the first by taking the additional extrema
of 34 more pose boxes. Each row of twenty-map.csv or paired-map.csv gives the branch name,
a symmetry number T, then the 41 mark numbers in local label order.
The program verifies that these form a bijection. Reflect x if T has
bit 4 set, then rotate the whole configuration counterclockwise by T
modulo 4 quarter turns. These symmetries preserve the container and the
packing problem. Relabelling does not assume uniqueness of a packing.

Coordinates are divided by 4,000,000. For k=192d+r, 0 ≤ r < 192,
the angle at cut k is dπ/2 + 2 atan(CUT[r]/4096). All endpoints
are included and angles may be translated by any multiple of π/2.
A reflection negates and reverses the actual angular endpoints. The
half-angle tangents are rational even when the bin table is asymmetric.
The letter U describes small tilts of labels 6, 27 and 7 in the first
two files. Only the numerical intervals enter the proof.

## Reduction to eight tilted squares and one scalar

Let H = 6.92669309446881 / 2. Use the centred container [−H,H]².
Let J be the positive quarter turn. For angle θ write uθ=(cos θ,sin θ).
The four directed side normals are J^k uθ, k=0,1,2,3.

For a pair i,j of non-overlapping unit squares, a separating axis
may be chosen along a side normal of either square. Along a directed
normal n from i to j this requires

    2 n · (p_j − p_i) ≥ 1 + |cos(θ_i − θ_j)| + |sin(θ_i − θ_j)|.

Here p denotes the true centre. The routine outside_axis checks
impossibility over whole intervals. For the other square the right side is
at least 2. When its angle stays on one side of the normal square's angle,
the minimum occurs at one of its angle endpoints. This follows by concavity
on either side of zero when the difference is less than π/2, as verified.
For the normal square, split its interval at the other endpoints as
necessary. For each centre-box extreme the inequality to disprove reduces
to a linear combination of sine, cosine and a constant. Multiplication by
1 + tan²(θ/2) makes it quadratic. The checker uses the endpoints and
any interior maximum, with no sampling.

For the following tilted pairs, the only possible separation is along
the indicated normal of i, or the corresponding opposite normal of j.

| i to j | k |
| --- | ---: |
| 26 to 28 | 2 |
| 28 to 29 | 1 |
| 29 to 30 | 1 |
| 30 to 32 | 1 |
| 32 to 34 | 1 |
| 34 to 38 | 1 |
| 38 to 36 | 1 |

The exception test for 34 and 38 is explained below. For the next six
pairs only the normal of i is possible. The last column gives a point P
that must be on or outside the corresponding face of i, with
X=H−1 and x the true horizontal centre coordinate of square 27.

| i | j | k | P |
| ---: | ---: | ---: | --- |
| 26 | 8 | 3 | (X,−X) |
| 26 | 14 | 0 | (X,H−5) |
| 29 | 6 | 2 | (4−H,−X) |
| 36 | 7 | 1 | (−X,X) |
| 26 | 27 | 1 | (x+1/2,H−5) |
| 29 | 27 | 0 | (x−1/2,H−5) |

It suffices for P to project at least as far along the chosen normal as
some material point of j. For 7 and 8 the listed P belongs to j. In fact
let h=(|cos θ|+|sin θ|)/2 be the world half-width of j. The centre
bounds and the walls put each coordinate of P within 1−h of the centre.
The largest coordinate in the square's frame is at most 2h(1−h) ≤ 1/2.

### Full chords in rows and columns

A line parallel to a coordinate axis at transverse distance strictly
below (cos θ−|sin θ|)/2 from a nearly upright square's centre cuts two
opposite faces. Its chord has length sec θ, at least 1, and its midpoint
offset along the line is at most the transverse distance times |tan θ|.
The stack checks verify these conditions. Chords have disjoint interiors.
If two adjacent full chords were in reverse order, their midpoints would
be reversed by at least 1. The endpoint bounds rule this out.

For 6, take the row 0,3,5,6 in increasing x at y=−2.8.
For 14, take the column 10,11,12,13,14 in decreasing y at x=2.8.
In the second case use coordinates (−y,−x) so the argument for the row
applies with the angle negated. Write N=4 or 5. The final right edge at
transverse position −2.8 reaches at least N−H. Let (A,B) be that square's
positive corner, with angle α, c=cos α, s=sin α and t=tan α. By the
wall bound and the straight line through the right edge,

    B ≥ −H + c + max(0,s),
    A ≥ N−H − t(B+2.8).

The direction from this square towards its tilted neighbour is a positive
multiple of (1,m), with m=tan θ29 or cot θ26 respectively. In this direction
the projection of (A,B) minus the projection of (N−H,1−H) is at least

    (m−t)(c−1+max(0,s)) − t(1−H+2.8).

For t≥0, use (c+s−1)/t = c(1−tan(α/2)) by continuity. For t<0 use
(1−c)/|t| = c tan(|α|/2). The inequalities in stack_tip bound the
expression below by zero in both cases. This proves the replacements
for 6 and 14.

For square 27 use the columns 15 through 18 followed by 27 at x+0.4,
and 19 through 22 followed by 27 at x−0.4. The two upper faces of
the chords in 27 must both lie at height at most H−4. Consequently its
centre height y obeys

    y ≤ H−4 − (sec α)/2 − 0.4 |tan α|.

For e=+1 or −1, compare the actual bottom corner of 27 to
P=(x+e/2,H−5). The separating normal from the tilted neighbour to 27
is proportional to (−e A,1), with A=tan θ26 or cot θ29. In that direction
the projection of the true corner less that of P is at most

    (A(1−cos α) + e(1−A) sin α)/2 − 0.4 |tan α|.

Here sec α+cos α ≥ 2 was used. The checker verifies
A |tan(α/2)| + |1−A| < 0.8 throughout the ranges. This proves the
two remaining replacements. Only x is still needed from square 27.

### The possible transverse separator for 34 and 38

For the first certificate, the additional candidate along the first
normal of 34 confines 38 to a small sub-box. Both 38 and 24 would then
contain (−0.454,1.575) strictly in their interiors. The bounds and
all eight strict face tests are verified in exception.

For the larger box, extra_exception considers both possible transverse
normals. It discards sub-boxes of 38 through the same quadratic tests
for 34 and 38. In each remaining box, all potential separating normals
between 24 and 38 are ruled out directly except the left normal of 24.
Consider the rightmost vertex (X',Y') of 38. At both heights 1.625
and 2, the row 11,16,20,24 from right to left has full chords.
The extended left face of 24 therefore has horizontal coordinate at
most H−4 − (sec α−1) at both heights, where α is its angle.

If tan α is nonpositive then Y' < 2 gives the bound H−4 at Y'.
Otherwise put δ=max(0,1.625−Y'). The possible extra horizontal reach
at Y' is at most

    δ tan α − (sec α−1) ≤ 1 − sqrt(1−δ²).

The last step is Cauchy's inequality. The verified lower bound on
X'−(H−4) is strictly larger than this reach. The vertex of 38 prevents
the remaining directed separator.

## Linear inequalities for the tilted chain

Choose e=(55/73,48/73) and write each tilted centre as P_i + u_i e +
v_i Je, where P_i is the current box midpoint. Let α_i denote the angle
relative to e and use eight variables per square

    t = tan α          h = (sec α−1)/2
    c = cos α−1        s = sin α
    U = u + t v        V = v − t u

The box endpoints give rational ranges for all of these. The model
includes the four McCormick product bounds for each of the identities

    U−u = t v         V−v = −t u
    s−t = t c         −c/2−h = c h

and for the first two relations expressed in the world axes. The upper
chord of h follows by convexity. Lower planes use
1+2h ≥ z(1+a t) with z²(1+a²) ≤ 1, verified using integer arithmetic.
The four corners of 28 must lie above the bottom wall. A nominal corner
w relative to the centre rotates to w + c w + s Jw. The six projection
conditions above are linear in the variables except for products of t
and x, which use upper McCormick bounds in the required direction.

For a chain pair i,j with reference normal n=J^k e put

    a = n · (P_j−P_i)         b = Jn · (P_j−P_i)
    Y_i = Jn · (p_i−P_i)      Y_j = Jn · (p_j−P_j)
    D_i = (n+t_i Jn) · (p_i−P_i)

and similarly for D_j using the same n. Each D is a signed U or V.
Define

    d = t_i−t_j
    F = D_i−D_j + 1 + h_i + h_j − a − b t_j.

Scaling a separating normal by its positive secant yields one of

    F ≤ d (b+Y_j) − (d sin α_j + |d| cos α_j)/2,
    F ≤ d Y_i + (d sin α_i − |d| cos α_i)/2.

These are precisely the two allowed normals. The checker takes upper
bounds on the two coefficients of d for d≥0, and lower bounds for d≤0.
Let C be the larger upper bound and Z the smaller lower bound.
If C≤Z then both F≤C d and F≤Z d hold. Otherwise the piecewise upper
bound is convex and the chord across the allowed interval of d is a
linear upper bound. This step keeps the information from both possible
separating normals without splitting on the order of the angles.

## Exact combinations and reproduction

Each model row is an affine form constrained to be nonpositive.
The certificate uses positive integer weights on selected rows. To prove
a new bound, add the inequality asserting its violation, scaled by 10¹¹.
The resulting affine sum has a strictly positive lower bound over the
current box. Bound refinements in a single step all use the same old
box. The last sum needs no extra inequality. Its positive lower bound is
the contradiction. The margins printed by the programs are margins of
the weighted forms, with no direct interpretation as container lengths.

The first proof uses 257 positive combinations. For the enlarged input
split the half-angle tangent of 38 at 0.32 and 0.40, keeping both
endpoints in both adjacent intervals. The three certificates use 379,
145 and 253 combinations respectively. These are three intervals for
the entire enlarged input, independent of the number of source branches.

The optional generator scripts take a single-threaded HiGHS shared
library through ctypes. Set HIGHS_LIB to the library path if needed.
They write candidate files in the working directory. Numeric optimization
chooses the multipliers. The checkers above reconstruct and test all
inequalities using exact arithmetic without HiGHS.

    python3 generate/find.py
    python3 generate/extra.py
