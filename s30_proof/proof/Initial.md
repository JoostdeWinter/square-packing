# Independent verification of the initial polygons

**Claim.** For every mark and each of the 64 closed orientation bins, the corresponding polygon in wlo2's *initial-64* contains every admissible centre assigned to that mark. Ties in the nearest-mark rule may be resolved arbitrarily.

Run with Python 3.9 or later, passing the same table used by the packing program. For example, from a directory containing the script and the data subdirectory, run

    python3 initial.py data/initial-64
    PASS polygons=2112 edges=47334 splits=312166 max_depth=6

The script reads only the table. It constructs its own geometric proof for every edge. It does not read *cert-64*, consult a stored search tree or use any third-party packages. The verified table's SHA-256 digest is

    55f320de1f4df00e8f85deaaad067c9ef65cccc5b9d520ad743a3bac59a01526

## Assignment and data

Here $U=6\,000\,000$ is the container side and $H=500\,000$ is the tile half-side. A centre $p$ has real coordinates in $[0,U]^2$. Reduce a tile's orientation by quarter turns so that $0\le\theta\le\pi/2$. Let $t=\tan(\theta/2)$. Bin $k$ is $[k/64,(k+1)/64]$ for $0\le k<64$. The four signed unit normals $F(t)$ are the successive quarter turns of

$$
u(t)=\frac{(1-t^2,2t)}{1+t^2}.
$$

At $t=j/m$, *frame* represents these by integer vectors with the positive common denominator $m^2+j^2$.

Assign each tile a mark $M$ minimizing $\max_{a\in F(t)} a\cdot(p-M)$ among all 33 marks. By the covering lemma this minimum is at most $H$. Thus $M$ is in the tile. The comparison uses every other mark as a competitor, whether occupied or vacant.

The parser checks the header and the full mark list in increasing column order, then by height. For each bin it skips four axis records and one auxiliary polygon after checking their structure and field ranges. It checks all 33 following centre polygons in order and requires the end of the file. The result concerns the centre polygons only.

## A starting region constructed from the geometry

Each wall requires a clearance of $H(\cos\theta+\sin\theta)$. Its minimum on the bin is at an endpoint by concavity. Start with the box obtained using that minimum distance from all four walls.

Let $n$ be any of the four integer normals at the midpoint in $t$. Write $v$ for the quarter turn of $u$. Since $M$ is in the tile,

$$
n\cdot(p-M)\le H\bigl(|n\cdot u(t)|+|n\cdot v(t)|\bigr).
$$

The right side equals $H\|n\|(\cos\delta+\sin\delta)$ for the absolute angular distance $\delta$ from the midpoint frame. Throughout the bin, $\delta\le 2/64<\pi/4$ because the derivative of $2\arctan t$ is at most two. The expression increases with $\delta$ in this range, so its maximum is attained at an endpoint. Clip the box by the four resulting inequalities. This constructs the polygon *base* using just the mark and the bin.

## Six closed alternatives from a competing mark

Choose another mark $Z$ and a fixed one of the four signed normals $a(t)$. Use the rule only if $a\cdot(Z-M)>0$ at both bin endpoints. At each endpoint, for each of the three other normals $b$, form the half-plane

$$
(a-b)\cdot p\ \le\ a\cdot M-b\cdot Z.
$$

Every admissible centre belongs to at least one of these six half-planes. Indeed, if all six fail then $b\cdot(p-Z)<a\cdot(p-M)$ for all three other normals at both endpoints. For $b=a$ the same strict inequality follows from the test on $Z-M$.

Every frame at an intermediate orientation is a nonnegative linear combination of the endpoint frames with the same coefficients for all four normals. For endpoint angles $\alpha<\beta$, these coefficients are $\sin(\beta-\theta)/\sin(\beta-\alpha)$ and $\sin(\theta-\alpha)/\sin(\beta-\alpha)$. At least one coefficient is positive. All four strict comparisons therefore hold at the actual angle, which makes $Z$ strictly nearer than $M$. This contradicts the assignment.

The implementation multiplies both sides of each half-plane by the corresponding positive endpoint denominator. The search omits competitors more than $4H$ away from $M$ to save work. Skipping a rule only enlarges the candidate set.

## Checking all polygon edges

The routine *edges* verifies that every directed edge of the listed polygon has every other vertex strictly on its left. This proves it is a strictly convex counterclockwise polygon and that the intersection of its edge half-planes equals its convex hull.

For each target edge, begin with the starting region. If all vertices of a current polygon satisfy the edge inequality, its whole convex hull satisfies it, including the case of an empty polygon. Otherwise, take a violating vertex and find a six-way rule excluding that vertex from all six alternatives. If none is found, the checker fails. If a rule is found, clip the current polygon by each alternative separately and check all six children. The disjunction just proved ensures that every admissible centre in the parent survives in at least one child. This proves the target inequality by induction on the resulting finite tree. The cache reuses the same six clipped polygons only for the same parent and violating vertex within a single mark and bin.

All clipping uses unbounded integers. A triple $(X,Y,W)$ with $W>0$ denotes $(X/W,Y/W)$. For the inequality $ax+by\le c$, its signed value is $aX+bY-cW$. Keep each vertex whose value is nonpositive. For consecutive vertices $P,Q$ whose values $r,s$ have strictly opposite signs, insert $|s|P+|r|Q$, divided by the common gcd of its three coordinates. This has positive last coordinate, lies on the segment and has signed value zero. Thus the usual convex polygon clipping operation is exact, retaining boundary points, segments and singleton intersections.

The run verified 47,334 edge inequalities, using 312,166 six-way splits. As negative controls, the checker rejected a changed mark, a small replacement triangle and a one-unit inward shift of the first polygon's left edge in the integer coordinate system.

## Using different bins

The verification above concerns the uniform 64-bin table. If a subsequent checker uses a different closed bin of positive width, it can take the convex hull of all table polygons whose intervals overlap the new bin in positive length. Those closed intervals cover the entire new bin, including its endpoints by one-sided limits within the bin. The hull therefore remains an outer enclosure. Any later cuts require their own justification.
