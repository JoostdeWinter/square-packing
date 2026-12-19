# Faster continuous coverage

The proof in [PROOF.md](PROOF.md) is the reference. This version uses the same thresholds, density grids, domain, 84 top-level angular intervals, exact total masses and rule for charging shortfalls. It adds one new way to certify a whole box of centers and angles. The certificate for a board still has to satisfy the strict inequality in Section 1 of the reference proof after recomputing the shortfalls.

## 1. Keep the rotation common to all cells

The old test credits area inside one polygon that works for an entire angular interval. This can underestimate the contribution of several cells at once. For example, rotating a tile can lower the area on one side while raising the area on another. An independent worst tilt for each cell loses this compensation.

Use the central projections $u,v$ and the rigorous angular enclosure $|\sin\delta|\le\eta$ from Section 2 of the reference proof. One parameter

$$
\lambda=\frac{1+\sin\delta/\eta}{2}\in[0,1]
$$

applies to every cell at that pose. The four signed pairs of projections are $(u,v),(-u,-v),(v,-u),(-v,u)$. For any pair $(h,j)$ the required inequality is $h\cos\delta+j\sin\delta\le1/2$. For $h\ge0$ it suffices to show $h+j\sin\delta\le1/2$. For $h<0$ the required inequality already holds in this routine because $\cos\delta>0$, $|j|\le 2\sqrt 2$ and $\eta\le1/200$.

Lengths are in units of $1/G$ for $G=2^{30}$. The central normal and $\eta$ times its perpendicular have both components rounded to the nearest multiple of $1/G$. The checker uses signed integer dot products $H,J$ in units of $1/G^2$. Both displacement coordinates must be bounded by $2G$ in magnitude. Each dot product has error at most $2G$ in these units. With $K=G^2/2-4G$ a sufficient condition is therefore

$$
H+(2\lambda-1)J\le K .
$$

For each face the routine takes extrema over the rectangle of all displacements of the inner cell from the center box. It first tries $\max H+\max |J|\le K$. If the number of unproved faces differs from one, it returns to the reference intersection calculation. For the one remaining face let $\ell\le J\le r$. Since

$$
(2\lambda-1)J\le -(1-\lambda)\ell+\lambda r,
$$

the half-plane $H\le K+\ell-\lambda(\ell+r)$ suffices. In the code the variables for $\ell,r$ are named *lo* and *hi*. The signed coefficient pair of $H$ is $(A,B)$.

## 2. Bound the intersection by an affine function

Take the corner of the cell minimizing the signed dot product. The slack there, denoted by $z$, is affine in the two normalized center coordinates $p,q\in[0,1]$ and $\lambda$. Its extrema $l,R$ over the whole parameter cube follow by adding the negative or positive increments separately. No assumption of independence is needed for a lower bound over this larger cube.

Write $w,h$ for the inner cell widths in lattice units and $X=|A|w$, $Y=|B|h$. Twice the area inside the cut is a function $F(z)$. It is zero up to zero and $2wh$ from $X+Y$ onward. For $AB\ne0$ the intermediate expression is

$$
F(z)=\frac{z^2-(z-X)_+^2-(z-Y)_+^2}{|AB|}.
$$

Let $m=\min(X,Y)$. The function is convex up to $m$, then linear until $\max(X,Y)$ and concave thereafter, including the final plateau. Thus it is concave on $[m,\infty)$.

* When $l\ge m$, the chord through the endpoint values lies below the function. This also covers a zero coefficient, which gives a linear ramp followed by a plateau.
* When $l<m$ and $AB\ne0$, choose any integer $t\in[0,m]$. The tangent $P(z)=t(2z-t)/|AB|$ lies below $F$ up to $m$, including $z<0$. Draw the line joining $P(l)$ and $\min(P(R),F(R))$. It is below $P$ up to $m$. If the interval extends past $m$, the line stays below $F$ there by concavity and the bounds at $m$ and $R$.
* Returning zero uses nonnegativity. A rejected candidate uses the reference bound instead. At a constant slack with positive area the reference calculation is also available.

The use of a square root in choosing $t$ is heuristic. The integer choice cannot exceed $m$. The endpoint inequalities are evaluated with integer arithmetic.

## 3. Round down, then add all cells

Units for the area are $1/M$ with $M=2^{48}$. Because $M/(2G^2)=2^{-13}$, both endpoint values of twice the area are scaled by $2^{-13-s}$ and floored, where $s$ is the shift from the reference translation routine. Call the results $b_0,b_1$. Flooring an intermediate numerator quotient and then dividing by another positive integer with a floor gives the same floor as dividing once. This includes negative values when the signed floor is used.

For $D=R-l>0$, a floating-point calculation proposes a nonnegative integer $k$ for the slope $k/M$. Choose the intercept at $l$ by the exact formula

$$
b=\min\{b_0,\ b_1-\lceil kD/M\rceil\}.
$$

So $b+k(z-l)/M$ is below the certified chord at both endpoints, hence throughout. Substitute the affine expression for $z$ and round the constant and each coefficient down separately. This preserves a lower bound because $p,q,\lambda$ are nonnegative. The result has four center corner values and one angular increment. The four corner values use the common bilinear weights $((1-p)(1-q),p(1-q),(1-p)q,pq)$. The reference square-root bounds for other cells work with the same weights and a zero angular increment.

Apply the reference nonnegative rounded weights. Their product with each possibly signed support is safe by the nonnegative true area argument of Section 3 of the reference proof. Sum the four corner columns and the angular column separately per translation. An overall lower bound is the minimum of the four corner totals plus the smaller of zero and the angular total, plus inherited whole-cell credit. Compare it to $2^{54}$ using a signed 128-bit intermediate. Every undecided region is subdivided or sent to the individual checker. Only the latter can register a shortfall.

## 4. Integer limits and coverage

The routine applies only to inner cells with widths at most $G$ and center boxes with widths at most $G/8$. The central normal has component sum in absolute value at most $\sqrt 2 G+1$ and largest component at least $G/2$. In the initial dot products the displacements are at most $2G$. Each angular term has magnitude at most $2\sqrt2\,G^2/200+2G$. Thus the span $D$ is below $G^2/4$ and $X+Y<1.42G^2$. After the constant cases have been removed $R>0$ and $l<X+Y$. All slack and doubled-slack expressions fit in signed 64 bits. Their products use 128 bits. If $AB\ne0$ then $t/|AB|\le G/\max(|A|,|B|)\le2$, so the signed tangent endpoint quotients also fit after the 13-bit or larger shift.

The proposed slope satisfies $0\le k<2^{61}$. Its products with the span or any increment fit in 128 bits. A further exact check requires $kD\le M(2B_0+1)$, where $B_0$ is the rounded-up shifted whole area used as the coefficient limit. Each of the four center values and the angular coefficient must have absolute value at most $B_0$. The reference per-translation budget check therefore suffices for each accumulated column separately. The final combination uses the wider type.

A mask of two 128-bit words covers up to 196 translations. The original upper limit was 121. Each slot still has its own mass and coverage decision. When a cell uses the new formula, its cache entry is marked invalid for the reference square-root calculation. Children can reuse a cached corner only at the same direction with valid values. The division rule uses different angle-to-space ratios for shallow, intermediate and steep directions. These choices affect work order. Every angular child and both spatial halves still have to be covered.

## 5. Implementation and checks

* Compare the two versions of translations.hpp and read fastsrc/affine.hpp. The other four C++ area files are byte-identical to their counterparts in src. The line checker is unchanged.
* The Python driver imports the original receipt parser, debit calculation and interval checks. It recomputes the original mass using the symmetry orbits, then forms the same C++ input with integers over the common denominators. Each density coefficient $c$ gives $\lfloor 2^{32} c/D_0\rfloor$ for the density denominator $D_0$. The regression test compares every generated input with the reference.
* Old visit counts guide scheduling only. Every root must be present once in a successful replay. On an undecided traversal or a nonpositive aggregate margin the driver can retry the whole board with the reference checker. A crash or malformed receipt cannot become a pass by omission.
* selftest.py tests the one-face bound against a separate rational polygon clipper at sampled poses. It also checks malformed receipts. These are regression tests. The proof of continuum coverage uses the inequalities above and the full replay.

