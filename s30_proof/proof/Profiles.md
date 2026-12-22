# Separating slopes on both sides of a tile

The files `sight.cc` and `affast.h` extend the ordinary zero-margin search in `plus.cc`. Each search still needs the starting geometry and propagation proofs in the supplied background notes. This note proves the additional tests. They apply to any orientations, including the two choices of longitudinal side normal on a diagonal tile.

The main calculation keeps one continuous piecewise linear lower bound on each tile's outgoing support, in each of four reading directions. Two such bounds can exclude a separating direction of a pair. They can also narrow both coordinates of a centre in a given angular bin. The test for slopes of opposite signs retains the product of their magnitudes. This avoids assigning a whole sign-change penalty to either individual slope.

## 1. A width inequality

Write lengths in ordinary units for this section. Put
$$
 h(z)=\sqrt{1+z^2},\quad F(z)=h(z)-1,\quad K=1-F(z),\quad
 H(z,p)=\frac{1+zp+|z-p|}{h(z)}.
$$
Here $(1,z)$ is the near-longitudinal side normal of the tile. The width in the unnormalized direction $(1,p)$ is $H(z,p)$. For $|z|,|p|,|q|\le1$ let $C=H(z,p)+H(z,q)-2$. Then
$$
 C\ \ge\ K|p-q|+
 \begin{cases}
  2F(\min(|p|,|q|)), & pq\ge0,\\
  pq, & pq<0.
 \end{cases} \tag{1}
$$
In addition, if all three absolute slopes are bounded by $e\le .620$, one can add
$$
 B(e)\,\operatorname{dist}(z,[\min(p,q),\max(p,q)]),
 \qquad B(e)=\frac{1-e}{(1+e^2)^2}
 \tag{2}
$$
to the right side.

For the proof put $T=(1-z)/h(z)$ and $W=(1+z)/h(z)$. Expanding gives
$$
 H(z,p)=h(z)+T(z-p)_++W(p-z)_+.
$$
For $z\ge0$, $W\ge1$, and $T-K=(F(z)^2-z)/h(z)\ge-z/h(z)$. Also $H(z,p)\ge h(p)$ by the inscribed disk. Under the extra bound $e\le .620$ one has
$$
 H(z,p)\ge h(p)+B(e)|z-p|.
$$
Indeed, let $A=\arctan e$ and $\delta=|\arctan z-\arctan p|$. The angular excess $\cos\delta+\sin\delta-1$ is concave on $[0,2A]$. Its value at $2A$ is $2e(1-e)/(1+e^2)$. Use the chord from zero, $A\le e$, $\delta\ge |z-p|/(1+e^2)$ and $H(z,p)=h(p)(\cos\delta+\sin\delta)$. The case $e=0$ is immediate.

### Equal signs

Exchange $p,q$ and negate the three slopes as needed so $0\le p\le q$. First prove (1) without (2). For fixed $z,q$ the difference between the two sides is concave in $p$ on each interval cut out by $z$. Its minimum occurs at $p=0,q$ or $z$. At $p=q$ use $H(z,p)\ge h(p)$. At $p=z$ use $W\ge1$. For $p=0$ and $z\ge0$ the difference is piecewise linear in $q$, nondecreasing past $z$, with the checks at $q=0,z$ given by nonnegative width excess and
$$
 2F(z)+(T-K)z\ge 2F(z)-z^2/h(z)\ge0.
$$
For $p=0,z=-x<0$, the difference is affine in $q$. At zero use the disk. At one the assertion becomes $x+x^2\ge4F(x)$, since $H(-x,0)+H(-x,1)=(3+x)/h(x)$. This follows from $4F(x)\le2x^2$ and $x\le1$.

For (2) assume now the additional bound on $e$. If $z\in[p,q]$ there is nothing to add. If $z\ge q$, use the stronger disk inequality on $H(z,q)$. We have $H(z,p)\ge H(q,p)$ because the angular difference increases within $[0,\pi/4]$. Apply (1) at tile slope $q$ and use $1-F(q)\ge K$. For $0\le z\le p$, use the stronger disk inequality on $H(z,p)$ and $H(z,q)\ge H(p,q)\ge h(p)+q-p$.

Finally take $z=-x<0$. Use the stronger disk inequality on $H(z,p)$. It suffices that $H(z,q)\ge h(p)+K(q-p)$. The function $h(p)-Kp$ is nonincreasing up to $e$ since $K\ge1-e^2/2>e$. Thus it is enough to show $H(z,q)\ge1+Kq$. The constant part of $H(-x,q)-1$ is $(x-F(x))/h(x)\ge(1-e/2)x/h(x)$ and the coefficient of $q$ is at least $K-x/h(x)$. Now use $q\le e<1-e/2$.

### Opposite signs

By symmetry take $z\ge0$, $p=-a$, $q=b$ with $a,b\ge0$. If $b\ge z$, the assertion at $a=0$ is the equal-sign case. The left side increases with $a$ at rate $T\ge K-z\ge K-b$, at least the rate of the right side. The distance in (2) vanishes. For $0\le b\le z$, hold $z,a$ fixed and interpolate in $b$. Both sides are affine, including the distance $z-b$ if (2) applies. At $b=0$ the equal-sign case applies, and $b=z$ was just proved. This proves both formulas.

## 2. What is propagated

Use tick coordinates, $D=10^6$ ticks per unit and $U=6D$. Choose one longitudinal coordinate $x$ and denote the transverse coordinate by $y$. Interchanging coordinates negates the tile slope. For a backward reading replace $(x,y)$ by $(U-x,U-y)$, leaving slopes unchanged. Let $v=y-U/2$. For tile $i$ define
$$
 A_i(q)=2(x_i+q v_i)+D H(z_i,q).
$$
A strict forward separation from $j$ to $i$ on $(1,p)$ requires
$$
 2(x_i+p v_i)> A_j(p)+D H(z_i,p).
$$
Consequently
$$
 A_i(q)> A_j(p)+D(2+C)+2(q-p)v_i. \tag{3}
$$
A wall acts as a predecessor with $p=0$ and $A_j(0)=2g$, where $g$ is the margin in ticks. A weak inequality there suffices. The strict packing is inside the walls, as in the scaling argument of the background proof.

Use the centred-chord bounds of section 9 of that proof on each axis. These give $Y_i\le y_i-DF(z_i)/2$ and $Z_i\ge y_i+DF(z_i)/2$. The centred chord has length $D h(z_i)$ for all $|z_i|\le1$. For an angular bin with transverse box $[l,r]$ and upper absolute slope $u/1000$, also use $f=\lceil u^2/4\rceil\ge DF(z_i)/2$. Thus use the further bounds $l-f,r+f$ inside this bin. The combination $DK|q-p|+2(q-p)v_i$ is bounded below by
$$
 D|q-p|+(q-p)(2b-U),
$$
with $b=\max(Y_i,l-f)$ for $q>p$ and $b=\min(Z_i,r+f)$ for $q<p$. A reverse reading uses the reflected bounds. At $q=p$ this term is zero.

### Domains of the separating slope

For each selected pair, consider four possible forward directions using the horizontal or vertical axis and either order of the pair. Every strictly disjoint pair must separate along a side normal supplied by one of the two tiles. With a fixed supplying bin and sign, let $t/1000$ denote the absolute slope in $[l/1000,u/1000]$. Bound the longitudinal advance above by $X$ and the signed transverse advance above by $Y$ using the supplier's bin box and the other tile's whole box. The two disks require
$$
 1000(X-D)+tY > 414t^2\ge 828lt-414l^2,
$$
since $F(s)\ge .414s^2$ on $[-1,1]$. This gives the linear test in `options`. The initial coarser test drops the quadratic and uses the absolute transverse difference. For each direction take the enclosing signed slope interval of the surviving suppliers, rounded out to the knot grid below. The endpoint at zero may be assigned to either permitted sign. A bin straddling the diagonal supplies both signs.

A pair with no direction left gives a contradiction. A unique direction is forced. Only forced edges with strictly ordered centre intervals enter the recursive bound, giving an acyclic directed graph. A longest eligible incoming path is selected in each reading. Discarding other paths and skipping distant pairs only omits deductions.

## 3. Continuous piecewise linear bounds

The signed knots are zero and both signs of
$$
 (8,24,48,95,160,260,400,620,1000)/1000.
$$
Store values multiplied by 1000. All stored box coordinates and knot values are integers. Actual centre coordinates range continuously. The corresponding bounds between knots use linear interpolation. For the equal-sign term $2DF$ in (1), at magnitude $z/1000$ use stored value $828a(2z-a)$, with $a$ the preceding knot magnitude in thousandths and $a=0$ at zero. On $[a,z]$ the interpolant is bounded above by the tangent to $828t^2$ at $a$, since its left value is at most $828a^2$ and its right value lies on that tangent. This is a lower bound for $2000DF(t/1000)$. These stored values are nondecreasing by magnitude, since $828a(2z-a)\le828z^2$ and the next value is at least $828z^2$. The smaller knot value therefore corresponds to the smaller magnitude. For opposite signs the stored extra term at knots $u,v$ in thousandths is exactly $1000uv$.

Consider (3) with the lower function from $j$, the corrected transverse bound, and the extra term in (1) just described. Minimize over $p$ in its allowed interval and over the target bins. For a fixed $q$ and bin the minimized expression is affine in $p$ between consecutive knots, split also at $p=q$. Thus one checks incoming knots and possibly $p=q$. On an open interval in $q$ between knots the candidate $p=q$ either applies throughout or is absent throughout. Every candidate is affine in $q$ on this interval, including the product term with $p$ fixed. The minimum of the candidates is concave and hence bounded below by interpolation of the computed minima at the endpoints. Extra candidates at an endpoint can only lower this interpolation. This proves that the stored values in `ray` bound all continuous separating slopes.

There is also a local lower bound for $A_i(q)$. Let an angular bin give signed tile slope interval $[L,R]$ rounded outward to knots and lower absolute magnitude $l$. Then
$$
 H(z,q)\ge 1+.414l^2+
 \frac{1-R}{1+R^2/2}(L-q)_+
 +\frac{1+L}{1+L^2/2}(q-R)_+.
$$
This follows by expanding the width and using monotonicity of $(1-z)/h(z)$ and $(1+z)/h(z)$ on $[-1,1]$. The code rounds both coefficients down to millionths. For a vertical axis it negates $q$ in the horizontal support table. Add the bin's box minimum for $2(x_i+qv_i)$ and minimize over the bins. Each candidate is affine on a knot interval, so interpolation again gives a valid bound.

Combining two lower functions requires care. At zero use the larger of the two values. In either direction, at the next knot take the largest value among functions that attained at least the chosen value at the preceding knot. At least one such function exists. The linear interpolant on this segment is bounded by the chosen function at both ends and therefore throughout the segment. Taking independent maxima at both ends without this check would lack this guarantee.

## 4. Excluding directions and clipping a tile

Let $A_i^+$ and $A_j^-$ denote the two readings for a pair ordered from $i$ to $j$. For any valid forward separator $p$,
$$
 A_i^+(p)+A_j^-(p)<2U.
$$
The transverse origin $U/2$ makes the two constant terms cancel. Test this necessary condition on the piecewise linear lower bounds. If it fails at every permitted knot it fails everywhere between them and that direction can be removed.

In `axial` a forced predecessor and a fixed target bin give an alternative for every permitted $p$ by the strict inequality before (3). Use the two lower bounds for the predecessor and the target width. The resulting necessary inequality is affine in $p$ on each knot interval at any fixed candidate centre. Hence an endpoint must work. Subtract the open intersection where all the endpoint inequalities fail, using the existing convex polygon routine with outward rounding. This keeps boundary points conservatively.

For `cropBins` let $j,k$ be the selected predecessor and successor of $i$, respectively. A missing neighbour is replaced by the corresponding wall. Adding the two separation inequalities gives
$$
 A_j^+(p)+A_k^-(q)+D(2+C)+2(q-p)v_i<2U.
$$
Use (1), the transverse correction, and (2) when its hypothesis holds. The distance in (2) is bounded below by the distance between the separator interval and the target's signed slope interval enlarged to knot endpoints. It is piecewise affine in $p,q$ on each rectangle between consecutive knots cut at the diagonal $p=q$. On an opposite-sign rectangle the additional product term is bilinear and its minimum together with the affine terms occurs at a corner. On a diagonal triangle in a same-sign rectangle the expression is affine. Thus for any admissible target height, at least one pair of knots must satisfy the strict necessary inequality.

For each pair with $q>p$, first check the bin's best transverse lower bound. If it passes, substituting $y_i-f$ gives a necessary upper bound on $y_i$. For $q<p$ the analogous test using $y_i+f$ gives a necessary lower bound. With $q=p$ a passing pair permits every height. Keep the enclosing interval of the union of all permitted heights, rounded outwards. If it is empty, the bin can be discarded. The outer loop may stop at any point, since previously proved lower bounds and direction exclusions remain true after later contractions.

### Arithmetic and use

In the new tests, knot numerators are at most 1000 in absolute value, and each unscaled coordinate is between zero and six million. The bin correction is at most 250000 ticks. A transition in (3) has stored absolute value below $2\cdot10^{10}$. There are at most 33 tiles along a strictly ordered path. Even summing two such paths gives magnitude below $2\cdot10^{12}$. The finite sentinel is $2^{56}$. All products of large coefficients and knot differences use signed 64-bit arithmetic. In the extra polygon removals each normal component has magnitude at most 2000, below those in the existing clipping proof. Distances, angular ranges, side choices and contradictions use integer bounds. Floating-point scores continue to choose branches only.

The four-view solver uses this slope test together with the restrictions in [FourViews.md](FourViews.md). Its conditional replay uses the common initial polygons and the fixed order. Only a balanced tree with status PASS proves an exclusion. The mode and wall margin must be checked against the schedule.
