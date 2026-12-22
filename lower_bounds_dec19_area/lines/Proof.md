# Line measures for unit-square packing

Write $s(n)$ for the least side length of a square containing $n$ unit squares. Each tile may rotate independently. Their interiors must be disjoint and contact at the boundary is allowed. Each folder in `data` contains the parameters and the complete array of line weights. The proofs use the charge method and chord estimates of the [16 December package](../../lower_bounds_dec16/), produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. The original method also draws on the work of Hakan Karakuş. See [sources](../SOURCES.md).

## 1. Why the endpoint itself is excluded

**Proposition.** Let $L>1$ be nonintegral. On $B=[0,L]^2$ let $\mu$ be a nonnegative finite sum of constant-density length measures on horizontal and vertical segments. Suppose every closed unit square contained in $B$ has mass at least $T$, and $\mu(B)\le C<nT$. Then $s(n)>L$.

**Proof.** Suppose a packing on $B$ exists with boundary contacts allowed. Call a tile aligned if it has horizontal and vertical edges. Leave the other tiles fixed. For an aligned tile with lower left corner $(a,b)$ translate it by
$$
\epsilon(\eta(a),\eta(b)),\qquad
\eta(x)=\begin{cases}-1 & x-L\in\mathbb Z,\\+1 &\text{otherwise}.\end{cases}
$$
This is a specialization of the contact argument in [Karakuş's seven-deletion proof](https://github.com/jlevy/squares/issues/1333). Here we have only ordinary line measures, and the coverage proof includes aligned tiles.

1. For sufficiently small $\epsilon>0$ the translated tiles remain in $B$. Indeed $\eta(0)=1$ because $L$ is nonintegral, and $\eta(L-1)=-1$. Strict clearances from walls persist.
2. Any two aligned tiles remain interior-disjoint. In at least one coordinate their lower endpoints originally differed by at least one. A strict difference persists for small $\epsilon$. For a difference of exactly one the two translations in that coordinate agree by periodicity. Every translated horizontal or vertical edge avoids coincidence with every parallel charged line for sufficiently small positive $\epsilon$, since the set of forbidden positive shifts is finite. Thus every pair of translated aligned tiles shares zero mass.
3. Two stationary tilted tiles can share at most a point or an oblique segment, which has zero mass. An original aligned tile and a tilted tile have at most a point in common because their edges are never parallel. A translated aligned tile can overlap a tilted tile, but the mass of that overlap tends to zero as $\epsilon\downarrow0$. At every point outside the original intersection at least one of the two closed tiles eventually omits that point. The original intersection has zero mass, so the assertion follows by dominated convergence.

There are only finitely many pairs. Write $Q_i(\epsilon)$ for the resulting individual tiles. Each is contained in $B$, and the single-tile bound applies independently to each. Even if the moved tiles overlap,
$$
nT\le\sum_i\mu(Q_i(\epsilon))
\le\mu(B)+\sum_{i<j}\mu(Q_i(\epsilon)\cap Q_j(\epsilon))\le C+o(1).
$$
The second inequality follows by counting multiplicities at every point. Taking the limit contradicts $C<nT$. Finally, the minimum packing side is attained by compactness of the centers and angles in a bounded board and closedness of the interior-disjointness conditions. Hence $s(n)>L$. $\square$

The nonintegrality matters. At an integral side the two opposite walls can pin a complete row of aligned tiles. The proof uses the absence of atoms and the axis directions of the charged segments. It makes no claim for arbitrary point charges or direction-dependent selectors.

## 2. The certificate

The six integers in each `params` file are $k,r,n,d,T,p$. All the enclosed certificates use $r=10$, $G=10^9$ and $p\in\{1,2\}$. The side is $L=k-d/G$, and the terminal coordinate is $N=kG-d$. Write $u=(G-d)/r$. For one period the interval widths are $r$ copies of $u$ followed by $p$ copies of $d/p$. Repeat this period $k$ times and omit the final $p$ widths. The $m=k(r+p)-p$ intervals have integer endpoints given by

$$
X_{a(r+p)+j}=aG+\min(j,r)u+\max(j-r,0)d/p,\quad
0\le j<r+p,\quad 0\le a(r+p)+j\le m .
$$

Indeed $X_0=0$ and $X_m=N$. The width list is a palindrome, so $X_i+X_{m-i}=N$. The integer $p$ lets the same code construct the earlier mesh with a single gap. The 351 certificate uses $p=2$, so each gap is bisected. The 352, 353, 391, 392, 432 and 433 certificates use $p=1$. Only the displayed widths, their symmetry and the center partition below enter the proof. In particular $d$ need not be smaller than $G/r$. All widths are positive and smaller than $2G/r$.

Coordinates below are in real units except where specified. Each entry $w_{ij}$ in `lines.txt` gives a horizontal segment from $X_j/G$ to $X_{j+1}/G$ at height $X_i/G$ with linear density $r w_{ij}/G$. Add its transpose. The board reflections preserve the array, as both programs check. A tile receives the length inside it times the density. Section 1 accounts for shared boundary segments by a perturbation and a limit. Measured in units of $1/G$, the line cost is bounded by

$$
C_{\rm lines}=2\sum_{i,j}\left\lceil r w_{ij}(X_{j+1}-X_j)/G\right\rceil .
$$

No point masses or directional selectors are used. The Python and C++ programs verify the same integer cost and reflections separately. For each box, the horizontal scan uses binary search on the full knot vector to retain every row within the largest possible vertical half-span. The transposed calculation gives the vertical contributions.

## 3. Certifying all positions and angles

Reflect the center to the lower left quarter. Reduce the orientation modulo a quarter turn. Transposing if needed changes the sign of the reduced angle and keeps the center in this quarter. Thus it suffices to consider slope $t=\tan\theta$ in $[0,1]$. Write $s=\sqrt{1+t^2}$. A displacement $(u,v)$ from the center belongs to the tile exactly when

$$
|u+tv|\le s/2,\qquad |v-tu|\le s/2.
$$

Each center coordinate is in $[R(t),L/2]$ with $R(t)=(1+t)/(2s)$. This function increases on the required interval. Partition $[1/2,L/2]$ at the values $X_i/G\pm1/2$ lying inside it. If there are $b$ intervals on each axis, the C++ checker visits $7b^2$ starting regions. Its slope cuts are

$$
0,\ t_0,\ 1/32,\ 1/16,\ 1/8,\ 1/4,\ 1/2,\ 1 .
$$

Start with $t_0=1/128$ and halve if needed until this slope is at most each center interval width. It verifies all final widths against the actual slope in exact integers. On a center interval $[p,q]$ the extra cuts $p+t/2$ and $q-t/2$ are used if the upper slope is at most both $1/16$ and $q-p$. Hence the cuts stay ordered. The checker verifies the first slope band permits these extra cuts in every cell.

Care is needed at the wall. On a slope interval $[a,b']$, a static coordinate can be bounded below by $R(a)$. Near zero a lower endpoint at $1/2$ can instead follow the line $1/2+ct$, for any downward bound $c$ for

$$
\frac{R(b')-1/2}{b'}=\frac{1-b'/(1+s(b'))}{2s(b')}.
$$

The ratio decreases because $t/(1+s(t))$ increases. Raising the lower endpoint this far removes no possible center. The code rounds toward a larger feasible set. An empty interval has nothing to prove. Otherwise endpoint ordering at both ends of the slope interval suffices by affinity.

A remaining box has three parameters in $[0,1]$, one for slope and two interpolating the center between its affine endpoints at that slope. Their products give eight nonnegative interpolation weights summing to one. For each segment we obtain eight signed numbers whose weighted average is a lower bound on its payment. The same eight weights apply to all segments. Any subset may be used, provided the same subset is chosen at every vertex, because the true payments are nonnegative. Thus the minimum of the eight sums is a valid lower bound. Recursion splits a box at a common midpoint in slope or in one center coordinate and requires both children to pass. A limit or undecided box is a failed check.

## 4. A bound for each line segment

On a horizontal line at height $h$, put $d'=h-y$ for center $(x,y)$. For $t>0$ the signed right endpoint relative to $x$ is

$$
U(d')=\min\{s/2-d't,\ (s/2+d')/t\}.
$$

The left endpoint is $-U(-d')$. The overlap with a segment $[l,r']$ is at least

$$
\min(r',x+U(d'))-\max(l,x-U(-d')).
$$

Reversed endpoints give a negative estimate, which is harmless. The vertical calculation interchanges the axes and reverses the tilt. At fixed slope the displayed expression is concave in the center, being a sum of minima of affine functions. It therefore suffices to bound its values along each of the four pairs of affine center endpoints.

For $y=y_0+\beta t$ the two cuts for the right endpoint are

$$
U_1=s/2+(y_0-h)t+\beta t^2,\qquad
U_2=-\beta+\frac{1/2+h-y_0}{t}+\frac{t}{2(1+s)} .
$$

* For $U_1$, the second derivative is at most $1/2+2\beta$. Subtract $\max(0,1/4+\beta)(b'-a)^2/4$ from both endpoints of its secant. This is a lower affine bound. Indeed a function with second derivative at most $K\ge0$ lies at least as high as its secant minus $K(b'-a)^2/8$, by concavity after subtracting $Kt^2/2$.
* The last term of $U_2$ is concave, since its derivative $1/(2s(1+s))$ decreases. Use its secant. With a nonnegative coefficient of $1/t$ use the tangent to $1/t$ at $(a+b')/2$ for $a>0$ and at $b'$ for $a=0$. With a negative coefficient use the secant of the concave reciprocal term if $a>0$. If $a=0$ and either signed cut needs a negative coefficient, omit this line.
* A minimum of affine lower bounds dominates the interpolation of their endpoint minima. This proves the estimate after clipping to the segment. Multiplying by its density and using center concavity gives the eight numbers of Section 3.

Rows are decomposed into overlapping constant-density intervals. The C++ checker subtracts minima recursively and checks exact reconstruction on every elementary interval. Endpoints alone have length zero.

## 5. Endpoints, arithmetic and the exact geometry check

All estimates at zero in the reciprocal argument are limits of supporting affine functions for positive slopes. For an axis-parallel tile, take contained tiles with positive slopes tending to zero and centers tending to its center, moving them inward as necessary. The limit is closed. For the finite line measures the limit tile has mass at least the limsup of the masses, by the reverse Fatou inequality. The same threshold therefore holds at zero.

Coordinates and charges use the scale $G$ defined above. The scale is divisible by the grid resolution. The C++ checker uses slope denominator $D=2^{24}$ and corrects a floating square-root guess by integer comparisons. Thus its estimate is $\lfloor G\sqrt{1+t^2}\rfloor$. Adding one gives an upper estimate. The reciprocal tangent and half-angle terms are rounded downward, the curvature loss upward, upper and lower cuts inward, and center enclosures outward. Signed terms accumulate in units of $1/G^2$.

The coordinate scale is at most $10^9$. The radicand after slope scaling is at most $2G^2$, and $2sG(G+sG)<6.84\cdot10^{18}$ bounds the main small-tilt denominator up to the rounding of $sG$. A rounded upper value at most $1.415G$ gives the same bound. The cost checks in Python and C++ both enforce $m\le380$ and $r\le20$. Center and line coordinates are bounded by $34G$. Center slopes in a moving interval are bounded by $G/2$. Products of offsets with the slope denominator are at most $36GD<2^{60}$. Interpolated chord cuts are taken only for rows within the conservative reach of a cell. In particular the row is within $2G$ of any center intercept used there. The tangent surrogate can be as large as $2DG$. Even the looser product bound $72DG$ for a cut displacement fits signed 64-bit arithmetic. Large products before divisions use signed 128-bit arithmetic. Bounding the displacement including the coordinates by $80DG$, multiplying by $20G$ and summing twice that for $2(381)(380)$ terms gives less than $2^{115}$.
