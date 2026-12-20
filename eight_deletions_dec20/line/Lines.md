# Line geometry for the 316-square certificate

Adapted from Joost de Winter’s line certificate notes. These details supplement Section 1 of the accompanying manuscript. All cell and angle indices in the files start at zero.

## 1. Local thresholds

For the primary calculation, the target in center cell $(i,j)$ and slope band $a$ is $T$ minus the last entry of the corresponding row of `fine`, or $T$ when there is no such row. For the second calculation, use the largest deduction at $(i,j)$ over all bands, defaulting to zero. The same covering groups work for both calculations. A group may include cells with transposed indices. See Section 1 of the paper for the exact global bound.

## 2. The certificate

The five integers supplied by `check316.py` are $(k,r,n,d,T)=(18,10,316,25000000,1000000800)$. The reference side is $k$. The physical board side is $L=k-d/G$. For $r\le10$ use $G=10^9$, otherwise $G=997920000$. The mesh repeats within each unit. With $m=k(r+1)-1$ and $N=kG-d$ define

$$
 X_{a(r+1)+j} = aG + j(G-d)/r,\qquad
 0\le a<k,\quad 0\le j\le r .
$$

The endpoints are $X_0=0$ and $X_m=N$. Both $d$ and $G$ are multiples of $r$, so all positions are integral. Reflection reverses the mesh. Each complete unit has $r$ intervals of length $(G-d)/r$ followed by a narrow interval of length $d$, in units of $1/G$. The final narrow interval is omitted. The repeating mesh was motivated by the knots of the December 18 area certificate for 316 squares. Here the measure uses line segments.

Coordinates below are in real units except where specified. Each entry $w_{ij}$ in `lines.txt` gives a horizontal segment from $X_j/G$ to $X_{j+1}/G$ at height $X_i/G$ with linear density $r w_{ij}/G$. Add its transpose. The board reflections preserve the array, as both programs check. A tile receives the length inside it times the density. Disjoint closed tiles cannot reuse a segment of positive length. Measured in units of $1/G$, the line cost is bounded by

$$
C_{\rm lines}=2\sum_{i,j}\left\lceil r w_{ij}(X_{j+1}-X_j)/G\right\rceil .
$$

No point masses or directional selectors are used. Both C++ checkers report this conservative cost and its difference from $nT$ before any deductions. Python independently integrates the exact cost without the ceilings and checks the reflections. The exact value is used before subtracting the grouped allowances. The rounded cost would lose 32,997.2 ticks and is too high for the final inequality. For each box, the horizontal scan uses binary search on the full knot vector to retain every row within the largest possible vertical half-span. The transposed calculation gives the vertical contributions.

## 3. Certifying all positions and angles

Reflect the center to the lower left quarter. Reduce the orientation modulo a quarter turn. Transposing if needed changes the sign of the reduced angle and keeps the center in this quarter. Thus it suffices to consider slope $t=\tan\theta$ in $[0,1]$. Write $s=\sqrt{1+t^2}$. A displacement $(u,v)$ from the center belongs to the tile exactly when

$$
|u+tv|\le s/2,\qquad |v-tu|\le s/2.
$$

Each center coordinate is in $[R(t),L/2]$ with $R(t)=(1+t)/(2s)$. This function increases on the required interval. Partition $[1/2,L/2]$ at the values $X_i/G\pm1/2$ lying inside it. If there are $b$ intervals on each axis, the C++ checker visits $7b^2$ starting regions. Its slope cuts are

$$
0,\ t_0,\ 1/32,\ 1/16,\ 1/8,\ 1/4,\ 1/2,\ 1 .
$$

Start with $t_0=1/128$ and halve if needed until this slope is at most each center interval width. The code can take additional halvings based on the nominal grid step. It verifies all final widths against the actual slope in exact integers. On a center interval $[p,q]$ the extra cuts $p+t/2$ and $q-t/2$ are used if the upper slope is at most both $1/16$ and $q-p$. Hence the cuts stay ordered. The checker verifies the first slope band permits these extra cuts in every cell.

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

All estimates at zero in the reciprocal argument are limits of supporting affine functions for positive slopes. Axis-parallel tiles and wall contact are handled by the finite perturbation and limiting argument in Section 1 of the paper. Hence only strictly positive slopes need to be covered.

Coordinates and charges use the scale $G$ defined above. The scale is divisible by the grid resolution. The C++ checker uses slope denominator $D=2^{24}$ and corrects a floating square-root guess by integer comparisons. Thus its estimate is $\lfloor G\sqrt{1+t^2}\rfloor$. Adding one gives an upper estimate. The reciprocal tangent and half-angle terms are rounded downward, the curvature loss upward, upper and lower cuts inward, and center enclosures outward. Signed terms accumulate in units of $1/G^2$.

The coordinate scale is at most $10^9$. The radicand after slope scaling is at most $2G^2$, and $2sG(G+sG)<6.84\cdot10^{18}$ bounds the main small-tilt denominator up to the rounding of $sG$. A rounded upper value at most $1.415G$ gives the same bound. The cost checks in Python and C++ both enforce $m\le380$ and $r\le20$. Center and line coordinates are bounded by $34G$. Center slopes in a moving interval are bounded by $G/2$. Products of offsets with the slope denominator are at most $36GD<2^{60}$. Interpolated chord cuts are taken only for rows within the conservative reach of a cell. In particular the row is within $2G$ of any center intercept used there. The tangent surrogate can be as large as $2DG$. Even the looser product bound $72DG$ for a cut displacement fits signed 64-bit arithmetic. Large products before divisions use signed 128-bit arithmetic. Bounding the displacement including the coordinates by $80DG$, multiplying by $20G$ and summing twice that for $2(381)(380)$ terms gives less than $2^{115}$.

## 6. Second calculation

The second C++ implementation is adapted from the repeating-grid checker in the December 19 integer proofs. Its line array is identical. It uses no shifted charges or selectors. The stack in `factor` decomposes each row into constant pieces by decreasing height. The recovered row must match all 197 entries. Each box uses the subset of pieces whose eight signed widths have positive sum. This is a fixed subset for that box. The interpolation proof in Sections 3 and 4 applies regardless of how the subset was found.

Here the slope denominator is $P=40\cdot2^{21}$ and the eleven endpoints are

$$
0,\quad 1/320,\quad 1/40,\quad 1/20,\quad 3/40,\quad 1/10,\quad 1/5,\quad 7/20,\quad 1/2,\quad 3/4,\quad 1.
$$

Use the three moving bands on each of the first four intervals only when the center gap exceeds the upper slope of that interval. Otherwise use one static band. All gaps exceed $1/320$ and the first exceeds $3/40$. In each axis let $e_j$ be the sum of the band counts over the 93 gaps for slope interval $j$. The second program checks $\sum_j e_j^2=337242$ starting boxes. The driver partitions the 93 by 93 cells into disjoint congruence classes of their linear indices. Every successful binary forest satisfies twice the number of terminal boxes, including empty boxes, equals the node count plus the root count.

The second checker uses integer bisection for each square root. In this calculation $2P^2<1.41\cdot10^{16}$ and $16P^2<1.13\cdot10^{17}$. The square-root comparison is below $4G^2P^2<3\cdot10^{34}$, which fits a signed 128-bit integer. Products of a coordinate bounded by $18G$ and $P$ fit a signed 64-bit integer. The tangent surrogate is at most $2GP$. Lines retained for a center band within reach have displacement below $2G$, including the rounding of the band intercept. At positive lower slope the negative reciprocal term therefore has magnitude below $3GP$. At zero the function skips rows with a negative numerator for either reciprocal. Products of signed widths and weights use 128-bit arithmetic. Even $2(198)(197)$ pieces times $10G$ times $80GP$ is below $2^{115}$. The code also checks every terminal cut and the recovered charge array. The archived runs used GCC on a 64-bit Linux machine.

