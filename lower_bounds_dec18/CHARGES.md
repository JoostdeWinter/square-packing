# Line measures for unit-square packing

Write $s(n)$ for the least side length of a square containing $n$ unit squares. Each tile may rotate independently. Their interiors must be disjoint and contact at the boundary is allowed. The data for each theorem are the corresponding row of `charges.csv` and the three short integer files in `charges/n`. The proofs use the charge method and chord estimates of the [16 December package](../lower_bounds_dec16/), produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. The second implementation is adapted from Hakan Karakuş's check for nine by nine boards. See [sources](SOURCES.md).

## 1. Why the test works

**Proposition.** On a square of side $L$ suppose there is a collection of nonnegative charges of total cost at most $C$. Assume each closed unit square inside the board receives at least $T$, and no family of pairwise disjoint closed squares can receive more than $C$ in total. If $C<nT$ then $s(n)\ge L$.

**Proof.** Suppose the tiles fit on side $l<L$. Keep their orientations and sizes and multiply every center coordinate by $L/l$, measuring from a corner. This multiplies the distances to the four walls by the same factor. Each pair originally had a separating direction, along which the projected centers differed by at least the sum of the two positive half-widths. This inequality becomes strict. The new closed tiles are pairwise disjoint. Adding their payments would give at least $nT>C$, a contradiction. $\square$

This step matters for charges on sets of zero area. It excludes strictly smaller boards. For each integer case here, $n=k^2-7$ and $L=k$. Deleting any seven cells of the $k$ by $k$ grid attains $L$, proving equality. Shortened boards give weak lower bounds.

## 2. The certificate

The row supplies the integer reference side $k$, grid resolution $r$, scale $G$, shortening $d$ in integer units and integer threshold $T$. In units of $1/G$ the board length is $N=kG-d$. Set $m=kr$ and let

$$
X_j=jG/r-\begin{cases}0 &2j<m,\\ d/2 &2j=m,\\ d &2j>m.\end{cases}
$$

Coordinates below are in real units except where specified. Each entry $w_{ij}$ in `lines.txt` gives a horizontal segment from $X_j/G$ to $X_{j+1}/G$ at height $X_i/G$ with linear density $r w_{ij}/G$. Add its transpose. The board reflections preserve the array, as both programs check. A tile receives the length inside it times the density. Disjoint closed tiles cannot reuse a segment of positive length. Measured in units of $1/G$, the line cost is bounded by

$$
C_{\rm lines}=2\sum_{i,j}\left\lceil r w_{ij}(X_{j+1}-X_j)/G\right\rceil .
$$

On the integer boards this is simply twice the sum of all entries. In particular **the exact results need only line segments**. The first integer in `points.txt` is the number of point seeds, followed by $T$. A point pays its weight on containment. The optional point logic uses the inscribed disk of a tile and checks the whole center cell by its four vertices. Each point or selector seed counts eight times, including coincident images, under the eight symmetries of the board. Section 5 gives the selector rule. `charge.py` recomputes all costs and the strict integer margin $nT-C$ with unbounded integers. Each C++ traversal repeats the relevant accounting.

## 3. Certifying all positions and angles

Reflect the center to the lower left quarter. Reduce the orientation modulo a quarter turn. Transposing if needed changes the sign of the reduced angle and keeps the center in this quarter. Thus it suffices to consider slope $t=\tan\theta$ in $[0,1]$. Write $s=\sqrt{1+t^2}$. A displacement $(u,v)$ from the center belongs to the tile exactly when

$$
|u+tv|\le s/2,\qquad |v-tu|\le s/2.
$$

Each center coordinate is in $[R(t),L/2]$ with $R(t)=(1+t)/(2s)$. This function increases on the required interval. Partition $[1/2,L/2]$ at the values $X_i/G\pm1/2$ lying inside it. If there are $b$ intervals on each axis, the first checker visits $7b^2$ starting regions. Its slope cuts are

$$
0,\ t_0,\ 1/32,\ 1/16,\ 1/8,\ 1/4,\ 1/2,\ 1 .
$$

For integer boards $t_0=1/64$. With positive shortening use $t_0=1/128$ if $d/G\ge1/64$ and the gap $1/r-d/G$ is either nonpositive or at least $1/128$. Otherwise use $1/256$. On a center interval $[p,q]$ the extra cuts $p+t/2$ and $q-t/2$ are used if the upper slope is at most both $1/16$ and $q-p$. Hence the cuts stay ordered. The checker verifies the first slope band permits these extra cuts in every cell.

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

Rows are decomposed into overlapping constant-density intervals. The first program subtracts minima recursively, the second uses a stack of heights. Both check exact reconstruction of every elementary interval. Endpoints alone have length zero.

## 5. Directional selectors at 58

A selector prescribes a scalar $q(v)$ for every projection direction $v$. For a closed tile $A$ its weight is paid if

$$
\min_{p\in A} v\cdot p\le q(v)\le\max_{p\in A} v\cdot p
\quad\text{for every }v.
$$

Two disjoint closed convex tiles have disjoint projections in a strictly separating direction. They cannot both qualify for the same selector. This argument allows $q$ to differ from the projections of any single point.

A row of `selectors.txt` contains the weight and twelve values, all with denominator $G$. The values describe $q(1,z)$ and $q(-z,1)$ at the six knots $-1,-7/20,-2/20,0,2/20,7/20$. At $z=1$ the respective values are $q(1,1)$ from the second list's first entry and $-q(1,-1)$ from the negative first entry of the first list. Interpolate linearly between knots and extend by signed homogeneity. An isometry $p\mapsto Ap+b$ sends the selector to $q(A^{\mathsf T}v)+b\cdot v$. The dihedral symmetries permute the signed knot directions and the translation term is affine in $z$, so this prescription is preserved.

For both direction lists the projected half-width is

$$
\rho(z,t)=\frac{1+zt+|z-t|}{2\sqrt{1+t^2}}.
$$

At fixed $t$ the end projections are affine in $z$ between knots and the extra break $z=t$. It suffices to check the knots and that break. At a fixed knot, on each side of $z=t$ the radius has the form $(A+Bt)/(2s)$ with $A\ge0$. Its derivative has sign $B-At$, so the minimum occurs at an endpoint of each piece. At a crossing the radius is $s/2$ and one may use $s(a)/2$. For $z=t$ itself the same lower bound applies. Test against the worst center coordinates on the whole box. The varying test is affine on each knot interval after fixing the radius bound. The two slope endpoints and the intervening fixed knots cover that test, since at an intervening knot the fixed-knot test already uses a radius at most $s(a)/2$.

A selector proved for a parent is counted once in every descendant. Only pending candidates are tested again. Omitting candidates can only lower the payment.

## 6. Endpoints, arithmetic and the second implementation

All estimates at zero in the reciprocal argument are limits of supporting affine functions for positive slopes. For an axis-parallel tile, take contained tiles with positive slopes tending to zero and centers tending to its center, moving them inward as necessary. The limit is closed. For the finite line and point measures the limit tile has mass at least the limsup of the masses, by the reverse Fatou inequality. Each selector qualification is also a closed condition, an intersection of closed inequalities. The same threshold therefore holds at zero.

Coordinates and charges use the scale $G$ shown in `charges.csv`. The scale is divisible by the grid resolution. The first program uses slope denominator $D=2^{24}$ and corrects a floating square-root guess by integer comparisons. Thus its estimate is $\lfloor G\sqrt{1+t^2}\rfloor$. Adding one gives an upper estimate. The reciprocal tangent and half-angle terms are rounded downward, the curvature loss upward, upper and lower cuts inward, and center enclosures outward. Signed terms accumulate in units of $1/G^2$. A selector or point weight is converted to those units by multiplying by $G$.

The coordinate scale is at most $10^9$. The radicand after slope scaling is at most $2G^2$, and $2sG(G+sG)<6.84\cdot10^{18}$ bounds the main small-tilt denominator up to the rounding of $sG$. A rounded upper value at most $1.415G$ gives the same bound. Center coordinates in the folded domain are at most $9G$ up to a one-unit enclosure. The varying selector comparisons on that domain use signed 128-bit products for the scalar interpolation. Coordinate expressions with a knot gap are bounded by $13D(20G)<2^{63}$. A reciprocal tangent can reach $2D$ before position scaling. With a cut offset below $20G$, the signed displacement is below $100GD$ in magnitude. Even multiplying by $20G$ and adding twice this bound for each of $2(361)(360)$ candidate segments fits signed 128-bit arithmetic. All uses of signed division in a lower estimate round toward minus infinity or have nonnegative operands.

The optional second program `src/replay.cpp` uses the same lemma and data. It recomputes square roots by integer bisection, uses slope denominator $40\cdot2^{18}$ and cuts at $0,1/40,1/20,3/40,1/5,7/20,1/2,3/4,1$. Use moving bands on each of the first three intervals whose upper slope is strictly less than the cell width. Each produces nine subboxes per cell, giving $(8+8j)b^2$ initial boxes if $j$ of those intervals qualify. This program retains a signed term exactly when its eight coefficients have positive sum. The first program starts with terms whose eight coefficients are nonnegative and adds selected mixed terms. Either subset gives a valid estimate. The second program checks the identity $2(\text{covered}+\text{empty})=\text{visits}+\text{initial boxes}$ for the complete binary forest. The two programs share the mathematical method. Both were run locally.

