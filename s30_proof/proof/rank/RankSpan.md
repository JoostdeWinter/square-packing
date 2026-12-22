# A compulsory wide rank among thirty unit squares

**Theorem.** Suppose thirty closed unit squares lie disjointly and strictly inside the open board $(0,6)^2$. Sort the thirty centre coordinates separately in each board direction. Divide each sorted list into six consecutive ranks of five. Some rank has its largest and smallest coordinates differing by **more than** $\sqrt 2-1$. There is no restriction on the tile angles or on the locations of the ranks.

In particular it is impossible to have every centre coordinate within $(\sqrt2-1)/2$ of a half-integer. Indeed each such nominal line would have at most five centres by the unit-chord lemma, and the total of thirty would give exactly five per line. A packing of side $L<6$ gives a strict side-six packing by uniform dilation and concentric replacement by unit tiles. Thus the original centres would have a rank of width greater than $(\sqrt2-1)L/6$.

The proof is computer-assisted. It uses the geometry of Rays.md, the beginning of SharpRays.md through the first separating-slope estimate, the moving-rank argument of Moving.md, and the slope-$1/9$ theorem of ProofNinth.md. Its new step is to bound individual offsets and two small differences involving those offsets, separately for each tile's signed slope interval. Bounds on those differences retain cancellations in diagonal projections as angles approach zero. Predominantly transverse separators on a straight ray, and reversed components on a diagonal, are allowed in the computation.

## 1. Starting facts

Write $K=\sqrt2-1$, $b=K/2$ and suppose every rank has width at most $K$. Write $q$ for the absolute slope of a side of a tile nearest to horizontal, or equivalently that of its normal nearest to horizontal. Put
$$
 h=\sqrt{1+q^2},\quad F=h-1,\quad w=\frac{1+q-h}{2h},\qquad B_q=hw=\frac{q-F}{2}.
$$
Here $1/2+w$ is the half-width parallel to either board axis. Use zero-based rank coordinates and nominal positions $1/2,3/2,\ldots,11/2$ independently of the actual rank locations.

The following implications are proved in Moving.md and Rays.md.

* Each pair of ranks is occupied by at most one centre. Hence the vacancies form a permutation. Write $a=0,1$ for a horizontal or vertical axis. Each offset points strictly towards the vacancy on its axis and has magnitude $U_a>F/2$. Write $d_a$ for the direction of that movement in board coordinates, either $+1$ or $-1$.
* A tile's signed board slope is $s q$, $s\in\{-1,1\}$. Either sign may represent zero. A diagonal tilt tie can be represented with either sign, keeping the choice consistent. In the frame with axis $a$ first and both axes pointing towards the tile's vacancies, the signed slope becomes $\epsilon_a q$, where $\epsilon_a=(1-2a)d_0 d_1 s$. There is exactly one axis $h_*$ with $\epsilon_{h_*}=1$. Only this axis can be recorded. Its recording condition is $U_{h_*}+q U_{1-h_*}< B_q$. A diagonal tilt tie cannot be recorded.
* For every pair of diagonally adjacent cells where the two offsets point towards one another on both axes, choose the predominant axis of a strict separating side normal. Sections 3–5 of Rays.md with the moving-rank justification in Moving.md prove the sign and record deductions of `grid.propagate`. For this proof only that first propagation is used. It leaves 1,666 assignments over 30 representative permutations. A ray that is favourable all the way from its wall cannot end in a record on its longitudinal axis.

Every interior rank has movements of both signs. For example in column $j$ the row vacancies have every column index other than $j$ once among the occupied cells, so $j$ movements are negative and $5-j$ positive. Therefore $U_a\le K$ in an interior rank. In either outside rank the next rank contains a movement towards that outside rank. Sorting gives $U_a\le1$ in the outside rank.

The generator `patterns.py` enumerates all permutations up to the eight board symmetries and all initial separating-axis assignments, using the earlier `grid.py`. It supplies the imposed axes, records and slope signs to the checker. A zero-based cell $(x,y)$ has code $x+6y$.

## 2. Two differences at one tile

For each axis at a tile keep intervals for three quantities,
$$
 U_a,\qquad X_a=U_a-w,\qquad P_a=U_a+\epsilon_a q U_{1-a}-B_q .
$$
For the eligible axis, $P_a<0$ is precisely recording. For the other axis the definition still uses the **positive** magnitude $q$ in $B_q$.

At a wall start $X_a>0$. Consider a ray from a wall to a tile with the transverse orientation chosen so the terminal slope is $q\ge0$. Use the sign convention above also if $q=0$. Let $v_j$ be the signed transverse offsets of the tiles on this prefix, ending with $V=\epsilon_a U_{1-a}$. Write $H_a$ for any upper bound on $\max_j(0,-v_j)$. We claim
$$
 X_a>\min(0,F-Kq),\qquad
 X_a>\min(0,F-qH_a-qV),\qquad
 P_a>\min(qV-Fw,F(1-w)-qH_a). \tag{1}
$$
Indeed, set $m=b+\min_j v_j$. Since this rank has span at most $K$, each $|v_j-m|\le b$. The sharp one-wall argument of SharpRays.md applies with the shifted transverse offsets $v_j-m$, since the incoming wall has slope zero and transverse differences are unchanged. This use only requires a transverse bound. For an incoming separating normal $(1,p)$, taking zero at the wall, the resulting estimate is
$$
 2 U_a> g(\pi(p))+H(q,p)-1-2p(V-m),
 \qquad H(q,p)=\frac{|1+qp|+|q-p|}{h},
$$
where $\pi(0)=0$, $\pi(p)=\min(|p|,1/|p|)$ otherwise, and $g(t)=2w_t+F_t-Kt$.

For $|p|\ge1$, the inequality $g(1/|p|)+F_{|p|}\ge K(1+|p|)$ proved in the first part of SharpRays.md gives $2U_a>K\ge2w$. For $-1\le p\le0$, the right side is at least its value at zero since $g(|p|)\ge K|p|$ and $H(q,p)\ge H(q,0)$. On $[0,q]$ it is concave, and on $[q,1]$ increasing. The smaller of the values at zero and $q$ therefore suffices. Substituting $g(q)$ gives
$$
 X_a>\min(0,F-q(V-\min_j v_j)).
$$
The transverse span bound and $\min_j v_j\ge-H_a$ give the first two inequalities in (1). Adding $qV-Fw$ to the second gives the third.

The routine `spans` updates $H_a$ by taking the largest surviving upper bound on the magnitude of an adverse offset along this prefix. It also clips each rank offset using the width bound against the extrema of each other cell in the same rank.

The checker intersects the two interval evaluations of
$$
 E=P_a-X_a=qV-Fw
 = \epsilon_a\{qX_{1-a}+(q-\epsilon_a F)w\}. \tag{2}
$$
All three functions $w$, $(q-F)w$ and $(q+F)w$ increase on $[0,1]$. Thus the last expression captures variation within a slope bin without independently rounding a difference of two close quantities. The checker uses $U_a=X_a+w$, $P_a=X_a+E$, their rearrangements, and, for bins bounded away from zero,
$$
 X_{1-a}=\frac{\epsilon_a(P_a-X_a)-(q-\epsilon_a F)w}{q}.
$$
The enclosing initial intervals $0\le U_a\le1$, $-b\le X_a\le1$, $-3\le P_a\le3$ follow from $0\le w\le b$ and $0\le B_q\le1/2$.

## 3. Coupling ranks with chord intervals

In each board direction a tile supplies a closed interval of lines with parallel chords of length at least one. Its radius around the transverse centre coordinate is
$$
 \rho=\frac{\cos\theta+\sin\theta}{2}-\cos\theta\sin\theta
 =\frac12-w-2w^2\ge b,
$$
where $\theta=\arctan q$ and the zero-slope case is included. This is the chord formula in Rays.md. The five intervals in a rank contain the midpoint of the extreme coordinates in that rank. There is no sixfold intersection because six disjoint unit chords cannot fit strictly inside a line segment of length six.

Colour the intervals greedily, by increasing left endpoint, with five colours. A colour is available if its earlier interval has ended strictly before the next start. Otherwise six intervals would contain the new start. Each rank therefore uses each colour exactly once. Within a colour the intervals occur in rank order by the sorted centre coordinates. Thus there is a perfect matching of each two consecutive ranks in which matched intervals are disjoint.

For each of those two ranks orient the coordinate towards the other rank and let $e$ denote the sign of a movement in this direction. Define
$$
 R_i=eU_{ia}-w_i-2w_i^2=e X_{ia}-(1-e)w_i-2w_i^2. \tag{3}
$$
The spacing inequality is $R_i+R_j\le0$ on every matched pair. The routine `all_chords` first takes lower bounds on $R$ across the states of each tile. To bound one $R_i$ from above try each possible partner. The remaining four from each rank must be matchable using their lower bounds. This can be tested by pairing one sorted list in increasing order with the other in decreasing order. Indeed if the largest value is not paired with the smallest, exchanging those two partners preserves both nonpositive sums, and induction suffices. A possible partner gives an upper bound on $R_i$ equal to the negative of its lower bound. Take the largest such upper bound and apply (3) in each state of tile $i$.

## 4. A difference inequality for adjacent cells

Consider a neighbouring pair, either consecutive occupied cells on a ray or diagonally adjacent. A strict separating side normal exists by the separating-axis theorem. Choose its predominant axis $a$ as the first axis, orienting that axis with the normal, and the other towards the nominal transverse step, taking the positive board direction if the step vanishes. Scale the normal to $(1,p)$ with $|p|\le1$. The nominal difference from tile $i$ to tile $j$ in these axes is $(k,d)$. At $j$ use the frame turned by $180$ degrees. The enumerated choices are as follows.

* On a straight step the longitudinal choice gives $(1,0)$. A reversed predominant component cannot separate since the actual longitudinal advance is nonnegative and the transverse difference is at most $K$. The transverse choice gives $(0,1)$, with either sign of the first axis.
* On a diagonal each allowed predominant axis gives $(1,1)$ or $(-1,1)$. The latter requires both transverse movements to point outwards. Indeed the actual first advance is nonpositive by rank order. The transverse advance must then exceed $\sqrt2$ because $\sqrt{1+p^2}/|p|\ge\sqrt2$. If only one tile moves outwards that tile is in an interior rank, hence contributes at most $K$ beyond one.

For $t=i,j$ define $\alpha_t,\beta_t$ to be the signs of its longitudinal and transverse displacements in its respective frame. Use $\sigma_t q_t$ for its signed slope in that frame. Then
$$
 \alpha_t \epsilon_{ta}=\beta_t\sigma_t.
$$
Indeed if the oriented axes have signs $c_a,c_{1-a}$ along the board axes, $\sigma_t=(1-2a)c_a c_{1-a}s_t$ and the relation follows from the sign definitions. Reversing both directions at $j$ preserves the slope sign. The normal must have $p>0$ whenever $k\le0$, or whenever $d=1$ and both $\alpha$ signs are positive. In these cases the actual first advance is below one and the other advance is nonnegative.

Suppose first that $i$ supplies the normal, and put $p=\sigma_i q_i$, $z=\sigma_j q_j$. The widths in direction $(1,p)$ are
$$
 h_i,\qquad H(z,p)=h_j+\frac{z(p-z)+|p-z|}{h_j}.
$$
Compare half their sum to the projected centre difference
$$
 k-\alpha_i U_{ia}-\alpha_j U_{ja}
   +p\big(d-\beta_i U_{i,1-a}-\beta_j U_{j,1-a}\big). \tag{4}
$$
Writing
$$
 C=d-\frac{\alpha_i\sigma_i+\alpha_j\sigma_j}{2},
 \quad e_t=\frac{1-\alpha_t}{2},\quad v=\beta_j U_{j,1-a}
$$
and substituting the definitions of $P$ yields the necessary inequality
$$
 \alpha_i P_{ia}+\alpha_j P_{ja}
 <
 k-1+C p-e_i F_i-e_j F_j+
 (p-z)\left(\frac{\alpha_j\sigma_j}{2}-v-\frac z{2h_j}\right)
 -\frac{|p-z|}{2h_j}. \tag{5}
$$
The same inequality with the owners interchanged applies when $j$ supplies the normal.

### Bounding (4) and (5)

The required half-sum of widths in (4) is $h_i(1+\cos\delta+\sin\delta)/2$, where $\delta\in[0,\pi/2]$ is the absolute difference of signed board angles. The factor involving $\delta$ is invariant under interchanging or reversing the axes. To bound $\cos\delta+\sin\delta$ from below, use one if equal signed slopes are possible. Otherwise the minimum occurs at a corner of the two slope intervals by concavity in the absolute angle difference. At signed endpoints $s,t$ the expression is $(1+st+|s-t|)/(h_s h_t)$. This is the precomputation in `prepare`.

Let $W$ be that lower bound for the half-sum and let $L$ be an upper bound for the first advance in (4), capped at $K$ if $k=0$. For $p=\eta q_i$ let $T$ be an upper bound for the second advance times $\eta$, capped at $K$ if $d=0$. The necessary inequality $L+q_i T\ge W$ gives upper bounds on each signed displacement. For example,
$$
 \alpha_i U_{ia}\le k-\inf(\alpha_j U_{ja})+\sup(q_i T)-W.
$$
For the transverse axis use
$$
 \eta\beta_i U_{i,1-a}\le\eta d-\inf(\eta\beta_j U_{j,1-a})+\sup((L-W)/q_i).
$$
The transverse cap is omitted when the bin includes zero and $L\ge W$. The same bounds hold with the displacement roles exchanged, keeping the same owner.

For (5), on $p\ge z$ the coefficient of $p-z$ including the absolute value is
$$
 K_+=\frac{\alpha_j\sigma_j}{2}-v-\frac{1+z}{2h_j}.
$$
Use an upper bound on this coefficient. On $p\le z$ use a lower bound on
$$
 K_-=\frac{\alpha_j\sigma_j}{2}-v+\frac{1-z}{2h_j}.
$$
The only angle bounds required here are lower bounds on $(1+q)/(2h)$ and $(1-q)/(2h)$, which are respectively increasing and decreasing on $[0,1]$.

With the chosen coefficient bound $M$, maximize $(C+M)p-Mz$ over the rectangle of slope intervals cut by the appropriate diagonal inequality. If the maximizing rectangle corner satisfies that inequality, use it. Otherwise a maximum on the cut rectangle occurs at $p=z$, so use the maximum of $Cp$ on the intersection of the intervals. Subtract the lower bounds for $e_iF_i+e_jF_j$ and include $k-1$. The code implements this with `maximum` and `cap_owner`. The resulting upper bound for the sum in (5), minus a lower bound on one summand, gives an upper bound for the other.

## 5. A restriction at a recorded coordinate

This rule keeps a cancellation that can be lost when angles approach zero. Consider a diagonal with $(k,d)=(1,1)$, both $\beta$ signs positive, and opposite $\alpha$ signs. In right-up axes let $D$ be the lower left tile, moving right and up with offsets $(x,y)$, and $B$ the upper right tile, moving right and down with offsets $(u,-V)$. Suppose $B$ has a recorded horizontal coordinate. Thus its slope in the right-up frame is $-a$, $a>0$, $u+aV<B_a$, and $u<w_a$. Here $a$ temporarily denotes a slope magnitude.

If $B$ supplies the horizontal separator, the projection must even separate the inscribed disks. Thus
$$
 u+aV>x+F_a+a(1-y),\qquad y>1/2+3F_a/(2a).
$$
This uses only $x>0$. If instead $D$ supplies the horizontal separator and $x\ge w_{q_D}$, then the supplier must have positive slope $p$ and
$$
 y<d_a-V+F_p w_p/p,\qquad d_a=\frac{1-(1-a)/h_a}{2}. \tag{6}
$$

To see this, suppose first that the supplier slope is $-r\le0$. Expanding both widths gives
$$
 u>w_a+x+F_r/2+r(1-V-y-(1-a)/(2h_a))+(r-a)_+/h_a .
$$
The transverse advance $1-V-y$ is nonnegative. Substitute $x\ge w_r$ and $w_r+F_r/2=r/2-F_rw_r$. The right side is at least
$$
 w_a+r d_a-F_r w_r+(r-a)_+/h_a\ge w_a.
$$
Indeed $d_a\ge a/2$, $1/h_a\ge1/2$, and $F_r w_r\le r^3/4$. This contradicts the record. For $p>0$ the expanded inequality reads
$$
 u>w_a+x-B_p+p(y+V-d_a).
$$
Since $x-B_p\ge-F_p w_p$, this proves (6). The checker uses the identity $F_p/p=p/(1+h_p)$, including its limit at zero for interval bounds. Reflections and transposition give the same rule for all such frames.

## 6. The computation

Each tile state is the combination of one possible sign and one bin for $q$, carrying the intervals for both axes. The routine `step` uses all potential partner states and all allowed axes, frame choices and owners on one edge. The routine `Frame::candidate` clips intervals using (4)–(6). For each state, `Keep` takes the enclosing intervals over all surviving alternatives. It discards a state only if there are no surviving alternatives. A state whose original ranges are already covered needs no more alternatives. These operations only impose necessary conditions. Thus all intersections and removals are sound independently of iteration order.

Run `patterns.py` in the same folder as `grid.py`, and compile `moving.cpp` with C++17.

    g++ -O3 -std=c++17 moving.cpp -o check
    python3 -B patterns.py | ./check

For an integer $n$, the $j$th magnitude bin encloses $[(j/n)^2,((j+1)/n)^2]$, $0\le j<n$. The scale for length, slope and all stored differences is $D=81,000,000$. The value of $b$ is rounded up to $16,775,650$ ticks. The routines `down` and `up` perform directed integer divisions, and `root` returns the floor of a nonnegative square root by bisection. The bin endpoints use the floor and one more than the floor to enclose $Dh$. The code uses endpoints for monotone functions or for the extrema proved above.

Products fit in signed 64-bit arithmetic. For example $q,F,w,b$ lie in $[0,1]$ up to the outward rounding by a few ticks. In (5), $|C|\le2$, $|M|\le3$ and $|p|,|z|\le1$. The product terms before division total less than $10D^2$. Quotients by a small positive slope in (2) or (4) are intersected immediately with the previous displacement bounds, without multiplying a large quotient. The sentinel $-100D$ is strictly less than any real upper bound used for a viable state. One may also compile with signed integer overflow checking enabled.

The checker repeats the updates for at most 50 rounds per table. This cap may weaken the test. It never gives a contradiction on its own. A table closes if a tile loses all states or all surviving slope bounds are at most $1/9$, in the latter case by ProofNinth.md. A failed coarse test restarts at finer resolution.

| Stage | Assignments closed |
|---|---:|
| Initial sign and record propagation out of 6,656 | 4,990 |
| $n=30$ | 1,626 |
| $n=54$ | 32 |
| $n=99$ | 5 |
| Additional tests at $n=99$ | 3 |
| Unresolved | 0 |

For the three remaining assignments any counterexample must have a signed slope whose magnitude exceeds $1/9$. Try each tile and sign still admitting such a slope, retaining for that tile only bins of that sign with upper endpoint greater than $1/9$. A trial must make some tile lose all its states. In the last assignment the checker first branches on both separating axes of one further diagonal. In the following table the axis strings follow the pair order of `grid.py`, with $0$ horizontal and $1$ vertical.

| Vacancy word | Axis string | Additional diagonal | High-slope trials |
|---|---|---|---:|
| 135024 | 0000000 | none | 16 |
| 145023 | 000000 | none | 13 |
| 145032 | 001000 | $(0,4)$ to $(1,3)$ | 12 |

The two conditions on the new diagonal cover all possibilities, even if both kinds of strict separation are possible. All 41 trials closed. This exhausts the moving-rank cases and proves the theorem, subject to the geometric lemmas and the exact computations. A packing with a wider rank remains outside the argument.
