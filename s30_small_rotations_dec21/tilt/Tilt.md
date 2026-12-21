# A quadratic bound for small rotations of thirty squares

**Proposition.** Suppose 30 unit squares have pairwise disjoint interiors in an axis-aligned square of side $L$. Suppose that for each tile one can choose a side whose slope has absolute value at most $T$, where $0\le T\le1/12$. Then

$$
 L\ge 6-\frac{1}{4}T^2 .
$$

The rotations are allowed to vary independently. This is a restriction on how much the side can decrease when all the tiles stay close to the board axes. Two finite checks examine only permutations and choices between two axes. Neither check needs a geometric search, interval solver or external data.

For $T=0$, a board of side less than six would put the centres in a square of side less than five. Partitioning this into five equal intervals in each direction leaves room for at most 25 centres. Hence take $T>0$. Assume the claimed bound fails. Put $g=T^2/8$. Dilate the packing to side $6-2g$ and replace each enlarged tile by its closed concentric unit square at the same angle. The resulting tiles are strictly separated from each other and strictly inside $[g,6-g]^2$.

## 1. Five tracks in each direction

For $0\le t\le T$, put $h_t=\sqrt{1+t^2}$, $c=1/h_t$, $s=t/h_t$ and

$$
 w(t)=(c+s-1)/2, \qquad d(t)=1-c-s+2cs.
$$

Write $d=d(T)$ and $w=w(T)$. The half-width against either wall is $1/2+w(t)$. A horizontal line at distance less than $(1-d(t))/2$ from the centre cuts a chord of length at least one. Indeed its length at positive intersection is the smaller of $1/c$ and $((c+s)/2-|y|)/(cs)$ at transverse offset $y$ for a nonzero tilt. At zero tilt the assertion is immediate. The same holds for vertical lines. Both $w(t)$ and $d(t)$ are increasing, since $c+s$ increases and $d(t)=(c+s)^2-(c+s)$.

The following elementary bounds will be useful.
$$
 t\le d(t)\le t+0.5t^2-1.48t^3,\qquad
 w(t)\ge t/2-0.271t^2,\qquad
 d<0.086,\qquad 4d-w<0.305.
$$
Use $d(t)-t=(1+t)t^2/[h_t(h_t+1)]-2t^3/(1+t^2)$ and $1-1/h_t\le t^2/2$. For the last two estimates substitute $1/12$ into the increasing polynomial upper bounds. Also $d(t)/2-w(t)=(1-c)(1-s)$ is increasing here. Its derivative has the sign of $t(1-s)-(1-c)$, which is positive for $0<t\le1/12$.

Project the centres onto either coordinate and give each its open interval of guaranteed chord positions just described. Six such intervals cannot overlap at a point. Sort the 30 coordinates and group consecutive ranks into six groups of five, indexed from 0. A coordinate exceeds the one five places earlier by at least $1-d$. Thus a coordinate in group $j$ lies between
$$
 j+1/2-jd+g\quad\text{and}\quad j+1/2+(5-j)d-g.
$$
The width of this range is at most $5d<0.43$. In particular the five intervals of each group overlap. Colour all 30 intervals with five colours by increasing left endpoint, always using a colour whose preceding interval has already ended, with ties allowed. A missing colour would force six intervals to overlap. Each colour occurs once per group. Along each colour the intervals occur in group order and have disjoint interiors.

This gives a sharper bound on a coordinate's displacement in a direction with $k\ge1$ further groups before the wall. Sum centre spacings along its colour to the outermost tile. Each spacing is at least one minus half the sum of the two chord deficits $d(t)$. The final wall consumes an additional $w(t)$ beyond half a unit, so by monotonicity of $d(t)/2-w(t)$ the signed displacement in that direction is at most
$$
 d/2+(k-1)d+(d/2-w)-g=kd-w-g.\tag{1}
$$
With no further group, use $-g$.

## 2. A permutation and the signs of its offsets

No two centres have both group indices equal, since $0.43\sqrt2<1$ and the inscribed disks have diameter one. Regard each pair of indices as a grid cell. Every row and column has five cells occupied. The vacant columns in successive rows form a permutation $p$ of $0,\ldots,5$. A displacement is measured from the nominal cell centre $(i+1/2,j+1/2)$.

Use signed orthogonal axes along a row from a wall towards its vacancy. Write $u,v$ for longitudinal and transverse displacements. The normal closest to the positive longitudinal axis has direction $(1,z)$ for some signed slope $|z|\le T$. All slope bounds are preserved upon interchanging or reversing axes. In direction $(1,t)$ the unnormalized full width of this tile is
$$
 H(z,t)=\frac{1+zt+|z-t|}{\sqrt{1+z^2}} .
$$

For $|z|,|t|\le T$ we will use $H(z,t)-1\ge0.93|z-t|$. Indeed for $a=|z|$ the coefficient
$$
 \frac{1-a}{h_a}+\frac{h_a-1}{a+T}
$$
suffices by expansion and $|z-t|\le a+T$. It decreases with $a$ because the derivative of the first term is at most $-1/h_a$ and that of the second is at most $a/((a+T)h_a)$. At $a=T$, rationalizing gives a lower bound $2(1-T)/(2+T^2)+T/(4+T^2)\ge 1-0.751T-T^2/2>0.93$.

Consecutive tiles on the ray must separate along a longitudinal normal of one of them. A transverse normal in unnormalized form projects their difference to at most $0.43+1.43T<1$. A longitudinal normal has positive forward projection. By the separating-axis theorem, with $t$ one of the two tile slopes $z,z'$, we have
$$
 \Delta u +t\Delta v>\tfrac12[H(z,t)+H(z',t)-2]\ge0.465|z-z'| .
$$
The starting wall gives $u>g+0.465|z|$ from the width estimate at $t=0$. Let $V$ be the sum of the initial absolute slope and the absolute consecutive slope changes through the target tile. The list of step slopes follows the tile slopes in order, allowing repetitions. With zeros added at the ends its total variation is at most $2V$. Subtracting the midpoint of the transverse-offset range and summing by parts gives $|\sum t\Delta v|\le0.43 V$. This yields
$$
 u>g+0.035|z|\ge g+(h_{|z|}-1)/2.\tag{2}
$$
The last inequality uses $(h_{|z|}-1)/2\le z^2/4$. The same argument applies to columns. Both centre offsets point strictly towards the respective row and column vacancies.

## 3. Six-tile chains crossing a diagonal

Consider two diagonally adjacent occupied cells whose offsets point towards one another in both coordinates. Call this an opposing pair. Choose for each pair a separating normal that is a side normal of one of its members. It is nearly horizontal or nearly vertical, with the forward sign of the corresponding coordinate difference. Indeed each difference towards the other cell is between $1-6d$ and $1$.

Suppose the chosen normal is nearly horizontal. The row containing the left tile has its vacancy to the right, and the row containing the right tile has its vacancy to the left. From the left wall through the left tile, followed by the right tile through the right wall, there is therefore a chain with one tile per column. For a nearly vertical normal use one tile per row instead. Mark the longitudinal coordinate of every tile on every chosen chain.

Orient the axes so the first part of the chain is on the lower transverse rank and the second on the next rank above. Number the tiles from 1 to 6 along the chain, with the opposing pair numbered $m,m+1$. Put $t_0=t_6=0$ and use a separating slope $t_i$ for each consecutive pair. Write $y_i$ for the actual transverse coordinate. Adding both wall and all five separating inequalities gives
$$
 -2g > \sum_{i=1}^{6}
 \left(\frac{H(z_i,t_{i-1})+H(z_i,t_i)-2}{2}
            +(t_i-t_{i-1})y_i\right).\tag{3}
$$

### A bound for marked coordinates

The first part has lower transverse coordinates than the second, since $6d<1$. Within either part the transverse span is at most $5d<0.43$. Across the parts it is at most $1+4d-w<1.305$, by (1) on at least one of the two outer bounds.

Take any tile $i$ in the first part. Sum only from its centre to the right wall. The distance left is $6-i+1/2-g-u_i$, where $u_i$ is its longitudinal offset. Subtract the nominal $6-i+1/2$ and retain at least $(h_{|z_i|}-1)/2$ for the outgoing half-width excess at $i$. This follows from the width formula since $z_i(t_i-z_i)+|t_i-z_i|\ge0$. Use the interleaved list
$$
 0, t_i, z_{i+1}, t_{i+1},\ldots,z_6,0.
$$
The first increment contributes $t_i y_i$. Each later increment $\Delta$ at tile $j$ contributes at least $0.465|\Delta|+y_j\Delta$ by the width bound. The sum of these lower bounds is strictly less than $-g-u_i-(h_{|z_i|}-1)/2$.

Resolve the increments into level crossings, integrating from $0$ to $T$ for both signs. A run above level $r>0$ has transverse contribution $y_a-y_b$ per unit of level where $a,b$ are the tiles of entry and exit. A run below $-r$ has the opposite contribution. This follows by writing each increment as the integral of its signed level crossings. Runs contained in a single part have nonnegative total contribution since the exit pays $0.465$ and the span is below $0.43$. At most one run at a given level can cross the join in the adverse direction. Its loss per unit of level is at most $1+4d-w-0.465$ by the span bound. This proves
$$
 u_i+(h_{|z_i|}-1)/2<(0.535+4d-w)T-g.\tag{4}
$$
Reversing both axes gives the same bound on the magnitude of the marked coordinate in the second part.

## 4. A quantitative form of the chain inequality

For the selected split $m$ read each part from its starting wall to the join, reversing both axes in the second part. The common finishing slope is $b=t_m$. Write $F(z)=\sqrt{1+z^2}-1$. The argument below proves
$$
 2g < \int_0^T\max\left(0,\ \max_{i\le m<j}
   \left[y_j-y_i-1+\frac{F(z_i)+F(z_j)}2-0.998(j-i-1)r\right]\right)\,dr.\tag{5}
$$
Here $z_i,z_j$ in (5) are the original slopes.

### Reducing each part to a monotone sequence

Interleave slopes as $0,z_1,t_1,\ldots,z_m,b$ on the first part and in the analogous order from the right wall on the second. If $b\ge0$, replace each entry by the larger of zero and its suffix minimum, including itself. If $b<0$, apply the rule to the negatives and then restore signs. This preserves the endpoints and decreases absolute values weakly. Each new nonzero increment is a subinterval of its old increment with the same orientation. Indeed a strict increase of a running suffix minimum requires the earlier entry to be the old minimum. Thus the loss of absolute length on an edge is the absolute increment of the residual sequence, the old entries minus the new ones.

In each half-width use $H(z,t)=h_{|t|}(1+\phi(\delta))$ with $\delta=|\arctan z-\arctan t|$ and $\phi(\delta)=\cos\delta+\sin\delta-1$. The angle difference decreases by at least the lost slope length divided by $1+T^2$. Throughout $0\le\delta\le2\arctan T$, the derivative of $\phi$ is at least $(1-2T-T^2)/(1+T^2)$. The multiplier $h_{|t|}$ can only decrease. Therefore each width saving is at least $(1-2T-T^2)/(1+T^2)^2>0.815$ times the lost slope length. For the half-width this is more than $0.4$ times that length. The residual vanishes at both ends of each part. Subtracting the midpoint of its transverse range from the coefficients $y_i$ shows that the transverse sum can deteriorate by at most $0.43/2$ times the residual variation. Thus the right side of (3) cannot increase.

### The cost at a single tile

Choose an arbitrary transverse reference height $M$ and put $W=y-M+1/2$ on the left part and $W=M-y+1/2$ on the right, using the original heights. These changes cancel in the full sum because the two terminal slopes agree. For $b<0$ also negate the reduced slopes and replace $W$ by $1-W$. Then for the incoming, tile and outgoing slopes of one tile we have $0\le p\le z\le q\le T$. Its contribution is
$$
 L_* = \frac{H(z,p)+H(z,q)-2}{2}+(q-p)(W-1/2).
$$
Write $c=1/h_z$, $s=zc$, $u=1-c$, $H_*=(s+u)/2$, $f=(s-u)/2\ge0$. Expansion gives
$$
 L_*=F(z)+(W-H_*)(z-p)+(W+f)(q-z)
     \ge (W-F(z)/2)(q-p)+0.499p^2.\tag{6}
$$
To prove the inequality, subtract $(W-F(z)/2)(q-p)$ and discard $(f+F(z)/2)(q-z)\ge0$. The remaining expression is affine in $p$. At $p=0$ it equals $[uF(z)+(F(z)-u)z]/2\ge0$, and at $p=z$ it equals $F(z)$. For $z>0$ it is therefore at least $pF(z)/z=pz/(1+h_z)\ge0.499p^2$. At $z=0$ the assertion follows directly.

At almost every level $0<r<|b|$ the monotone list in each part crosses the level at exactly one tile, say $i$ and $j$ in original order. For $b\ge0$ the two coefficients of $q-p$ sum to at least $1+y_i-y_j-(F(z_i)+F(z_j))/2$, since the original $F$ values dominate the reduced ones. For $b<0$ the bound is larger because $y_i<y_j$. Each of the $j-i-1$ tiles strictly in between has incoming slope $p\ge r$ in its reading order. Its quadratic term in (6) is the integral of $0.998r$ from zero to $p$. This gives the credit in (5). Integrating the worst nonnegative loss up to $T$ gives (5) from (3), including the case $b=0$ when the reduced sum is zero.

## 5. Using a tile on several chains

Call a tile favourable when its transverse displacement points towards the other part of the chain. For $i\le m<j$, the expression $y_j-y_i-1+(F(z_i)+F(z_j))/2$ adds the two signed displacements away from the join and the two half-excesses. By (2) a favourable tile contributes at most $-g$. Both tiles at the join are favourable.

Assign a sign $\sigma$ to each selected chain. This is the sign of a global near-horizontal slope which is positive in the chain’s oriented frame. On a horizontal chain use the vertical step across the diagonal when read from left to right. On a vertical chain take the negative of the horizontal step when read from bottom to top. Reversing both axes preserves this sign.

Every selected chain has $b>0$. For $b<0$ the two coefficients in (6) at each crossing sum to at least $1+y_j-y_i-(F(z_i)+F(z_j))/2>0$ after replacing $W$ by $1-W$. For $b=0$ the reduced sum vanishes. Either case contradicts (3).

### Quantities shared by the chains

Write $\zeta_i$ for tile $i$’s signed global slope, $q_i=|\zeta_i|$, and $u_{ia}$ for its signed displacement along board axis $a$. Keep upper bounds
$$
 Q_{i,s}\ge\max(0,s\zeta_i)/T,\qquad
 C_{ia}\ge(|u_{ia}|+F(q_i)/2)/T \quad (s=\pm1).
$$
Start with $Q_{i,s}=1$ for both signs. Write $Q_i=\max_s Q_{i,s}$. All subsequent updates take the smaller of an existing bound and a proved upper bound. These quantities apply simultaneously in any realization of the selected chains.

### Starting bounds for displacements

Fix an axis and let $k$ count the remaining ranks from the tile to the wall in the direction in which it moves. Thus $1\le k\le5$. In (1) retain the tile’s own $d(q_i)/2$. The bounds in section 1 give $d(t)\le1.032t$ and $w(t)\ge0.477t$. Since $F(q_i)/2\le q_i^2/4$ and $g=T^2/8$, a valid upper bound for $C_{ia}$ is
$$
 0.516 Q_i +1.032(k-1)+0.039+
 \max(0,(Q_i^2/4-1/8)/12).\tag{7}
$$
This uses $d/2-w\le0.039T$. For a marked coordinate (4) also gives the bound $0.84$.

If the next cell along the displacement contains a tile $j$, the two tiles move towards the same vacancy. Their other offsets differ by at most $5d-w<0.391$ by (1). The consecutive inequality of section 2 bounds the excess of the first displacement over the second by $0.391q_i+(0.391-0.465)|\zeta_i-\zeta_j|$. This allows the separating slope to come from either tile. Adding the difference of the two half-excesses costs at most $(T/2)|\zeta_i-\zeta_j|$ by differentiation. Since $0.391-0.465+1/24<0$, we may use the bound $C_{ja}+0.391Q_i$. Visit the cells in increasing order of $k$.

## 6. An integral bound for a selected chain

Fix a selected chain with longitudinal axis $a$, transverse axis $a'$ and sign $\sigma$. Denote its two joining tiles by $l,h$. Since $b$ is a side-normal slope of one of them, a bound for $b/T$ is $B=\max(Q_{l,\sigma},Q_{h,\sigma})$.

Read each part from its wall towards the join. For a tile $i$ let $n_i$ be the number of tiles strictly later on its part. If the level $r>0$ crosses at $i$, every later tile has reduced slope at least $r$. Each original slope there had the required sign and magnitude at least $r$. Thus $x=r/T$ can extend only up to the minimum $b_i$ of $B$ and all $Q_{j,\sigma}$ for later tiles $j$.

For each part form the maximum of zero and the lines
$$
 C_{ia'}-0.998 n_i x,\qquad 0\le x\le b_i,\tag{8}
$$
one for each unfavourable tile in that part. A line is omitted above its endpoint. Denote the two maxima by $P$ and $R$. Favourable tiles are covered by zero. The distances at two actual crossings sum to $j-i-1$, so by the proof of (5) the original sum in (3) is at least $-A T^2$ for any upper bound
$$
 A\ge\int_0^1(P(x)+R(x))\,dx.
$$
This reasoning uses the actual crossing pairs before taking the maximum. An assignment is impossible if any selected chain has $A\le1/4$, because $2g=T^2/4$.

### A tile with the opposite tilt

Let $\rho=0.464$ on a part whose transverse rank is 1, 2, 3 or 4, and $\rho=0.385$ on the two outside ranks. For an interior rank the transverse range is at most $5d-2w\le4.206T<0.351$ by (1). The outside range is below $0.43$.

If $\sigma\zeta_i<0$, the suffix reduction sends that tile slope to zero. The residual sequence starts and ends at zero and takes a value of magnitude $q_i$. Its total variation is at least $2q_i$. The width saving from section 4 minus the possible transverse loss is at least $\rho q_i$, using $0.815-0.351=0.464$ or $0.815-0.43=0.385$. In this case the sum in (3) is at least $-AT^2+\rho q_i$. Thus on a chain still under consideration one may update
$$
 Q_{i,-\sigma}\ \le\ (A-1/4)/(12\rho).\tag{9}
$$
Here and below an update means that the right side is a valid new upper bound. For the other tilt sign the quantity bounded in (9) is zero.

### A part containing only one tile

Suppose one part consists of its joining tile $i$ alone. The crossing on that part always occurs at $i$. There must be a level of positive loss to satisfy (3). At such a level the other crossing tile must be unfavourable. Consequently $|u_{ia'}|-F(q_i)/2$ is smaller than the largest unfavourable contribution in the other part. Since $F(q_i)/T\le T/2<0.042$, we may bound $C_{ia'}$ by $0.042$ plus the largest $C_{ja'}$ among unfavourable tiles $j$. When there are none the chain already gives a contradiction.

## 7. Starting the sum at an interior tile

Take tile $i$ in one part. Delete every tile earlier on that part, retaining $i$, the rest of that part and the entire other part. Place an auxiliary wall against the outward side of $i$, parallel to its original starting wall. The tile has moved towards its vacancy by $|u_{ia}|$. Measured from the original board edge in the direction of reading, the supporting line is at
$$
 d_i-1+|u_{ia}|-w(q_i),
$$
where $d_i$ is the position of tile $i$ counting from one on this part. The formula follows by subtracting the half-width $1/2+w(q_i)$ from its centre coordinate. This line is used only to add the support at $i$. No containment of the other tiles by that line is assumed.

Subtract the nominal width of the retained tiles from the available span to the opposite wall. The sum analogous to (3) is now strictly less than
$$
 -g-|u_{ia}|+w(q_i).
$$
Every step of the suffix reduction and the crossing argument still applies. The starting slope is zero. The terminal slope is unchanged. The transverse range cannot increase. The numbers of later tiles and the level limits on the retained tiles are unchanged. Let $A_i$ be the upper bound obtained by deleting the lines for the omitted tiles in (8) and integrating the two maxima again.

Put $\eta_i=\rho$ for a tilt opposite to the chain sign, and $\eta_i=0$ otherwise. By the same residual variation argument the shortened sum is at least $-A_iT^2+\eta_i q_i$. Combining the two estimates yields
$$
 |u_{ia}|+F(q_i)/2 < w(q_i)+F(q_i)/2-\eta_i q_i+(A_i-1/8)T^2.
$$
For $h=\sqrt{1+q^2}$ one has
$$
 w(q)+F(q)/2=(q+(h-1)^2)/(2h)\le q/2
$$
because $h-1\le q$. A valid new bound for the marked coordinate is therefore
$$
 \max\big(Q_{i,\sigma}/2,(1/2-\rho)Q_{i,-\sigma}\big)
  +\max(0,(A_i-1/8)/12).\tag{10}
$$
The improvement can be used by any chain in which this coordinate is transverse. In particular it can sharpen an integral even when neither of the joining tiles is shared.

## 8. Finite verification

For every permutation, form the opposing pairs of section 3 and choose one axis for each pair. The check permits assignments that need not be jointly realizable. At the start of a round use (7), the marked-coordinate bound and the next occupied cell. For each selected chain save its lines and integral bound. Stop the assignment if one bound is at most $1/4$. Otherwise apply (9), the one-tile rule and (10), then repeat. The integer checker rejects any assignment still open after six rounds.

The first check uses integer thousandths for $C,Q,A$ and rounds each upper bound upwards. On each interval with a fixed set of eligible lines, the maximum including zero is convex. Use eight equal trapezoids there with the limits from within that interval. Let $N=8$. If the interval starts at $s/1000$ and has width $w'/1000$, its knot $j$ has $x=(sN+w'j)/(1000N)$. A line with $c=1000C$ multiplied by $10^6N$ is
$$
 1000Nc-998n(sN+w'j).
$$
For each interval multiply the endpoint-weighted sum of nonnegative maxima by $w'$. The sum across intervals divided by $2N^2\cdot10^6$ gives the bound in thousandths before rounding upwards.

Across the 720 permutations there are 4,000 opposing pairs and 40,384 assignments. The integer check excludes 36,096 assignments in the first round, 4,236 in the second, 48 in the third and the final four in the fourth. This proves the proposition subject to the finite computation.

For a second check, `quarter_exact.py` enumerates unordered pairs of occupied cells directly. It splits the integral at every cutoff and every intersection of available lines, including zero. The maximum is affine on each resulting open interval, so midpoint integration is exact there. It rounds only the coordinate and slope bounds upwards to thousandths. This separate implementation obtains the same counts in each round.

Run `python3 constants.py`, `python3 quarter.py` and `python3 quarter_exact.py` in the directory containing these scripts and `grid.py`. Python 3.9 or later suffices. No data downloads are needed.

## Sources and scope

This argument builds on the unit-chord test in wlo2’s work on 31 squares and on the two path arguments in sections 8 and 9 of Joost de Winter’s 5.98 proof. Its additions include the colour estimate, the shared tilt and coordinate bounds, the quadratic contribution of intermediate tiles and the auxiliary supporting line. It uses no numerical result from either earlier proof. The restriction on rotations leaves equality at six open.
