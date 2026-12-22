# An exact result for thirty squares at slopes up to 1/9

**Theorem.** Suppose thirty closed unit squares with disjoint interiors lie in a square of side $L$. Use axes parallel to the board. If every tile has a side with absolute slope at most $1/9$, then $L\ge6$.

The bound is attained by choosing thirty places in a six by six grid. Equivalently, any packing below six needs a tile at angle greater than $\arctan(1/9)$, approximately $6.340^\circ$, from the nearest board axis.

This computer-assisted proof uses two Python files, `grid12.py` and `ninth.py`. The geometry builds on the unit-chord test in wlo2's work on 31 squares and on the path arguments in sections 8 and 9 of Joost de Winter's 5.98 proof. This note extends the earlier 1/10 calculation for thirty squares. All the estimates needed here are included below. In particular no numerical lower bound for unrestricted orientations is needed.

## 1. Strict packing and the grid

Assume $L<6$. Dilate the packing to side six and replace each enlarged tile by its concentric unit square at the same angle. The resulting closed tiles are strictly separated and strictly inside the board. Let $\zeta_i$ be the signed slope of the nearly horizontal side of tile $i$, let $q_i=|\zeta_i|$ and set $T=\max_i q_i$. If $T=0$, the original centres are in a square of side less than five, which can be partitioned into 25 cells of side less than one. Two axis-parallel unit squares with centres in the same cell overlap. Thus $0<T\le1/9$.

The preliminary upper bound on the range of centre offsets near a wall exceeds half a unit. We keep the individual endpoint tilt in the track calculation, and distinguish between displacement bounds for arbitrary tiles and the stronger ones for tiles on a chain.

### Tracks of unit chords

For absolute slope $q$, set
$$
 h_q=\sqrt{1+q^2},\quad c_q=1/h_q,\quad s_q=q/h_q,\quad
 w(q)=(c_q+s_q-1)/2,\quad d(q)=1-c_q-s_q+2c_qs_q .
$$
The half-width is $1/2+w(q)$. A horizontal line at distance less than $(1-d(q))/2$ from the centre cuts a chord of length at least one. For $q>0$ the chord at transverse offset $y$ in this interval has length $\min(1/c_q,((c_q+s_q)/2-|y|)/(c_qs_q))$. The formula follows by intersecting the two intervals on the line defined by the side strips of the tile. For $q=0$ the assertion is immediate. The same holds for vertical lines.

Write $d=d(T)$ and $w=w(T)$. The functions $w(q)$ and $d(q)$ increase since $c_q+s_q$ increases and $d(q)=(c_q+s_q)^2-c_q-s_q$. Also $d(q)/2-w(q)=(1-c_q)(1-s_q)$ is increasing, as its derivative has the sign of $q(1-s_q)-(1-c_q)$. We use

$$
 .469q\le w(q)\le q/2,\quad d(q)\le q+.5q^2-1.475q^3\le1.05q,
 \qquad d(T)<.1153.
$$
For the first bound $w(q)\ge q/2-(1+q)q^2/4$ suffices. For the second, $d(q)-q=(1+q)q^2/[h_q(h_q+1)]-2q^3/(1+q^2)$ gives the cubic bound since $2/(1+(1/9)^2)-1/2>1.475$. In the quadratic factor use $.5q-1.475q^2\le .05$ by monotonicity on this range. The cubic at $1/9$ equals $3361/29160$. Consequently
$$
 5d(T)-w(T)<.525,\quad 5d(T)-2w(T)<.473,\quad
 4.5d(T)-w(T)<.467 .
$$
For each bound replace $d(T)$ by the cubic and $w(T)$ by $.469T$, obtaining increasing polynomials.

For each coordinate give the centres their open intervals of guaranteed chord positions. No six intervals overlap at a point, since that would place six disjoint chords of length at least one strictly inside a segment of length six. Sort the 30 coordinates and group consecutive positions into six ranks of five indexed from zero. A coordinate exceeds the one five places earlier by at least $1-d$. With the wall widths this places every coordinate in rank $j$ between $j+1/2-jd$ and $j+1/2+(5-j)d$. The width of this range is $5d<.577$. Thus the five chord intervals of each rank overlap. Colour all 30 intervals by increasing left endpoint, always using one of five colours whose preceding interval has already ended, with ties allowed. A missing colour would force six intervals to overlap. Each colour occurs once per rank. Along a colour the intervals occur in rank order and have disjoint interiors.

In either direction with $k\ge1$ further ranks to the wall, sum the centre spacings along the colour. Each spacing is at least one minus half the sum of the two chord deficits. The last wall consumes $w(q)$ beyond half a unit, so by monotonicity of $d(q)/2-w(q)$ the signed displacement in that direction is at most
$$
 d/2+(k-1)d+(d/2-w)=kd-w.
$$
With no further rank use zero. Within one rank the range of offsets, including zero, is at most $5d-w<.525$. In fact if both positive and negative offsets occur then the two directions use five ranks and two wall terms.

In an interior rank the two directions each contain at least one further rank, so the two wall deductions give the stronger bound $.473$. In an extreme rank all offsets are strictly inward from its wall. For a tile of tilt $q_i$ there, retain the individual first endpoint deficit in the track going to the opposite wall. The magnitude $V_i$ of its offset from the nominal coordinate satisfies
$$
 w(q_i)<V_i\le d(q_i)/2+4d(T)+(d(T)/2-w(T))<.467+.525 q_i. \tag{1}
$$

No two centres have both rank indices equal, since $.577\sqrt2<1$ and the inscribed disks have diameter one. Regard each pair of indices as a grid cell. Every row and column has five cells occupied. The vacant columns in successive rows form a permutation $p$ of $0,\ldots,5$. We measure centre displacement from the nominal cell centre $(x+1/2,y+1/2)$.

### Projection and monotone reduction

Use signed orthogonal axes along a row or column from a wall towards its vacancy. Write $u,v$ for longitudinal and transverse displacements. The side normal nearest the positive longitudinal axis has direction $(1,z)$ for a signed slope $|z|\le T$. All slope bounds are preserved under axis interchanges and reflections. In direction $(1,r)$ the unnormalized full width of this tile is
$$
 H(z,r)=(1+zr+|z-r|)/h_z .
$$
Consecutive tiles on the ray must separate along a longitudinal normal of one of them, by the separating-axis theorem. A transverse normal in unnormalized form projects their difference to at most $.577+1.577T<1$. A longitudinal normal has positive forward projection.

For $|z|,|r|\le T$ we use $H(z,r)-1\ge .910|z-r|$. Indeed for $a=|z|$ the coefficient $(1-a)/h_a+(h_a-1)/(a+T)$ suffices by expansion and $|z-r|\le a+T$. It decreases with $a$ because the derivative of the first term is at most $-1/h_a$ and that of the second is at most $a/((a+T)h_a)$. At $a=T$, rationalizing gives a lower bound $2(1-T)/(2+T^2)+T/(4+T^2)$, which is decreasing and exceeds $.910$ at $T=1/9$.

We will use a reduction of any list of interleaved tile and separating slopes starting at zero and ending at $b\ge0$. Replace every entry by the larger of zero and its suffix minimum, including itself. This preserves the endpoints and decreases absolute values weakly. Each new nonzero increment is a subinterval of its old increment with the same orientation. Indeed a strict increase of a running suffix minimum requires the earlier entry to be the old minimum. The lost absolute length on an edge is thus the absolute increment of the residual sequence, the old entries minus the new ones. For $b<0$ apply the rule to the negatives and then restore signs.

On an edge between $z$ and $r$, the half-width $H(z,r)/2$ saves at least $.809/2$ times the lost length. To see this, write $H(z,r)=h_r(1+\phi(\theta))$, where $\phi(\theta)=\cos\theta+\sin\theta-1$ and $\theta=|\arctan z-\arctan r|$. The angle decreases by at least the lost length divided by $1+T^2$. The multiplier $h_r$ can only decrease.

Let $\alpha=\arctan(1/9)$, and let $\theta,\theta'$ be the original and reduced differences of angles on the edge in question. Then $0\le\theta'\le\alpha$, $\theta'\le\theta\le2\alpha$. On this range $\phi'(x)=\cos x-\sin x$ is decreasing and concave. Its average on $[\theta',\theta]$ when nondegenerate is at least the mean of the endpoint values, hence at least $(\phi'(\alpha)+\phi'(2\alpha))/2$. Accounting for the conversion between slopes and angles, a lower bound is
$$
 \frac1{2(1+(1/9)^2)}
 \left(\frac{1-1/9}{\sqrt{1+(1/9)^2}}+
       \frac{1-2(1/9)-(1/9)^2}{1+(1/9)^2}\right)>.809 ,
$$
as is seen even using $\sqrt{1+(1/9)^2}\le1+(1/9)^2/2$.

### A bound from one wall

Define, for signed slopes,
$$
 F_t=h_t-1,\qquad B_t=(1+t-h_t)/2,\qquad
 w_t=B_t/h_t,\qquad d_t=(1-(1-t)/h_t)/2.
$$
Thus $w_t=w(t)$ for $t\ge0$. The quantity $d_t$ is distinct from the unit-chord deficit. Direct calculation using $F_t=t^2/(1+h_t)$ gives
$$
 |w_t|,|d_t|\le .528|t|,\quad .498t^2\le F_t\le t^2/2,
 \quad 1/h_t>.993 .
$$
$$
 d_t+w_t=t/h_t,\quad B_t-w_t=F_t w_t,\quad
 F_t-t d_t=-F_t w_t,\quad w_t+t d_t=(t+F_t)/2 .
$$

Read any occupied ray from its wall up to tile $i$. Choose the transverse direction so its terminal slope is $q_i\ge0$. Write the tile slopes as $z_j$, the separating slopes as $r_j$ and set $r_0=0$, $r_i=z_i=q_i$. Adding the wall inequality and the separating inequalities on the ray gives
$$
 u_i+q_i v_i-B_{q_i}>
 \sum_{j=1}^i\left(\frac{H(z_j,r_{j-1})+H(z_j,r_j)-2}{2}
 +(r_j-r_{j-1})(v_j-1/2)\right).
$$
Indeed the terminal outgoing half-width contributes $F_{q_i}/2$ beyond half a unit, and the added transverse term is $q_i(v_i-1/2)$.

Reduce the list $0,z_1,r_1,\ldots,z_i,r_i$ as above. The transverse sum can deteriorate by at most $.525/2$ times the residual variation after subtracting the midpoint of the transverse-offset range. This subtraction is valid since the residual vanishes at both ends. The half-width saving more than covers this. For reduced incoming, tile and outgoing slopes $0\le p\le z\le t$ the individual summand expands to
$$
 L=F_z+(v_j-d_z)(z-p)+(v_j+w_z)(t-z).
$$
It is at least $F_p+(v_j-F_z/2)(t-p)$. Indeed subtract $(v_j-F_z/2)(t-p)$ and drop the nonnegative outgoing remainder. The rest is affine in $p$, nonnegative at zero by $F_z-zd_z+zF_z/2=F_z(z/2-w_z)\ge0$, and equal to $F_z$ at $p=z$. Use convexity of $F_p$ between these endpoints.

Let $M=\max(0,\max_{j<i}(-v_j+F_{q_j}/2))$, omitting the inner maximum when empty. Earlier tiles contribute at least $-Mp$ where $p$ is the reduced incoming slope at $i$. At the last tile $z=t=q_i$.

Put $q=q_i$, so $0\le p\le q$. Let $\delta$ be the largest absolute difference between an original and reduced slope in the interleaved list, including separating normals. The residual starts and ends at zero, so its total variation is at least $2\delta$. Width savings minus the cost of the transverse terms therefore amount to at least $(.809-.525)\delta=.284\delta$. Keeping this term and using the last tile contribution above gives
$$
 u_i>w(q)+p(d_q-v_i-M)+.284\delta.
$$
The endpoint lower bounds at $p=0,q$ are
$$
 .469q+.284\delta,\qquad
 (.5-v_i-M)q+F_q/2+.284\delta, \tag{2}
$$
using $w_q+q d_q=(q+F_q)/2$. Keeping $F_q/2$ here is important. For a transverse span bound $S$ including zero we have $v_i+M\le S+(1/9)^2/4<S+.004$.

**Interior transverse rank.** Here $S=.473$ works. Hence $u_i>.023q+F_q/2$.

**Extreme transverse rank with inward transverse direction.** Here $v_j=V_j$ and $M=0$ by (1). Substituting $v_i<.467+.525q$ into (2) gives $u_i>.002q$, since $.033-(.525-.249)(1/9)>.002$. If $u_i\le F_q/2$, the second endpoint in (2) requires $v_i>.5$.

**Extreme transverse rank with outward transverse direction.** Here $v_j=-V_j$. All reduced tile slopes are at most $q$, so every original magnitude $q_j\le q+\delta$. Using (1) and $V_i>.469q$ gives
$$
 v_i+M\le .467+(.525-.469)q+(1/9)^2/4+.525\delta
 < .477+.525\delta.
$$
Since $.284>.525(1/9)$, the saved variation in (2) pays for the last term. Thus $u_i>.023q+F_q/2$.

The two coordinate displacements of each tile therefore point strictly towards the corresponding vacancies. Write $U_{ia}$ for the magnitude along axis $a$. We have shown
$$
 U_{ia}>.002 q_i,\qquad
 U_{ia}\le F_{q_i}/2\quad\Longrightarrow\quad U_{i,1-a}>.5 . \tag{3}
$$

## 2. Signs and gaps

On every adjacent diagonal both coordinate differences oriented from one cell towards the other are between $1-6d$ and $1+2(.525)$. For the lower bound the two inward directions use a total of six ranks. Each forward normal therefore projects positively since $1-6d>2.050/9$.

For each adjacent diagonal pair whose offsets point towards one another on both axes, choose one of the two axes on which a separating side normal occurs. Each choice gives an ordinary chain of six cells, obtained by joining the two rays on that axis from the walls to the respective tiles. They cover one cell in each longitudinal rank, because the two joining cells occupy consecutive ranks. In each part, the first coordinate points along its ray from the wall towards the join. The second points towards the other part. These frames differ by a half turn. The local slope $t$ equals $\sigma\zeta_i$ where $\sigma$ is the chain sign. It is the vertical step for a horizontal chain read left to right and minus the horizontal step for a vertical chain read bottom to top.

Write $(u,v)$ for signed offsets in these axes, so $u>0$. A favourable tile has $v>0$ and an adverse tile has $v<0$. The ordinary joining tiles are both favourable.

### A preliminary restriction on every chain

A chain can also arise when the offsets point towards one another on the separating axis only. Call these chains auxiliary. In both kinds, add the strict separation and wall inequalities as in section 5 below.

We claim that any actual six-tile chain of either kind satisfies
$$
 U_{ia}<.174\qquad\text{on its longitudinal axis }a. \tag{4}
$$
Use the strict chain sum from section 5, shortening the part that contains tile $i$ to start at a virtual wall against $i$. This is an algebraic use of the support of $i$, and does not require the other tiles to lie on one side of that line. If the tile is the $n$th from its wall, the virtual wall is at $n-1+U_{ia}-w(q_i)$ from that wall. Subtracting the nominal width of the retained tiles shows the shortened sum is strictly less than $w(q_i)-U_{ia}$. Apply the monotone reduction to both parts, which have a common terminal separating slope $b$ at the join. The reduced sum is a lower bound by section 1 above.

For $b\ge0$, at each reduced step $0\le p\le z\le t\le b$ the lower bound in section 1 is
$$
 L\ge F_p+(v_j-F_z/2)(t-p)\ge-.529(t-p)
$$
since $|v_j|<.525$ and $F_z/2<.004$. For $b<0$ change sign on the reduced slopes and replace $v_j$ by $1-v_j$ as in section 5. This gives an even stronger nonnegative bound. On each part the increments sum to $|b|\le T$. Consequently
$$
 U_{ia}<w(q_i)+2(.529)T\le (.5+1.058)(1/9)<.174.
$$
By (3) and (4) every member of an actual chain has $U_{i,1-a}>F_{q_i}/2$. In particular $q_iU_{i,1-a}>F_{q_i}w(q_i)$ for $q_i>0$.

### Gaps

Set $P=u+tv-B_t$ and $E=P-.12(-t)_+$, where $x_+=\max(x,0)$. A favourable tile with $t\le0$ has $E>0$. To see this, reflect the transverse direction in the one-wall bound with $q=-t$, so the signed transverse offset there is $-v$. In its reduced sum every term is bounded below by $-(.525+.004)$ times its nonnegative slope increment. Thus
$$
 u-qv-B_q>-.529q,\qquad P=u-qv-B_{-q}>.471q.
$$
A favourable first tile at a wall has $E>0$ also for $t>0$, since $u>w_t$ and $tv>F_t w_t$ on the chain by (3) and (4).

### Transport

For a step from slope $s$ to slope $t$, at least one of the following holds, depending on which side normal separates.
$$
 P_t-P_s\ge F_t-(t-s)(d_t-v_t)+(s-t)_+/h_t, \tag{5}
$$
$$
 P_t-P_s\ge F_t+(t-s)(w_s+v_s)+(s-t)_+/h_s. \tag{6}
$$
For a diagonal join, if the tile of slope $s$ supplies the normal, then
$$
 P_s+P_t\le -(s-t)(w_t+v_t)-(t-s)_+/h_t. \tag{7}
$$
These are expansions of the separating-axis inequalities. For (5) project $(1+u_t-u_s,v_t-v_s)$ onto $(1,s)$ and for (6) onto $(1,t)$. For (7) project $(1-u_s-u_t,1-v_s-v_t)$ onto $(1,s)$. In each case use the full projected width $H(z,r)=(1+zr+|z-r|)/h_z$ for slope $z$ on normal $(1,r)$.

At an ordinary join $E_s+E_t\le0$. Indeed in (7) the right side is nonpositive if $s<t$. Otherwise a positive term requires $t<0$ and is at most $2T\cdot .528 |t|<.12|t|$.

We may record a coordinate of a chain tile when $E\le0$ in the frame with that coordinate first and both axes pointing towards their vacancies. This forces $t>0$ and
$$
 u\le B_t-tv<w_t. \tag{8}
$$
An adverse tile whose transverse coordinate has already been recorded will be called marked in the following transport argument. In its current frame it has offsets $(u,-V)$ and its recorded frame has offsets $(V,u)$. The latter frame differs by a quarter turn, preserving $t$. Thus $t>0$ and $V<w_t$.

For a marked adverse tile use the modified gap $E+F_t$. For favourable tiles use $E$. The following properties apply on a chain to any run of tiles of these two types.

* The starting gap is positive if the run begins at a wall. For a marked start the modified gap is greater than $w_t-tw_t-B_t+F_t=F_t^2/h_t$.
* The gaps are nondecreasing. To see this, if $t<s$, each step bound gives at least $F_t+.40(s-t)$ using $1/h_t>.993$, $|v|<.525$ and $|w_s|,|d_t|<.059$. This covers the penalty and any loss of $F_s$, since $|F'|\le1/9$. If $s\le t\le0$, both cells are favourable and $d_t\le0$. The penalty gain $.12(t-s)$ covers $|w_s|(t-s)$.
* For $0\le s\le t$, (6) suffices because $w_s+v_s\ge0$ and $F_t\ge F_s$. In (5) with a favourable target the gain is at least $F_s$ by convexity of $F_s$ as a function of $s$. At $s=t$ there is equality in the bound and at $s=0$ the gain is at least $tv_t-F_t w_t\ge0$. With a marked target the gain including its modification is at least $2F_t-(t-s)t/h_t\ge F_s$. Indeed $2F_t-t^2/h_t=F_t^2/h_t$ and $st/h_t\ge F_s$.
* For $s<0<t$, the gain of $.12|s|$ in the penalty covers the extra loss relative to $s=0$ in (5), since $d_t-v_t\le t/h_t$ for either target. In (6) it covers $(t-s)|w_s|$.

At least one ordinary joining gap is nonpositive. Walk back along that part as long as tiles are favourable or marked. Every tile so visited has nonpositive modified gap and strictly positive local slope. There must be a first unmarked adverse tile before the wall is reached. Consequently every ordinary chain needs at least one adverse tile whose transverse coordinate is unrecorded and whose strictly later tiles on its part all permit the required slope sign. The function `propagate` discards impossible choices and forces the sign on every tile common to all remaining lists of later tiles. Every favourable tile in this intersection also has its longitudinal coordinate recorded. These deductions may be iterated. If any chain has no choice left the assignment is impossible.

## 3. Extra diagonal separations

Take a tile $B$ with a recorded longitudinal coordinate. Reflect axes as necessary so it moves right and down. Its offsets are $(u,-V)$ and its slope in the right/up frame is $-a$ with $a>0$. We have $u+aV\le B_a$. Let $D$ be one cell down and left. Suppose $D$ moves right and up, with an entirely favourable horizontal ray. Use offsets $(x,y)$ and slope $p$ there.

For an entirely favourable ray that has not been established to lie on a chain, we still have $E>0$ at every tile. Induct from its wall. At each tile with transverse displacement greater than $F_q/2$, use the usual start or transport proof. Otherwise (3) makes the longitudinal displacement exceed $.5$, so the definition gives $E>0$ directly from $|tv|<(1/9)(.525)$, $|B_t|\le (1/9+(1/9)^2/2)/2$ and the penalty bound.

Use the one-wall bound in section 1 on each vertical ray to obtain coefficients $f,g$ with $.002\le f,g\le .469$, $V>fa$ and $y>g|p|$. A span bound is the sum of the largest known horizontal displacement bounds of each sign on the ray, counting a missing sign as zero. For a span bound $S$ take the larger of $.002$ and $\min(.469,.496-S)$. At a wall start use $.469$.

We claim that the diagonal $D,B$ must separate vertically whenever
$$
 y\le .49,\qquad \min(f,g)>.028,\qquad
 4(f-.028)(g-.028)>(.528-f)^2.
$$

The record gives $w_a-u>(f-.028)a^2$. A horizontal normal of slope $-a$ cannot separate because it would require $u+aV\ge x+a(1-y)>a/2$, using $y<.5$.

A horizontal normal of slope $p$ requires
$$
 u\ge x-p(1-V-y)+w_a+F_p/2+p(1-a)/(2h_a)+(-p-a)_+/h_a .
$$
This follows by expanding the supports, using $|p+a|=p+a+2(-p-a)_+$. For $p=-r\le0$ the record would give
$$
 F_a w_a\ge aV+r(1/2-y-V)+(r-a)_+/h_a\ge a\min(V,1/2-y).
$$
Indeed the middle expression is affine in $r$ on either side of $a$ and increasing above $a$. The last bound exceeds $.028a^2$ since $V>.028a$ and $1/2-y\ge.01>.028a$. But $F_a w_a\le.028a^2$.

For $p>0$ the right side of the separating inequality is $w_a+E_D+p(V-d_a)$. We have $E_D>(g-.028)p^2$. For a wall start this follows from $py-F_pw_p$. Otherwise the preceding gap is positive and the final favourable step into $D$ contributes at least $py-F_pw_p$ in (5) when $0\le s\le p$ and $d_p\ge y$. If $d_p<y$, or (6) applies with $s\ge0$, the bound $F_p$ suffices. Negative or larger preceding slopes are handled by the penalty estimates of section 2. Thus horizontal separation would imply
$$
 (f-.028)a^2+(g-.028)p^2<(.528-f)ap,
$$
which contradicts the stated criterion.

The two vertical rays now give an auxiliary chain of six tiles. Its joining tile $B$ is adverse. This rule is activated only after suitable displacement bounds have been established. This argument applies in all reflected or interchanged frames.

## 4. Bounds stored by the verifier

The following letters denote normalized quantities. The program stores upper bounds for them. Write $c=5/6$. Here $k$ counts the further ranks toward the vacancy side, including those beyond the vacancy, and axes 0 and 1 denote horizontal and vertical respectively. For a tile $i$, coordinate $a$, and sign $s=\pm1$ put
$$
 Q_i=q_i/T,\qquad Z_{i,s}=(s\zeta_i)_+/T,\qquad
 A_{ia}=U_{ia}/T.
$$
Define the positive and negative parts of the displacement beyond wall clearance, and a quantity that includes the opposite tilt,
$$
 X_{ia}=(U_{ia}-w(q_i))_+/T,\qquad
 Y_{ia}=(w(q_i)-U_{ia})_+/T,
$$
$$
 K_{ia,s}=\big(U_{ia}-w(q_i)+c(-s\zeta_i)_+\big)_+/T .
$$
Here $A$ is called `U` in the program. The definitions give the following bounds.
$$
 Q_i=\max_s Z_{i,s},\quad
 A_{ia}\le\min(21k/20-.469,\ X_{ia}+Q_i/2),\quad Y_{ia}\le .498Q_i,
$$
$$
 X_{ia}\le K_{ia,s}\le X_{ia}+c Z_{i,-s},\qquad
 Z_{i,-s}\le(K_{ia,s}+Y_{ia})/c .
$$
At a wall start $Y=0$. A recorded coordinate has $X=0$ by (8). A forced sign excludes its opposite. Initially $Z\le1$, $A,X\le5$ and $K\le6$.

### Using the unit chords

Fix a coordinate and a tile $i$. The colour argument pairs it to a tile $j$ in the next rank in the direction in which $i$ moves. If $j$ moves in the same direction, set $e=1$, otherwise $e=-1$. The disjoint chord intervals imply
$$
 U_{ia}\le d(q_i)/2+e U_{ja}+d(q_j)/2 .
$$
Use $d(q)/2-w(q)\le q^2/2$ and $d(q)/2+w(q)=q/h_q^2\le q$. Consequently
$$
 X_{ia}\le Q_i^2/18+
 \max\left(0,\ \max_{j:e=1}(X_{ja}+Q_j),\
               \max_{j:e=-1}(Y_{ja}+Q_j^2/18)\right). \tag{9}
$$
An empty inner maximum is omitted. The proof uses all tiles in the next rank as possible partners.

### Consecutive axial steps

Consider an occupied axial step from $i$ to $j$ towards the vacancy. Let $G$ be the excess over one of the sum of the two half-widths on the separating normal. For local slopes $z,t$ and supplying slope $r$, this is $(h_r+H(r',r))/2-1$ with $r'$ the other slope. We have $G\ge .455 |z-t|$. In addition
$$
 G\ge |w(|z|)-w(|t|)|,\qquad G\ge\psi(t)-\psi(z),
 \qquad\psi(z)=w(|z|)-c(-z)_+. \tag{10}
$$
For the first inequality put $\phi(u)=\cos u+\sin u-1$ and $\theta=|\arctan z-\arctan t|$. Then $G=h_r(1+\phi(\theta)/2)-1\ge\phi(\theta)/2$. For magnitudes $a\ge b\ge0$ of the two slopes, increasing concavity of $\phi$ on $[0,2\arctan T]$ and $\phi(0)=0$ give
$$
 \phi(\theta)\ge\phi(\arctan a-\arctan b)\ge\phi(\arctan a)-\phi(\arctan b)=2(w(a)-w(b)).
$$

For the second inequality of (10), the only new same-sign case is two negative slopes. There $0\le\psi'\le .404$ since $w'(q)=(1-q)/(2h_q^3)$ lies in $[.43,.5]$. A transition from positive to negative gives a nonpositive right side. For $z=-a$, $t=b$ with $a,b\ge0$, the expressions for $G+w(a)-w(b)$ are
$$
 F_a/2+w(a)+a(1-b)/(2h_b),\qquad
 2w(a)+b(1-a)/(2h_a)+F_b/2-w(b).
$$
Both exceed or equal $ca$. For the first use $(1-b)/(2h_b)\ge .44$. For the second use $(1-a)/(2h_a)\ge .5-.528a$, $b\le1/9$ and $w(a)\ge .469a$.

Let $\Delta_{ij}$ bound the positive part of the normalized transverse term $r(v_j-v_i)/T$ in the step, for either owner. The step and (10) imply
$$
 X_{ia}\le X_{ja}+\Delta_{ij},\quad
 Y_{ja}\le Y_{ia}+\Delta_{ij},\quad
 K_{ia,s}\le K_{ja,s}+\Delta_{ij}\quad (s=\pm1). \tag{11}
$$
For the last inequality use $z=s\zeta_i$, $t=s\zeta_j$, reversing the transverse coordinate if needed. The transverse product does not depend on this reversal.

To calculate `drift`, orient the longitudinal coordinate from $i$ towards $j$ and choose the transverse coordinate so that the local slopes equal the global ones. The sign of this transverse basis vector along the other board axis is $(1-2a)$ times the sign of the longitudinal motion. In these coordinates the signed transverse offsets $v_i,v_j$ have known signs. Use the maximum over $s=\pm1$ of
$$
 \frac1{9}\max(Z_{i,s},Z_{j,s})
 \big((s v_j/T)_++(-s v_i/T)_+\big).
$$
Each positive part is bounded by the appropriate $A$ or by zero according to its sign. This works also for the next diagonal calculation.

### Other adjacent diagonals

Sometimes both possible separation axes are examined for another diagonal. On an axis where the offsets point towards one another we obtain an auxiliary chain. If both offsets point along the step from $i$ to $j$, let $s$ be the multiplier making local slopes $z=s\zeta_i$ and $t=s\zeta_j$ in the frame whose positive directions point towards $j$ on both axes. If the diagonal has board slope $d_0=\pm1$, then $s=(1-2a)d_0$.

For a normal supplied by either tile, $r-G\le (z+t)/2+.045(q_i+q_j)$ because $G\ge .455|z-t|$. Projecting the diagonal difference gives
$$
 U_{ia}-U_{ja}\le r-G+T\Delta_{ij}.
$$
Now $z/2-w(q_i)+c(-z)_+\le .031 q_i$ and $t/2+w(q_j)-c(t)_+\le q_j/6$. Thus
$$
 K_{ia,s}\le K_{ja,-s}+\Delta_{ij}+.076 Q_i+.212 Q_j. \tag{12}
$$
If the offsets point away from each other on an axis, this diagonal is skipped. All these statements are necessary conditions only. When the separating axis is unknown both choices must be excluded.

## 5. Retaining the excess over wall clearance

This section gives the chain bounds used by the computation. A chain has a choice of longitudinal axis $a$ and sign $\sigma$. An ordinary chain joins two favourable tiles. An auxiliary chain has at least one adverse joining tile. In both cases each longitudinal rank occurs once and the nominal transverse coordinates of the two parts differ by one.

Let the first part have lower transverse rank in our chosen frame. Read the six tiles from the first wall to the opposite one, with tile slopes $z_i$, separating slopes $r_i$, $r_0=r_6=0$, and actual transverse coordinates $y_i$. Adding the two wall and five separating inequalities gives
$$
 0>\sum_{i=1}^{6}
 \left(\frac{H(z_i,r_{i-1})+H(z_i,r_i)-2}{2}
            +(r_i-r_{i-1})y_i\right).
$$
Subtract the midpoint of the two nominal transverse ranks from all $y_i$. Read the second part in reverse order, reversing both axes. Both parts now run from their walls to the join, with initial slope zero and common terminal slope $b$. The transverse coefficients are $v_i-1/2$ where $v_i$ is the signed transverse offset in the frame of its part.

Apply the monotone reduction in section 1 on each part. The joining slope $b$ must be positive. If $b=0$ the reduced sum is zero. For $b<0$ negate the reduced slopes and replace $v_i$ by $1-v_i$. The one-tile lower bound of section 1 yields a nonnegative sum since $1-v_i>.475$. In both cases the original sum could not have been strictly negative. These facts apply also to auxiliary chains.

For a tile let $p,z,t$ be the reduced incoming, tile and outgoing slopes. They satisfy $0\le p\le z\le t\le b$, with $p=0$ at the wall and each subsequent $p$ equal to the preceding $t$. The reduced cost is
$$
 L=F_z+(v_i-d_z)(z-p)+(v_i+w_z)(t-z). \tag{13}
$$
Here $z\le q_i$ and a positive $z$ implies that the original tilt had sign $\sigma$.

Let $\delta$ be the largest absolute difference between any original and reduced slope in either interleaved sequence, including separating normals.

### Favourable and adverse tiles

For a favourable tile $v_i=U_{i,1-a}>F_{q_i}/2$, we have
$$
 L\ge F_p,\qquad L\ge .442z^2-TY_{i,1-a}z. \tag{14}
$$
For the first inequality drop the nonnegative outgoing term and use convexity of $F_p$ for $0\le p\le z$. The two endpoint checks are $F_z+z(v_i-d_z)=zv_i-F_z w_z\ge0$ and $F_z=F_z$. For the second inequality use $v_i\ge w_z-TY_{i,1-a}$, $d_z-w_z=1-1/h_z\le z^2/2$ and $.498-1/18>.442$.

For an adverse tile of an ordinary chain, $v_i=-U_{i,1-a}$. The excess that must be paid for lies beyond $w_z$. Indeed,
$$
 U_{i,1-a}\le w_z+T X_{i,1-a}+\delta/2
$$
since $w$ has derivative at most $1/2$. Replace the transverse magnitude by $w_z$ for the moment. The resulting cost is
$$
 F_z-\frac{z}{h_z}(z-p)=\frac{zp-F_z}{h_z}
 \ge F_p-F_z+.49p^2,
$$
because $1/h_z>.993$, $p\le z$ and $F_p\le p^2/2$. Restoring the excess gives
$$
 L\ge F_p-F_t+.49p^2+(F_t-F_z)
      -(T X_{i,1-a}+\delta/2)(t-p). \tag{15}
$$
Here $F_t-F_z\ge .49(t^2-z^2)$ by integration of $F'_r=r/h_r$.

For an adverse tile of an auxiliary chain use the simpler estimate
$$
 L\ge F_p-\big(U_{i,1-a}+F_{q_i}/2\big)(t-p). \tag{16}
$$
Indeed subtract $(v_i-F_z/2)(t-p)$ from (13). The nonnegative outgoing remainder can be dropped. The rest is affine in $p$, nonnegative at zero by $F_z-zd_z+zF_z/2=F_z(z/2-w_z)\ge0$, and equal to $F_z$ at $p=z$. Interpolation gives at least $pF_z/z\ge F_p$ for $z>0$. At zero the result holds directly.

### Summing the charges

Assign an adverse tile the height $X_{i,1-a}$ in an ordinary chain, or $A_{i,1-a}+Q_i^2/36$ in an auxiliary chain. Give it a cutoff equal to the least $Z_{j,\sigma}$ over strictly later tiles on its part. For an adverse joining tile instead use the larger of the two joining $Z_{j,\sigma}$. This bounds $b/T$ because one joining tile supplies the normal.

On each part, take the maximum of zero and the heights whose cutoffs reach $x$. Integrate this maximum for $0\le x\le1$ and let $R$ be the sum of the two integrals. These are integrals of step functions. Sorting the cutoffs gives their exact values for the stored bounds. The intervals $[p/T,t/T]$ have disjoint interiors on each part and lie below their respective cutoffs by monotonicity of the reduced slopes. Thus $RT^2$ pays for all the products of height and increment in (15)–(16) apart from the residual term.

Use the following bound $S_*$ on the transverse spans of the two parts. On each part add the largest available normalized upper bound for each sign of transverse displacement, using zero for an absent sign. Take the larger of the two results, multiply by $1/9$ and round upwards. The smaller of this and $.525$ is $S_*$. Define $\gamma=.753-S_*\ge.228$.

Let $\delta_j$ be the maximum absolute difference of original and reduced slopes on part $j$. Its residual variation is at least $2\delta_j$ since both endpoint residuals vanish. The reduction and transverse error together save at least $(.809-S_*)\delta_j$ on this part. In (15) replace $\delta/2$ by $\delta_j/2$ there. Since the increments on one part sum to the common terminal slope, at most $T$, this costs at most $\delta_j/18$. The remaining saving is at least $\gamma\delta_j$, so the total saving is at least $\gamma\delta$ where $\delta=\max_j\delta_j$. This reasoning applies equally to the shortened sum starting at a virtual wall, because dropping tiles cannot increase the span bound.

On an ordinary part, for every nonterminal tile retain the base amount $F_p-F_t$ and for the terminal tile $F_p$. These terms telescope to zero. The nonnegative remainders include $.49p^2$ and $F_t-F_z$ at every adverse tile, and $F_t$ at every nonterminal favourable tile. On an auxiliary part simply retain $F_p$ at each tile. In particular $R=0$ is impossible.

### Consequences at a tile

1. Set $C=R/(9\gamma)$. On either kind of chain, $Z_{i,-\sigma}\le C$, since an opposite tilt reduces to zero and $\gamma\delta\le RT^2$.

2. Start the sum at any tile $i$ by omitting the earlier tiles of its part and placing a virtual wall against its outward side. Measured from the original wall, this auxiliary wall is at $n-1+U_{ia}-w(q_i)$, where $n$ counts the position of $i$ from one on its part. Subtracting the nominal width of the retained tiles from the remaining span gives $w(q_i)-U_{ia}$. Hence the original shortened sum is strictly less than this quantity. Only the support at $i$ is needed here. The proof above applies with the same terminal slope, the same later-tile cutoffs, and a charge at most $RT^2$. The new residual maximum is at least $q_i$ if the sign is opposite. Therefore
$$
 U_{ia}-w(q_i)+\gamma(-\sigma\zeta_i)_+ < RT^2.
$$

It follows that $X_{ia}\le R/9$ and $K_{ia,\sigma}\le R/9+(5/6-\gamma)C=(5/6)C$, since $5/6-\gamma>0$.

3. For an ordinary chain a tile at least two positions before the join has $.49z^2\le RT^2$, by the next nonterminal tile's remainder. This holds also for a favourable penultimate tile by its own remainder. For an adverse penultimate tile, $z/T$ is at most the joining tile's $Z_{j,\sigma}$ by monotonicity.
4. For an ordinary joining tile $i$, put $B=Z_{j,\sigma}$ if its immediate predecessor $j$ is adverse, else $B=0$. The terminal lower bound in (14) can be used instead of $F_p$, at the cost of subtracting $F_p$. The preceding nonterminal remainder pays this in full if favourable, or pays at least $F_p-F_{z_j}$ if adverse. If there is no predecessor then $p=0$. Hence
$$
 .442(z/T)^2\le R+B^2/2+Y_{i,1-a} Z_{i,\sigma}. \tag{17}
$$
5. For an auxiliary chain (17) holds with $B=0$ at every tile. At favourable tiles use (14) directly. At adverse tiles the rectangle defining the charge has height at least $U_{i,1-a}/T\ge .469z/T-Y_{i,1-a}$ and width at least $z/T$. Its area is at most $R$, giving the required estimate.

Every upper bound on the reduced $z/T$ from points 3–5 gives an upper bound on $Z_{i,\sigma}$ by adding $C$, since the original and reduced slopes differ by at most $\delta$. All these updates only decrease previously established upper bounds.

## 6. Exhaustive check

The file `grid12.py` constructs all the chains. The word $p$ lists the vacant column in each row. Reflections and transposition give the images obtained by reversal, entrywise complementation $x\mapsto5-x$ and permutation inversion. Among all $6!$ words the checker keeps the least image of each orbit. For each representative it enumerates all axis choices for all opposing diagonals, without assuming that any two choices agree.

First the sign and gap deductions in section 2 are repeated until no further deduction applies or a contradiction is obtained. The verifier then applies sections 3–5 to each surviving assignment. The checker uses the extra chain of section 3 only when both the displacement and quadratic tests pass. The lower coefficients are rounded down by rounding the span bound up before subtraction. A contradiction follows if $R=0$ on a chain or all $Z$ bounds are strictly less than one, because by definition $\max_{i,s} Z_{i,s}=1$.

After 24 rounds of updates a remaining assignment may split on an additional diagonal as in section 4. Both options have to result in contradictions. The branch score is used only to order this search. Failure to find a suitable split, reaching the search limit or leaving an open branch gives an unresolved assignment and the program fails.

The program stores upper bounds in units of $1/D$ for $D=10^7$, with areas $R$ stored in units of $1/D^2$. Products are computed before division, `up` rounds division upward, and `root` uses one more than the integer square root of the rounded-up quotient. Thus the bounds are outward rounded throughout. No floating-point computations or external solver are involved.

The additional chain in section 3 uses the code variable L for tile $D$. Its vertical displacement is bounded by the stored upper estimate for $A$ multiplied by $1/9$. In the code, span is the larger normalized sum for the two parts in units of $1/D$, delta represents $\gamma$ in the same units, and C is the upward-rounded slope correction. The fixed coefficient $.488$ used in scoring additional splits affects order only.

With both Python files in one directory run the following command using Python 3.9 or later.

```sh
python3 ninth.py
```

The check gave the following counts.

| Test | Count |
|---|---:|
| Symmetry representatives | 115 |
| Ordinary axis assignments | 6,656 |
| Excluded by signs and recorded gaps | 4,990 |
| Excluded by bounds without branching | 1,655 |
| Excluded after further diagonal splits | 11 |
| Binary splits across these eleven searches | 54 |
| Unresolved assignments | 0 |

This exhausts the possibilities under the slope hypothesis and proves the theorem, subject to the geometric derivations and the finite check. A packing with a larger tilt remains outside this argument.

Two additional checks are available.

    python3 -B check_ninth.py
    python3 -B all_ninth.py

The first checks rational endpoint estimates. The second runs the same geometric implications over all 720 permutations, without symmetry reduction, and constructs the list of opposing diagonals a second way. Of 40,384 assignments, 31,328 were excluded by signs and gaps and 8,988 by numerical bounds without branching. The remaining 68 needed 400 binary splits. No assignments were unresolved. The two enumerations share their geometric rules, which require separate review.
