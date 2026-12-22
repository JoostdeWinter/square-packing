# A restriction on the vacancy pattern with unrestricted tile orientations

Let thirty closed unit squares lie disjointly in the open board $(0,6)^2$. Write
$$
 K=\sqrt2-1,\qquad b=K/2.
$$
Assume only that each centre coordinate is within $b$ of one of
$1/2,3/2,\ldots,11/2$. This gives a nominal cell for each tile. There is no bound on its angle.

**Proposition.** There is exactly one vacancy in each nominal row and column. Every centre is displaced strictly towards both of its vacancies, and each displacement exceeds $(\sqrt{1+t^2}-1)/2$ where $|t|\le1$ is the absolute slope of a side closest to horizontal. All 60 internal grid edge midpoints are covered. The vacancy permutation belongs to a list of 202 possibilities, or 30 up to the eight board symmetries. In particular every corner cell is occupied, and each corner block of four cells has at least three tiles.

The permutation restriction uses a finite enumeration after the geometric proof. The result is a necessary condition on packings in the specified neighbourhood. A packing of side less than six would give a strict packing on the open board by scaling the centres to side six and retaining the unit squares. In that case the displacement hypothesis is on the scaled centres.

The starting point is the grid and gap argument of the earlier slope-$1/10$ proof. The geometry below works at arbitrary tile angle in the stated neighbourhood. In particular, it allows separators steeper than one in the two rays. The central new estimates are (1) and (3).

## 1. Widths for arbitrary separating normals

Write
$$
 h_t=\sqrt{1+t^2},\quad F_t=h_t-1,\quad
 P(t)=\min(|t|,1/|t|),\quad P(0)=0.
$$
For a tile with side normal proportional to $(1,z)$, $|z|\le1$, its full projected width on $(1,p)$ is
$$
 H(z,p)=\frac{|1+zp|+|z-p|}{h_z}.
$$
Allow any finite real $p$, including transverse side normals rescaled to longitudinal component one.

For $y=\max(|p|,|q|)$ one has
$$
 \min_{|z|\le1}\bigl(H(z,p)+H(z,q)\bigr)
 =h_y+\frac{|1+pq|+|p-q|}{h_y}.
$$
Indeed, the sum is a continuous function of the orientation angle with period $\pi/2$. Between the angles aligned with either normal modulo $\pi/2$, the second derivative is the negative of the sum itself. A minimum is therefore attained at alignment with one of the normals. Writing $G=(|1+pq|+|p-q|)/(h_p h_q)\ge1$, the values are $h_p+h_qG$ and $h_q+h_pG$. Take the smaller. The inequality for $G$ follows by squaring, using $(1+pq)^2+(p-q)^2=h_p^2h_q^2$.

Put $C(z,p,q)=H(z,p)+H(z,q)-2$. We claim
$$
 C(z,p,q)\ge K\bigl(|p-q|+|P(p)-P(q)|\bigr). \tag{1}
$$
Let $x=\min(|p|,|q|)$. If $y\le1$ the minimum of $C$ is $2F_y+(1-y)|p-q|/h_y$. For equal signs, divide by $|p-q|\le y$ when nonzero. The quotient is at least
$$
 \frac{2y}{1+h_y}+\frac{1-y}{h_y}\ge2K.
$$
The expression is nonincreasing by differentiation, since $2(1+y^2)\le(1+y)(1+h_y)$. For opposite signs, $|p-q|\ge y$, so the minimum is at least $2Ky$, again sufficient. Zero denominators are immediate.

Suppose $y\ge1$. At opposite signs with $x=1/y$ the minimum is $h_y+h_{1/y}-2\ge K(y+1/y)$. Indeed for $u=y+1/y\ge2$ the left side equals $\sqrt{u^2+2u}-2$. There is equality at two and its derivative is greater than one. For opposite signs and $x\le1/y$, the desired right side is unchanged and the minimum is nonincreasing in $x$, with slope $(1-y)/h_y$. For $x\ge1/y$ the minimum increases at rate $(1+y)/h_y\ge1$, whereas the right side increases at most at rate $2K<1$ by the Lipschitz bound on $P$. For equal signs the right side is at most $K(y+1/y)$ because $P(x)\le x$. The minimum is smallest at $x=0$, where the opposite-sign calculation also applies. This proves (1).

We shall also need
$$
 H(z,p)\ge h_z+K(|p|-P(p)). \tag{2}
$$
For $|p|\le1$ this follows by expansion. Put $a=|p|\ge1$ and $t=|z|$. With like signs the excess above $h_z$ is $(1+t)(a-t)/h_t\ge a-1\ge K(a-1/a)$. With opposite signs and $at\le1$ the excess is $(1-t)(a+t)/h_t$. It decreases with $t$ in this interval. At $t=1/a$ the excess is $(a-1/a)h_a/(a+1)\ge(a-1/a)/\sqrt2$. For fixed $t>0$ beyond $a=1/t$ the width has derivative $(1+t)/h_t\ge1$, greater than the derivative of $K(a-1/a)$. This proves (2).

## 2. A ray from one wall

Nominal cells have at most one centre by the inscribed disks, since $2b\sqrt2<1$. Every nominal row centreline cuts each tile assigned to that row in a chord of length at least one. Indeed, with $c=\cos\theta$, $s=\sin\theta$, $0\le\theta\le\pi/4$, the chord length at offset $d$ is $\min(1/c,((c+s)/2-d)/(sc))$ when $s>0$ and the line meets the square. This follows by intersecting the two intervals in the tile frame. The threshold $(c+s)/2-sc$ is at least $b$, by writing it as $(1+c+s-(c+s)^2)/2$. The axial case is immediate. Hence each row has at most five tiles. The same holds for columns. Since there are 30 tiles all these counts are five. Each tile contains its nominal centre by the inscribed disk. Chords occur in nominal order.

Read a row from one wall through successive occupied cells until the vacancy. Use the same convention along a column. Write $(u_i,v_i)$ for displacements from nominal centres in the longitudinal and transverse axes. The transverse direction can be chosen either way. The predecessor chords force the incoming longitudinal edge midpoint of tile $i$ to be missed, since the incoming endpoint of its chord lies strictly beyond that midpoint. The outgoing midpoint must then be covered by the unit chord through the nominal centre. Reading from both walls accounts for all five interior midpoints in each line. Thus all 60 midpoints are covered.

For consecutive tiles on a ray, choose a strict separating side normal giving a positive projection of the centre difference. Its longitudinal component is positive. Otherwise the projection on the normalized normal would be at most $2b<1$ since the longitudinal advance is positive, which contradicts separation of the inscribed disks. Write the rescaled normal as $(1,p)$.

At a tile $i$ of slope $z_i$ define
$$
 A_i(q)=2(u_i+q v_i)+H(z_i,q)-1.
$$
If the preceding tile is $j$ and the incoming separator has slope $p$, the separation inequality gives
$$
 2(u_i+p v_i)> A_j(p)+H(z_i,p)-1.
$$
For the first tile take $p=0$, $A_j(0)=0$ by strict wall clearance. Adding the outgoing term yields
$$
 A_i(q)> A_j(p)+C(z_i,p,q)+2(q-p)v_i.
$$
Since $|2v_i|\le K$, (1) gives by induction the uniform estimate
$$
 A_i(q)>K P(q)\qquad(q\in\mathbb R). \tag{3}
$$
The separating inequality at the centre, (2) and (3) now give
$$
 2u_i>K P(p)+H(z_i,p)-1-K|p|\ge F_{z_i}.
$$
This holds on both axes at every tile. In particular an exact diagonal tile is impossible because $F_1=2b$.

## 3. Recording a coordinate

Orient the two coordinate axes at a tile towards its two vacancies. In a frame used for a ray its first coordinate still points towards the vacancy. Its second may point either way. Call the tile favourable if $v_i>0$ and adverse if $v_i<0$. Put
$$
 J_i(q)=A_i(q)-q,\quad
 B_t=(1+t-h_t)/2,\quad
 w_t=B_t/h_t,\quad
 T_t=(1-t)/h_t,\quad W_t=(1+t)/h_t\qquad(0\le t\le1).
$$
A coordinate is called recorded if, with that coordinate first and both axes pointing towards the vacancies, the tile has positive signed slope $t$ and
$$
 J_i(t)=2(u_i+t v_i-B_t)<0.
$$
The two axes cannot both be recorded since interchanging them negates the signed slope. For a recorded coordinate $u_i<w_t$, since $B_t-w_t=F_t w_t$ and $v_i>F_t/2$, $w_t<t/2$.

For a favourable tile and $0\le q\le1$, the inequality $J_i(q)<0$ implies its longitudinal coordinate is recorded. If the tile slope $t\ge0$, the minimum of $J_i$ on this interval occurs at $t$, since its derivative before $t$ is $-T_t+2v_i-1<0$ and afterwards $W_t+2v_i-1>0$. At zero $J_i(0)>0$. For a negative slope $-x$, $J_i$ is affine on this interval and
$$
 J_i(1)>F_x+2/h_x-2+F_x=2F_x^2/h_x\ge0,
$$
so negativity is impossible.

Consider a diagonally adjacent pair whose displacements point towards one another on both axes. Both components of its centre difference in these directions are strictly between zero and one. A separating normal, signed to give a positive projection, must have both components positive since either component alone cannot separate the inscribed disks. Choose the axis bearing the larger component, so the separator is $(1,q)$ in that axis order, $0<q\le1$. The rays from opposite walls to the two tiles total six tiles. On each part choose the transverse axis pointing towards the other part. Their frames differ by a half turn. The two joining tiles $i,j$ are favourable. Projection of $(1-u_i-u_j,1-v_i-v_j)$ gives
$$
 J_i(q)+J_j(q)<0.
$$
Thus at least one of the two longitudinal coordinates is recorded.

## 4. Propagation back to the wall

Call an adverse tile marked when its transverse coordinate is recorded. In the current frame its slope is then $t>0$ and its offsets are $(u,-V)$, with $V+tu<B_t$ and $V<w_t$. Indeed its recorded frame is obtained by a quarter turn, which preserves the signed slope. Write the modified quantity at a positive-slope tile as
$$
 E_i=J_i(t)+\begin{cases}0&\text{favourable},\\2F_t&\text{marked adverse}.\end{cases}
$$
We will track a negative $E_i$ backwards.

### Bound on a marked adverse tile

If a marked adverse tile has $E_i<0$, then $t<3/10$. First note
$$
 2V<t-(1+t)F_t\le .2+.6t-.6t^2\le .35.
$$
The first inequality uses $2u>F_t$ and the next uses $h_t\ge .8+.6t$. From its incoming separation and (3) it follows that
$$
 2u>K P(p)+H(t,p)-1+2pV.
$$
For $0\le p\le1$ the right side is piecewise affine and minimized at zero or $t$. Beyond one it increases since $W_t\ge1>K$. For $p=-a\le0$ it is at least its value at zero. To check this for $0\le a\le1/t$, its excess over the value at zero is $KP(a)+(T_t-2V)a$. For $a\le1$ this is nonnegative. For $1\le a\le1/t$ use $T_t\ge2V(1-t^2)$, from $1/h_t\ge1/\sqrt2>.35(1+t)$. Then $K/a\ge2Vt^2 a$. Beyond $1/t$ the derivative with respect to $a$ is at least $1-K-.35>0$.

Consequently
$$
 E_i>\min\{2w_t-2tV+3F_t-t,\ 4F_t-(1-K)t\}.
$$
The first term is at least $2w_t(1-t)+3F_t-t=2F_t^2/h_t$. The second is nonnegative for $t\ge3/10$ since $4F_t/t=4t/(1+h_t)$ increases and exceeds $1-K$ at $3/10$. This proves the claimed bound.

### A backwards step

Suppose $i$ is favourable or marked, has positive slope $t$, and $E_i<0$. Denote the predecessor by $j$ and the incoming slope by $p$. At the wall put $J_j(0)=0$. From the recurrence of section 2,
$$
 E_i>J_j(p)+C(t,p,t)+(2v_i-1)(t-p)+m_i,\qquad
 m_i=0\text{ or }2F_t. \tag{4}
$$
For $p\le t$ the part after $J_j(p)$ is bounded below by
$$
 2F_t+m_i-L(t-p),
$$
where $L=1-F_t-T_t$ for a favourable tile and $L=2t/h_t$ for a marked tile. Indeed $2v_i>F_t$ in the first case, and $2v_i>-2w_t$ in the second. The width $H(t,p)\ge h_t+T_t(t-p)$ holds also when $1+tp<0$.

In both cases $L\le1-K$. For a favourable tile use $h_t+T_t\ge\sqrt2$, which follows from $h_t^2+1-t=2+t^2-t\ge\sqrt2 h_t$ (the function $h_t+T_t$ has derivative $(t^3-1)/h_t^3$). For a marked tile use $t<.30$. When $p\le0$, the constant $2F_t+m_i-Lt$ is nonnegative since $1-F_t-T_t\le t/h_t$ and $2F_t\ge t^2/h_t$. Moreover $J_j(p)\ge (1-K)|p|$ because $u_j>0$, $H\ge1$ and $2v_j\le K$. This contradicts $E_i<0$, also excluding a wall start.

For $0\le p\le t$ the part after $J_j(p)$ in (4) is at least $2F_p$. This follows by concavity after subtracting $2F_p$, checking $p=0,t$. For $t\le p\le1$ the part is at least $2F_t+(2-K)(p-t)\ge2F_p$ since $W_t\ge1$, $2v_i\le K$ and $2F'\le\sqrt2$ on this interval.

Assume $0<p\le1$. We have shown
$$
 J_j(p)+2F_p<0.
$$
If $j$ is favourable it must be recorded, so its slope $s$ is positive and $E_j<0$. If $j$ is marked then $s>0$ and $J_j(p)+2F_p\ge J_j(s)+2F_s=E_j$. For $p\ge s$ the derivative of $J_j$ is $2(w_s-V_j)>0$. For $p\le s$ its decrease per unit is $1+T_s+2V_j\ge h_s+T_s\ge\sqrt2$, enough to pay for the derivative of $2F_p$. Thus again $E_j<0$.

If $p>1$, the part after $J_j(p)$ in (4) is at least $(2-K)(p-t)$. The function $H(z_j,p)$ is nondecreasing beyond one by expansion, so $J_j(p)\ge J_j(1)-(1+K)(p-1)$. Since $2-K>1+K$, we get $J_j(1)<0$. A favourable predecessor would have positive slope and a marked predecessor also has positive slope. Neither positive slope, including that of the current tile, can supply a side normal with slope $p>1$, since its perpendicular has negative slope. This leaves only an unmarked adverse predecessor.

We have proved the following implication. Starting at a recorded coordinate and reading back along its ray, there must be an unmarked adverse tile before the wall. All tiles strictly after it have positive slope in that frame. Each favourable tile strictly after it has its longitudinal coordinate recorded. These conditions apply to every recording, independently of how it was inferred.

## 5. Counting the surviving choices

Run `python3 count.py` with `grid.py` in the same directory. The latter is the combinatorial file from the earlier slope-$1/10$ calculation. The preceding argument supplies its sign and recording implications under the new hypothesis. The code uses zero-based coordinates, recording the vacant column in each row from bottom to top.

For every opposing diagonal pair, take the two choices of separating axis from section 3. For each assignment the first test is the previous `propagate` routine. Each chosen chain must have some unmarked adverse tile satisfying section 4. Remove candidates whose later tiles conflict with known signs. All later tiles common to the surviving choices receive the required sign and, when favourable, a recording. Repeat until stable or a chain loses every candidate.

The second test explicitly chooses one of the two possible joining records for each chosen chain. For every current record, walk back through favourable tiles, recording their longitudinal coordinates, and through adverse tiles already marked transversely. Stop at an unmarked adverse tile. Reaching the wall or recording both axes of a tile is a contradiction. Iterate on any new records. This is only a necessary condition, since a proposed unmarked tile may be geometrically impossible for other reasons.

| Enumeration | Permutations | Axis choices | After propagation | After branching | Remaining permutations |
|---|---:|---:|---:|---:|---:|
| Up to symmetry | 115 | 6,656 | 1,666 | 1,665 | 30 |
| All | 720 | 40,384 | 9,056 | 9,052 | 202 |

The surviving representatives and counts are listed in `count.log`. Inspection of the list and its eight symmetries gives the corner claim. The check of that claim is included in the script. Neither the membership of a permutation nor the survival of a choice implies feasibility.
