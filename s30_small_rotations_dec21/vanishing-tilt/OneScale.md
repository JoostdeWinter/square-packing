# A neighbourhood of the grid for thirty unit squares

**Theorem.** There is an $\varepsilon>0$ with the following property. Suppose thirty unit squares with disjoint interiors lie in an axis-aligned square of side $L$. If each tile has a side of absolute slope at most $\varepsilon$, then $L\ge6$.

This qualitative result gives no numerical value of $\varepsilon$ and leaves unrestricted packing open. The finite check in `one_scale.py` needs only the Python standard library.

## 1. The grid and its signs

If no such threshold exists, take packings with $L<6$ whose maximum absolute slope $T$ of the nearly horizontal tile sides tends to zero. At zero slope the centres lie in a square of side less than five. Partitioning this into 25 cells of side less than one shows $T>0$. Dilate the centres slightly about the board centre, retaining unit tile sizes. This gives strict separation and strict containment in $[0,6]^2$.

For a signed slope $t$ write $h_t=\sqrt{1+t^2}$. The horizontal lines at distance less than $(1-D(t))/2$ from the centre cut chords of length at least one, where
$$
 D(t)=1-(1+|t|)/h_t+2|t|/h_t^2=|t|+O(t^2).
$$
Indeed, for $c=1/h_t$, $s=|t|/h_t>0$ and transverse distance $y$ in the projection, the chord length is the smaller of $1/c$ and $((c+s)/2-y)/(cs)$. Zero tilt is immediate. The same holds for vertical lines.

Use these open intervals on either coordinate. No point lies in six intervals, as six unit chords cannot fit. Hence sorted centre coordinates five places apart differ by at least $1-O(T)$. Group consecutive ranks into six groups of five, numbered $0$ to $5$. The wall bounds give each group $j$ coordinates $j+1/2+O(T)$. Its five intervals overlap. Colour all intervals greedily in order of left endpoints, using one of five colours whose previous interval has ended or which has not yet been used. If no colour were available there would be a sixfold overlap. Thus each group has all five colours, and adjacent groups can be paired by colour with disjoint intervals.

No two centres have both group indices equal, by their inscribed disks. These indices give a six-by-six grid of cells with one vacancy per row and column. The vacant columns in successive rows form a permutation. Offsets are measured from the corresponding grid centres.

In any signed grid frame the tile normal near the first axis has the form $(1,t)$ after rescaling, with $|t|\le T$. Reflections negate the slope, while quarter turns preserve it. The unnormalized width on $(1,p)$ is
$$
 H(t,p)=\frac{1+tp+|t-p|}{h_t}.
$$
Along a consecutive occupied segment from a wall towards its vacancy, call the offsets $(u,v)$ in longitudinal and transverse order. For slopes $s,t$ in consecutive cells only a longitudinal normal can separate, since the transverse difference is $O(T)$. The separating-axis theorem gives
$$
 \Delta u+r\Delta v>G(r,r'),\qquad
 G(r,r')=\tfrac12(h_r+H(r',r))-1,\qquad \{r,r'\}=\{s,t\}.
$$
Here $G(r,r')\ge(1/2-o(1))|s-t|$. For instance, $H(r',r)=h_{r'}+[r'(r-r')+|r-r'|]/h_{r'}$. The wall offset exceeds $((1+|s|)/h_s-1)/2$. Summing from the wall, the transverse terms cost at most $O(T)$ times the sum of the initial absolute slope and the absolute consecutive changes. There are at most four steps and every separating slope is bounded by that sum. Consequently
$$
 u>(1/2-o(1))|t|
$$
at each tile of slope $t$. Both offsets point strictly towards the respective vacancies.

Discard finitely many packings so $T\le .01$, both offset magnitudes are below $.051$, and the last bound holds with coefficient $.4$. Pass to a subsequence with a fixed vacancy permutation. Two diagonally adjacent occupied cells are **opposing** when their offsets point towards one another in both coordinates. Fix a choice of separating axis, horizontal or vertical, at every opposing pair, passing to another subsequence if needed.

Each choice gives a chain consisting of the two longitudinal rays from opposite walls to the two tiles. There are six tiles, one per longitudinal rank. Read both parts from their walls towards the join. The transverse axis points towards the other part. These frames differ by a half turn. The chain sign is the multiplier converting a global slope to its signed local slope. It is the vertical step for a horizontal chain read left to right, and minus the horizontal step for a vertical chain read bottom to top. A tile is favourable if $v>0$ and adverse if $v<0$. Both joining tiles are favourable.

## 2. Three deductions before taking a limit

This section concerns the actual unnormalized offsets. Use
$$
 F_t=h_t-1,\quad B_t=(1+t-h_t)/2,\quad
 w_t=B_t/h_t,\quad d_t=(1-(1-t)/h_t)/2.
$$
The quantities $|B_t|,|w_t|,|d_t|$ are at most $.51|t|$. Write $x_+=\max(x,0)$ and define
$$
 P=u+tv-B_t,\qquad E=P-.1(-t)_+ .
$$
A favourable tile with $t\le0$ has $E>0$. A favourable starting tile at a wall also has $E>0$, since for $t>0$ one has $u>w_t$ and $B_t-w_t=F_t w_t\le t^3/4$.

For a step from slope $s$ to slope $t$, expansion of the two possible separating inequalities gives at least one of
$$
 P_t-P_s\ge F_t-(t-s)(d_t-v_t)+(s-t)_+/h_t,\tag{1}
$$
$$
 P_t-P_s\ge F_t+(t-s)(w_s+v_s)+(s-t)_+/h_s.\tag{2}
$$

**Favourable steps.** If both tiles are favourable, $E_t\ge E_s$. For $t<s$, either bound gives at least $F_t+.93(s-t)$ before the penalty, which can cost at most $.1(s-t)$. For $s\le t\le0$, use $d_t\le0$ and the penalty gain $.1(t-s)$ against any negative $w_s$ in (2). For $0\le s\le t$, use $d_t-v_t\le.11t$ and $F_t\ge.499t^2$. For $s<0<t$, the penalty gain $.1|s|$ covers the extra loss relative to $s=0$ in (1), and covers $(t-s)|w_s|$ in (2). These estimates also show that a tile at the end of a wholly favourable ray of positive final slope $t$ has $E\ge.38t^2$, including the wall case.

**The join.** If the separating normal belongs to the first joining tile of slope $s$, with the second of slope $t$, then
$$
 P_s+P_t\le -(s-t)(w_t+v_t)-(t-s)_+/h_t.\tag{3}
$$
This follows by projecting the difference $(1-u_s-u_t,1-v_s-v_t)$ onto $(1,s)$. For $s<t$ the right side is nonpositive. Otherwise a positive term requires $t<0$ and is at most $.02\cdot .51|t|$, covered by the penalty. Thus $E_s+E_t\le0$ for either owner.

**First deduction, required slope signs.** We call $E$ the gap. At least one joining gap is nonpositive. Walking back on its ray through favourable tiles, every such gap is nonpositive, forcing strictly positive local slope. This walk must encounter an adverse tile before the wall. Thus at least one adverse tile has every strictly later tile on its own part of the required chain sign. Empty adverse lists are impossible. Discard a candidate when one of the later tiles already has a forced opposite sign. Every tile common to all remaining lists of later tiles has the chain sign. Repeat until stable or a list of candidates becomes empty.

**Second deduction, a single adverse tile.** If all adverse tiles of a chain are on one part, every favourable tile after the last adverse there has nonpositive gap by (3) and favourable transport. Record its longitudinal coordinate. The gap here uses the axes towards both vacancies.

Suppose another chosen chain has just one adverse tile $B$, and its transverse coordinate was recorded. Write the offsets of $B$ as $(u,-V)$ in the latter chain and denote its slope by $t$. The recorded gap uses the rotated frame with offsets $(V,u)$ and unchanged slope. Thus $t>0$ and
$$
 V\le B_t-tu<w_t.
$$
We show this chain is impossible. Add $F_t$ to the gap at $B$ alone. The resulting gaps still start strictly positive and are nondecreasing. At a wall start the modified gap is greater than
$$
 w_t-tw_t-B_t+F_t=F_t^2/h_t\ge0.
$$
For a step into $B$ with $0\le s\le t$, bound (1) after adding $F_t$ gives at least
$$
 2F_t-(t-s)(d_t+w_t)\ge 2F_t-t^2/h_t=F_t^2/h_t.
$$
Bound (2) is immediate. Negative $s$ is covered by the penalty as before since $d_t+w_t=t/h_t\le .01$. For a step out of $B$ with $0<s\le t$, now using $s$ at $B$, bound (2) gives at least $F_t\ge F_s$ since $w_s+v_s\ge0$. Bound (1) gives at least $F_s$ since $F_t-(t-s)(d_t-v_t)\ge F_s$ by convexity of $F_s$ and checking $s=0,t$. In either direction when $t<s$ the gain $.83(s-t)$ after penalty covers $F_s-F_t$, since $|F'|\le .01$. The modified gap is unchanged at both joining tiles, contradicting (3).

**Third deduction, additional chains.** Let $B$ be any tile with a recorded longitudinal coordinate. Use that axis towards its vacancy as the first axis, and reflect the second so $B$ has offsets $(u,-V)$. The recorded gap gives a slope $-a$ with $a>0$ and $u+aV\le B_a$, so $w_a-u>.39a^2$. Let $D$ be the cell one step backwards in each of these axes. Suppose it is occupied, moves towards $B$ in both coordinates, and its ray on the first axis is wholly favourable towards $B$. Write its offsets and slope as $(x,y)$ and $p$.

The diagonal $D,B$ must separate on the second axis. The first-axis normal of slope $-a$ cannot work since $u<a/2$ and $1-V-y>1/2$. The normal $p$ would require
$$
 u\ge x-p(1-V-y)+w_a+F_p/2+p(1-a)/(2h_a).
$$
For $p\le0$ this contradicts $u<w_a$. For $p>0$ the right side equals $w_a+E_D+p(V-d_a)$. Since $E_D\ge .38p^2$, $V>.4a$, $d_a\le.51a$, this would imply $.39a^2+.38p^2<.11ap$, impossible. The two rays on the second axis therefore make an additional six-tile chain. Tile $B$ itself is adverse at the join. The deductions for ordinary opposing pairs in this section are not applied to these additional chains.

## 3. Normalize once

Divide the offsets and slopes by $T$. Pass to a subsequence on which all normalized quantities converge, including the separating slopes on every chain. For a cell $i$, denote the limiting global signed slope by $z_i$ and its limiting offset magnitude on axis $a$ by $U_{i,a}$. Then
$$
 \max_i |z_i|=1,\qquad U_{i,a}\ge |z_i|/2.
$$
Write $e_{i,a}=\pm1$ for the original direction towards the vacancy. This sign remains defined even if $U_{i,a}=0$.

For an axial step from $i$ to $j$ towards the vacancy, the first-order separating inequality is
$$
 U_{j,a}-U_{i,a}\ge |z_j-z_i|/2.\tag{4}
$$
In particular $U_{i,a}-s z_i/2$ is nondecreasing along such steps for both $s=\pm1$.

The interval colouring pairs $i$ to a cell $j$ in the next rank in direction $e_{i,a}$. Take these pairings constant on a subsequence. Since $D(t)=|t|+O(t^2)$,
$$
 U_{i,a}-|z_i|/2\le e_{i,a}e_{j,a} U_{j,a}+|z_j|/2.
$$
A strictly positive left side therefore requires at least one tile in that rank with the same offset sign and positive limiting offset.

**All diagonals.** Let $j-i=(1,d)$ for occupied cells, $d=\pm1$. For a possible longitudinal axis $a\in\{0,1\}$ (horizontal, vertical), write $r_a$ for the corresponding component of this step. Set
$$
 s=(1-2a)d,\qquad h=r_a e_{i,a},\qquad k=-r_a e_{j,a}.
$$
At least one axis satisfies
$$
 h\left(U_{i,a}-hs z_i/2\right)+
 k\left(U_{j,a}-ks z_j/2\right)\le0.\tag{5}
$$
Indeed, in axes towards the diagonal neighbour, the two candidate normalized separating slopes tend to $s z_i,s z_j$. Even the better of these can pay at most their maximum minus half their absolute difference, which is their average. The two parenthesized expressions in (5) are nonnegative.

## 4. A second-order restriction on each chain

The following calculation works on both ordinary and additional chains. For a tile on either part let $p,z,q$ temporarily denote its incoming, tile and outgoing signed slopes in its local frame divided by $T$. The wall slope is zero. Write $w$ for its signed transverse offset divided by $T$. Sum the wall and pair inequalities over the chain, using the midpoint between its two transverse ranks as reference. The nominal span is six. Subtracting it leaves a strictly negative sum, since the seven inequalities are strict and the two terminal slopes agree. The contribution at one tile is
$$
 \frac{H(Tz,Tp)+H(Tz,Tq)-2}2 + T(q-p)(Tw-1/2)
$$
$$
 =\frac T2\left(|z-p|+|z-q|-(q-p)\right)
 +T^2\left(\frac{z(p+q-z)}2+(q-p)w\right)+O(T^3).
$$
All first coefficients are nonnegative and must therefore vanish in the limit. Use $p,z,q,w$ for the limiting values in the remainder of this section. We get $0\le p\le z\le q$ from each wall to the join. The sum of the limiting second coefficients
$$
 A=\frac{z(p+q-z)}2+(q-p)w
$$
is nonpositive, by dropping the nonnegative first-order sum and dividing by $T^2$.

For a chain of sign $s$ on axis $a$, every tile $i$ thus has $s z_i\ge0$. At the join both longitudinal offsets point towards one another. Inequality (5) forces equality $U_{i,a}=s z_i/2$ there. By (4) and nonnegativity, the same equality holds throughout both parts.

On additional chains we need only one further implication. If all adverse transverse offsets vanish in the limit, then $w\ge z/2$ everywhere since an adverse tile with vanishing offset has zero tilt. Thus $A\ge z(q-z/2)\ge z^2/2$, forcing every limiting slope on the chain to vanish.

**Ordinary chains.** A possible loss occurs at an adverse tile if its limiting transverse offset magnitude strictly exceeds half its tilt magnitude and every strictly later tile on its own part has strictly positive limiting local slope. No adverse tile discarded in section 2 can have this property. An incompatible required sign on a later tile prevents that tile having strictly positive limiting local slope.

Suppose there is no such loss. At an adverse tile with $q>0$ all later slopes are positive by monotonicity, so $w=-z/2$. When $q=0$ we have $p=z=0$. Hence every adverse tile satisfies
$$
 A\ge zp-z^2/2,\qquad
 A-(p^2-q^2)/2\ge p^2/2+(q^2-z^2)/2\ge0.
$$
Equality in the last comparison with zero requires $p=0$ and $z=q$. At a favourable tile $A\ge z(q-z/2)\ge z^2/2$. Thus a nonterminal favourable tile satisfies $A\ge(p^2-q^2)/2$, with equality only if $p=z=q=0$. The terminal tile of each part is favourable and satisfies $A\ge p^2/2$, with equality for nonzero $z$ only when $p=z=q$.

These lower bounds telescope to zero on each part. Since the total sum is nonpositive, every inequality must be an equality. A nonzero tilt can therefore occur only in a pair consisting of the terminal tile and its immediately preceding adverse tile. Both tilts must be nonzero. A discarded adverse tile cannot be such a predecessor, since its later tile would have to violate a required sign.

## 5. Finite verification

Run `python3 one_scale.py`. Cells use zero-based coordinates, bottom row first. Axes 0 and 1 are horizontal and vertical. For each least permutation under reflection and transposition the program tests every choice of axis at the opposing pairs. The early tests use section 2. The single-adverse test and the additional chains use the original adverse lists.

For the remaining assignments the Boolean variables record strict positivity, with $s=\pm1$.

| Variable in the program | Meaning |
| --- | --- |
| `tilt(i,s)` | $s z_i>0$ |
| `excess(i,a)` | $U_{i,a}-\lvert z_i\rvert/2>0$ |
| `corner(i,a,s)` | $U_{i,a}-s z_i/2>0$ |
| `moved(i,a)` | $U_{i,a}>0$ |
| `loss` | A possible loss as defined in section 4 |

For a given coordinate, `moved` is the disjunction of `excess` and the two tilt signs. The corner variable of sign $s$ is the disjunction of `excess` and the tilt of sign $-s$. The program imposes these equivalences, sign exclusions, the positivity implications of (4), and the necessary condition from the chord pairing. In (5) each parenthesis has its own corner variable. When both multipliers are positive both variables must be false. When just one is positive its variable implies the other. Two negative multipliers give no restriction. The disjunction of the two axes is distributed into clauses by pairing every clause of one option with every clause of the other.

The chain clauses enforce the restrictions in section 4. A loss variable implies the relevant excess and all the required later tilt signs. Each nonzero tilt on an ordinary chain requires some loss variable or a nonzero partner in its adjacent pair. This one-way encoding suffices because every geometric solution supplies a consistent assignment of the variables.

The check assumes in turn each possible nonzero tilt sign. There are 60 such trials since $\max |z_i|=1$. It uses only unit propagation. If every literal but one in a clause is false, the last must be true. An entirely false clause or two opposite forced literals give a contradiction. An inconclusive trial would leave the assignment unresolved.

| First exclusion | Assignments |
| --- | ---: |
| No adverse tile on some chain | 3,424 |
| Required sign conflict | 292 |
| Single adverse tile with nonpositive rotated gap | 1,005 |
| Boolean implications in the limit | 1,935 |
| **Total over 115 permutation representatives** | **6,656** |

Every trial required by the last test ends in contradiction. This excludes the assumed sequence and proves existence of the stated positive $\varepsilon$.
