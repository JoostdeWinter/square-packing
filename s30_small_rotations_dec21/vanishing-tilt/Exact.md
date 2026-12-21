# A fixed neighbourhood of the axes for thirty squares

**Theorem.** There exists $\epsilon>0$ such that a packing of thirty unit squares in a square of side $L$, with each tile having a side of absolute slope at most $\epsilon$ relative to the board, satisfies $L\ge6$.

The proof below uses the geometry in sections 1–4 of [the companion note](../tilt/Tilt.md) and the finite check `exact_census.py`. The neighbourhood obtained here is non-effective. The proof does not give a numerical value of $\epsilon$.

## 1. A hypothetical sequence

If the theorem fails, take packings with $L<6$ and maximum absolute slope $T\to0$. Enlarge the centres' configuration slightly by a dilation about the board centre, keeping the side below six and retaining the original tile sizes. This makes the tiles strictly separated and strictly inside the board. Apply the five-track, displacement and chain arguments of the tilt note with margin zero and a strict inequality at each separation. In particular we have one vacancy in each row and column of a $6$-by-$6$ array, and each component of the displacement of a tile's centre points strictly towards the vacancy on that axis. Pass to a subsequence so that the vacancy permutation, the selected axis for every opposing diagonal and the signs of the actual slopes are fixed.

Write $\zeta_i$ for the global signed slope of tile $i$, $q_i=|\zeta_i|$ and $U_{ia}$ for the magnitude of the displacement on axis $a$. A **tag** is an ordered pair $(i,a)$. All displacements are $O(T)$. Uniformly for each tag we have
$$
 U_{ia}\ge(1/2-o(1))q_i. \tag{1}
$$
Indeed in the proof of section 2 of the tilt note the support coefficient multiplying slope variation tends to $1/2$, and the transverse span tends to zero. The same lower bound applies with the variation through the tile in place of its own absolute slope. In particular if $j$ is the next tile on the same ray towards the vacancy, then
$$
 q_i,\ U_{ia}=O(U_{ja}).
$$
For the displacement assertion use the consecutive separating inequality and the bounds on both slopes. We will also use
$$
 U_{ia}\le U_{ja}-(1/2-o(1))|\zeta_i-\zeta_j|+O(T)q_j . \tag{2}
$$
This follows by allowing either tile to supply the separating normal and using that their transverse offsets differ by $O(T)$.

A chain uses one axis, called longitudinal, and has two parts, each read from the wall to its joining tile. Orient the first coordinate in this reading direction and the transverse coordinate towards the opposite part. A tile is **favourable** if its transverse displacement is positive in this frame, and **adverse** otherwise. A chain's sign $\sigma$ is chosen so that the local slope is $\sigma\zeta_i$. This is the vertical step for a horizontal chain read from left to right, and the negative horizontal step for a vertical chain read from bottom to top. Both joining tiles of a selected opposing pair are favourable. We will also use auxiliary chains on diagonals whose endpoints move towards one another longitudinally but have the same transverse displacement direction. One joining tile there is adverse. The six-tile sum and its reduction from the tilt note apply unchanged, because the two pieces still have exactly one tile per longitudinal rank and their nominal transverse coordinates differ by one.

## 2. A scale and the chain inequalities

Choose any nonempty set $A$ of tags and put
$$
 M=\max_{(i,a)\in A} U_{ia}>0.
$$
This is a scale attached to each packing in the sequence. A quantity is called **bounded** here if it is $O(M)$, and **small** if it is $o(M)$. A tag is called **tight** if
$$
 U_{ia}\le(1/2+o(1))q_i+o(M). \tag{3}
$$
A tight tag need not yet be bounded. Finitely many such estimates can always be used together. For example, a small tag is tight, and a tight tag with small slope is small.

Let $b$ be a chain's joining slope in the chain frame. Apply the monotone suffix reduction from section 4 of the tilt note. The sum of the reduced costs is strictly negative. Necessarily $b>0$. For $b=0$ the reduced sum vanishes. For $b<0$ take the transverse reference halfway between the two nominal ranks. After the sign reversal each $W$ in formula (6) of that note is $1+O(T)$, which gives a nonnegative sum.

With $b>0$ the same reference gives $W$ equal to the actual signed transverse displacement, denoted by $v$. At each tile let $p,z,r$ denote the reduced incoming, tile and outgoing slopes, so
$$
 0\le p\le z\le r\le b .
$$
The first $p$ on each part is zero and each subsequent $p$ is the preceding $r$. The joining tile supplying the separating normal retains $z=b$ since its actual slope and the final entry are both $b$. With $h_z=\sqrt{1+z^2}$ and $F_z=h_z-1$, the reduced cost is
$$
 C=F_z+(v-D_z)(z-p)+(v+w_z)(r-z),\qquad
 D_z=\frac{1-(1-z)/h_z}{2},\qquad
 w_z=\frac{1+z-h_z}{2h_z}. \tag{4}
$$
Thus $D_z,w_z=z/2+O(z^2)$. We use $D_z$ to distinguish this expression from the unit-chord deficit $d(z)$.

The reduction saves at least a fixed positive multiple of the total variation of the residual sequences, by the width and transverse estimates in the tilt note. The reduced sum is bounded below by $-O(T)b$, since $v=O(T)$, $D_z=O(T)$, and the increments $r-p$ sum to $2b$. Hence the residual variation is $O(T)b$. In particular
$$
 \sigma\zeta_i=z_i+o(b),\qquad q_i\le (1+o(1))b . \tag{5}
$$
Every longitudinal displacement on this chain is
$$
 U_{ia}=q_i/2+o(b). \tag{6}
$$
To verify this at the join, the separating inequality gives
$$
 U_{\ell a}+U_{h a}
 \le b-\tfrac12|\zeta_\ell-\zeta_h|+o(b)
 \le (q_\ell+q_h)/2+o(b),
$$
because $b$ is one of the two local slopes. Here $H(z,t)=1+|z-t|+O(b^2)$ for slopes $O(b)$ and the transverse distance is $1+O(T)$. Use (1) at both joining tiles, then (2) backwards on each part and the triangle inequality.

### Which adverse tiles can contribute

At a favourable tile, (1) and $z\le q_i$ in (4) give
$$
 C\ge (1/2-o(1))z^2 .
$$
At an adverse tile, a strictly later tile on its part with nonpositive actual local slope gives $r=0$ by the suffix rule, hence zero cost at the adverse tile. At least one adverse tile must have all the strictly later slopes on its part positive. Otherwise the reduced sum could not be negative. Thus if some signs are already forced, delete adverse choices contradicted by a later forced sign. Of the choices still available on a chain, every tile strictly later for all of them is forced to have the chain sign. Repeat this inference. If a chain loses every available choice, the assignment is impossible. Call the remaining choices **active**. This deletion is used only for the original selected chains. All adverse tiles of an auxiliary chain are kept active.

### Bounds for a chain

If all active transverse tags are bounded, then $b=O(M)$. Indeed at an adverse tile (4) gives
$$
 C\ge -O(T)z^2-|v|(r-p)
$$
by $F_z-D_z z=O(z^3)$. If a favourable joining tile supplies $b$, its cost is at least $(1/2-o(1))b^2$, which the other costs must offset. Their total possible loss is $O(T)b^2+O(M)b$. If the supplier is adverse, its transverse magnitude is bounded and (1) suffices. The same reasoning gives $b=o(M)$ if all active transverse tags are small.

Consequently bounded active tags imply that all chain slopes and longitudinal tags are bounded, with those longitudinal tags tight by (6). A slope with the wrong sign is then small by (5), as is a slope shared by two such chains of opposite signs. Small active tags make all the chain slopes and longitudinal tags small.

### The case of equality at leading order

Suppose all active transverse tags on an original chain are bounded, so $b=O(M)$. Suppose also that each active transverse tag is tight or has some strictly later tile on its part with small slope. Form candidate pairs from every active adverse tile immediately before its joining tile, paired with that joining tile. Discard a pair if either slope is already small. We claim that every tile outside the remaining pairs has small slope and small longitudinal displacement.

At a tight adverse tile, $v\ge-z/2-o(M)$ by (3) and (5). Substitution into (4) gives
$$
 C\ge -z^2/2+pz-o(M^2)
 \ge -\tfrac12(z^2-p^2)+\tfrac12 p^2-o(M^2). \tag{7}
$$
At a bounded adverse tile with a small later slope we have $r=o(M)$, so (7) holds there as well. Inactive adverse tiles have $r=0$. At a favourable tile $C\ge z^2/2-o(M^2)$.

Fix one part and denote its terminal reduced slope by $z_*$. All intervals $[p,z]$ on adverse tiles have disjoint interiors in $[0,z_*]$, because the slopes are nondecreasing. Hence their sum of $z^2-p^2$ is at most $z_*^2$. The favourable terminal cost pays this entire possible loss, leaving at least
$$
 \tfrac12\sum_{\text{nonterminal tiles}}p^2-o(M^2)
$$
on the part. Since the total over both parts is negative, every nonterminal $p$ is $o(M)$. Thus all tile slopes earlier than the penultimate tile are $o(M)$. The terminal slope is $o(M)$ too unless the penultimate tile is active adverse and its reduced slope agrees with the terminal slope up to $o(M)$. Indeed the only remaining possible loss is half the penultimate squared slope, while the terminal costs half its squared slope, up to $o(M^2)$. This also covers a single-tile part, where there is no such loss. Monotonicity and (5)–(6) now prove the claim.

## 3. Propagation between ranks

If the next tile along the ray has a bounded or small longitudinal tag, the preceding tile has the corresponding property by (1)–(2). If the next tag is tight and its slope bounded, (2) and the triangle inequality give tightness of the preceding tag. Each bounded or small tag gives the same property for the absolute slope by (1).

Orient a chosen direction of motion positively and examine the next rank. Split its five tiles into those moving in this positive direction and those moving against it. By the colouring in section 1 of the tilt note, the current tile $i$ has a partner $j$ in this rank with
$$
 U_{ia}\le d(q_i)/2+v_j+d(q_j)/2,\qquad d(t)=t+O(t^2),
$$
where $v_j$ is the signed displacement in this direction. If all tiles moving against it have bounded slopes, their $v_j+d(q_j)/2$ are at most $o(M)$ by (1). Thus if all tags moving positively in this rank are small, the current tag is tight. If those tags are bounded and the current slope is bounded, the current tag is bounded.

We prove the additional rule for a tile moving into the last rank, and the rule creating auxiliary chains, next.

## 4. Gap estimates for short turns

This section uses signed board axes, chosen separately where needed. We assume $T\le .01$, which holds eventually on our sequence. Each absolute offset is then at most $.051$ by the rank bound and exceeds $.4$ times its tile's absolute slope by (1).

For signed slope $t$ set
$$
 B_t=(1+t-h_t)/2,\quad w_t=B_t/h_t,\quad
 D_t=(1-(1-t)/h_t)/2,\qquad P(t;u,v)=u+tv-B_t .
$$
Here $u,v$ are offsets in the chosen frame. We will call $P$ the gap. We have $|w_t|,|B_t|,|D_t|\le .51|t|$, $.49t^2\le F_t\le t^2/2$, and $w_t\ge0$ for $t\ge0$. At a favourable tile, $P>.8|t|$ for $t\le0$. At a favourable tile starting on its longitudinal wall, $P>.35t^2$ for $t>0$, using $u>w_t$, $B_t-w_t=F_t w_t$ and $v>.4t$.

We record three support identities. In a step from slope $s$ to slope $t$ along a row, with the corresponding transverse offsets $v_s,v_t$, the two possible normals give respectively
$$
 P_t-P_s> F_t-(t-s)(D_t-v_t)+(s-t)_+/h_t, \tag{8}
$$
$$
 P_t-P_s> F_t+(t-s)(w_s+v_s)+(s-t)_+/h_s. \tag{9}
$$
In a diagonal step use opposite frames at the two tiles, so the nominal difference is $(1,1)$ in the first frame and the actual difference is $(1-u_s-u_t,1-v_s-v_t)$. A separating normal $(1,s)$ supplied by the first tile gives
$$
 P_s+P_t<-(s-t)(w_t+v_t)-(t-s)_+/h_t. \tag{10}
$$
With the other supplier interchange the two subscripts. Here $x_+=\max(x,0)$. These formulas follow by expanding the supports $H$ in section 2 of the tilt note. For example (10) is obtained from
$1-u_s-u_t+s(1-v_s-v_t)>(h_s+H(t,s))/2$.
The formulas permit either sign of each offset.

### Favourable rays and negative gaps

Along a fully favourable ray from a wall the gap is strictly positive and at least $.35t^2$. To see this at a positive target $t$, when $s>t$ both step formulas give a gain of at least $F_t$. For $0\le s\le t$, (8) gives a gain at least $F_t-.11t^2$ and (9) gives at least $F_t$. For $s<0$, the additional possible losses relative to $s=0$ are at most $.11T|s|$ in (8) or $2T\cdot .51|s|$ in (9), covered by $P_s>.8|s|$. The same step argument shows that a negative gap at the end of any consecutive favourable run forces negative gaps throughout that run, proceeding backwards while both tiles are favourable.

At an opposing join the two gaps have negative sum except possibly for a positive term at most $.22T|t|$ when the nonsupplying slope $t$ is negative. Indeed if $s<t$ the last term of (10) dominates, and otherwise $w_t+v_t\ge-.11|t|$ with a loss possible only for $t<0$. Such a loss is less than the strictly positive gap of that negative-slope tile. Consequently at least one endpoint has negative gap. In particular if one part is fully favourable, the other part ends with a negative gap.

### A forced perpendicular separation

Suppose $P$ is a tile displaced right and down by magnitudes $u,V$ with negative gap in the right/down frame. Write its slope there as $t$. Then $t>0$, its global slope is $-t$, and $u+tV<B_t$. Suppose the tile $D$ one cell down and left moves right and up, with an entirely favourable horizontal ray from its wall. Its global slope is $s$.

For horizontal separation on this diagonal the two frames in (10) are right/up and left/down. The latter gap, at $P$, is
$$
 -u-tV-B_{-t}>-B_t-B_{-t}=F_t .
$$
The gap at $D$ is at least $.35s^2$. If $D$ supplies the normal, the right side of (10) is at most $.11t(|s|+t)$, using $V>.4t$ and $w_{-t}\ge-.51t$, with a nonpositive bound when $s<-t$. If $P$ supplies it, a positive right side is possible only for $s<-t$ and is at most $.11s^2$. Both bounds are less than $.35s^2+.49t^2$. Hence separation must be vertical. This gives an auxiliary chain, because $D$ moves up and $P$ moves down. Reflections and axis interchange give the same rule in other orientations.

### The last rank

Let $P$ be in cell $(x,1)$ and move right and down by magnitudes $u,V$. Its column vacancy is in row zero. The tile $C$ in $(x+1,0)$ exists because $P$ moves right. It moves left and up, and the two tiles oppose. Each possible ray to $C$ is entirely favourable. If vertical separation is selected, the gap at $P$ in the down/right frame is negative, so $V\le q_P/2$. If horizontal separation is selected, its right/down gap is negative. Then $x>0$ by the wall bound, and the preceding perpendicular-separation argument applies with $D=(x-1,0)$.

In the resulting vertical separation, use up/right at $D$ and down/left at $P$. The gap at $P$ is now $V-tu-B_t$. The vertical ray to $D$ consists of a single favourable tile. Denote its slope in this frame by $s'$. If $D$ supplies the normal, the right side of (10) is at most $2T(.51t+u)$ in magnitude on the positive side. If $P$ supplies it, any positive term is at most $.22T|s'|$ for $s'<0$, absorbed by $D$'s gap. In either case
$$
 V\le B_t+tu+2T(.51t+u).
$$
Thus the tag in the direction with just one remaining rank is tight whenever the other tag on the same tile is bounded. This argument uses no smallness assumption on the slope of $D$ relative to $M$.

## 5. The finite check

The script `exact_census.py` uses the vacancy word $p$, listing the vacant column in each row starting at the bottom, with both axes numbered from zero. Symmetries of the square act by word reversal, complementation and inversion. We keep the least word in each orbit. Opposing pairs are ordered by column and then row of their left tile. Each bit selects a horizontal (0) or vertical (1) separating axis. In each assignment the script uses the following implications.

1. An original chain with no adverse tile is impossible. Otherwise `force` determines active sources and forced signs by section 2.
2. On any original chain with all adverse tiles in one part, the other part is entirely favourable. All gaps after the last adverse tile on the first part are therefore negative. The function `auxiliary` applies the forced perpendicular rule wherever its extra hypotheses hold.
3. Start with $A$ equal to the union of the active transverse tags of all original chains. For its associated scale $M$, `infer` adds all deductions from sections 2–4 until no new ones are available. The sets `bound`, `small` and `tight` are the corresponding sets of tags. The sets `Q` and `Z` record bounded and small slopes. The two sets of marks record membership in chains of each sign whose active tags are bounded.
4. If every tag of $A$ is small, this contradicts the definition of $M$. Otherwise replace $A$ by the subset just proved small and repeat if that subset is nonempty. This starts an entirely new scale calculation with no bounds carried over. The choice of any nonempty subset would be valid. This choice decreases the size strictly.

Run `python3 exact_census.py` with a standard Python 3 interpreter. The resulting 115 words give 6656 assignments, including 3424 with an empty adverse list on a chain. A further 292 fail by signs and 2935 by the scale calculation. Exactly five remain, treated next.

## 6. Four assignments with word 130524

Use $ij$ for the cell in column $i$, row $j$. For this word the exceptional bit strings are $01000010$, $01000110$, $01100010$, $01100110$. In all four the pair $01,12$ separates horizontally. Its ray to $01$ is entirely favourable. The gap at $12$ in the left/down frame is therefore negative.

The pair $20,11$ separates vertically. Its part from the top wall reads $15,14,13,12,11$ in the down/right frame. Only $12$ is adverse. Write its offsets as $(u,-V)$ in this frame, and its slope as $t$. The preceding negative gap is in the rotated frame with offsets $(V,u)$ and the same slope $t$. Hence
$$
 t>0,\quad V+tu<B_t,\quad w_t-V>tu-F_tw_t>0.
$$
We show that this single adverse tile cannot give a negative gap at $11$.

The gap at $12$ is at least $-F_t$. In (8) for the step into $12$, use $v_t=-V$ and
$$
 2F_t-t(D_t+B_t)=F_t^2 w_t\ge0 .
$$
This suffices for $0\le s\le t$. For $s<0$ the extra loss is at most $1.02T|s|$, covered by the gap at $13$. For $s>t$ the positive-part term covers any loss. Formula (9) suffices as well because $13$ is favourable, with its positive gap covering any loss for $s<0$ as before.

In the step out of $12$ to a favourable tile of slope $r$, the gap at the target is positive if $r\le0$. For $0<r<t$, the positive-part terms in (8) and (9) provide a gain at least $F_r+.8(t-r)\ge F_t$, since $F'$ is bounded by $T$. For $r\ge t$, (9) gives at least $F_r$ by $w_t-V>0$. In (8) the required inequality
$$
 F_r-(r-t)(D_r-v_r)\ge F_t
$$
holds by convexity of $F_t$ and linearity of the left side in $t\in[0,r]$. At $t=r$ it is equality and at zero the left side is $rv_r-F_rw_r>0$. Thus the gap at $11$ is nonnegative. The other ray to $20$ is favourable, contradicting (10).

## 7. The horizontal assignment with word 135024

Here every bit is zero. Again let $X_{ij},Y_{ij}$ be the magnitudes of the horizontal and vertical offsets and let $\zeta_{ij}$ be the signed global slope. The normalizing scale is the maximum of the ten distinct adverse vertical offsets in the following table.

| Joining tiles | Sign | Adverse tiles |
| --- | --- | --- |
| 02, 13 | $+$ | 23, 43 |
| 11, 20 | $-$ | 01 |
| 14, 23 | $-$ | 33, 53 |
| 22, 33 | $+$ | 12, 43 |
| 32, 41 | $-$ | 02, 22 |
| 35, 44 | $-$ | 54 |
| 42, 53 | $+$ | 12, 32 |

The chain bounds of section 2 give bounded slopes on all these chains and small slopes and horizontal offsets on the cells
$$
 02,12,22,32,23,33,43,53,
$$
each of which belongs to chains of both signs. The slopes throughout rows 2, 3 and 4 are bounded. The only tile there outside the chains is $34$ and it precedes $33$ on the downward ray, so (1)–(2) apply.

The gap at $44$ on the chain $35,44$ is negative since the other part is entirely favourable. Thus $\zeta_{44}=-a<0$. By the last-rank result, $Y_{44}=a/2+o(M)$, and (2) on the upward step from $43$ to $44$ gives $Y_{43}=o(M)$. A half-turn preserves this assignment, giving $Y_{12}=o(M)$ as well.

Suppose $Y_{23}$ is not small. On a subsequence $Y_{23}\ge c M$ for some $c>0$. At the transition from row 3 to row 4, every downward tile above has signed displacement plus half its chord deficit at most $o(M)$. The only upward tile is $44$, so the chord inequality of section 3 gives $a\ge cM-o(M)$. Both $44$ and $34$ move left. Their axial step gives
$$
 2X_{34}-\zeta_{34}\ge 2X_{44}-\zeta_{44}-o(M)\ge 2a-o(M).
$$
Now $23$ and $34$ are diagonal, both moving left and vertically towards each other. Horizontal separation would require
$$
 2X_{34}-\zeta_{34}\le 2X_{23}+\zeta_{23}+o(M)=o(M),
$$
whereas vertical separation would require
$$
 2Y_{23}+\zeta_{23}+2Y_{34}+\zeta_{34}\le o(M).
$$
These follow by using the better of the two normals in each direction and subtracting half the absolute difference of the slopes. All omitted products are $o(M)$ since the slopes are bounded and the offsets tend to zero. The first is impossible by the axial step, the second by (1) and $Y_{23}\ge cM$.

Hence $Y_{23}=o(M)$. At the transition from row 2 to row 3 the only upward tiles above are $23,43$ and their vertical offsets and slopes are now small. Thus $Y_{02},Y_{22}$ are small by section 3. The same holds for $Y_{01}$ by the upward step to $02$. Applying a half-turn to these conclusions makes all ten adverse offsets small, contradicting their maximum.

This exhausts the finite check. A sequence of sub-six packings with all slopes tending to zero cannot exist, proving the theorem.
