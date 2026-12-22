# A moving-rank version of the ray argument

This note extends [Rays.md](Rays.md), using its notation and its unchanged combinatorial checker. As there, a strict packing means closed pairwise disjoint unit squares strictly inside the open board of side six. Dilation and concentric replacement turn any packing below six into such a packing.

**Theorem.** Sort the 30 centres by each coordinate separately, and partition the two lists into six consecutive ranks of five. Assume that the width of every rank, its largest coordinate minus its smallest, is at most $K=\sqrt2-1$. There is no condition on the location of a rank. The rank pairs of the tiles are distinct and determine a permutation of vacancies. Only 202 out of 720 permutations are possible, or 30 up to symmetry. Every coordinate displacement from the nominal centre of its rank points strictly towards the vacancy, and its magnitude is greater than $(\sqrt{1+t^2}-1)/2$ for the tile's absolute slope $t$ relative to the nearer axis.

The theorem strictly weakens the earlier hypothesis on the coordinates as a condition on point sets. That hypothesis places each centre coordinate within $K/2$ of its designated half-integer and forces five centres on each rank. Here a rank can be shifted away from that half-integer. A rank label is an order statistic and need not agree with the integer part of the coordinate. No conclusion that all internal midpoints are covered is needed.

## A weaker sufficient hypothesis

The proof in fact only requires distinct rank pairs and transverse width at most $K$ on each uninterrupted ray from a wall to a vacancy, measured separately on either side of the vacancy. A ray consists of the occupied cells on one side, excluding the vacancy. Interior ranks can therefore have jumps across a vacancy. A full-rank width bound implies distinct pairs since $K\sqrt2<1$, by the inscribed disks. Distinct rank pairs give five occupied positions in each row and column of the $6\times6$ array of rank indices, hence the vacancy permutation.

A diagonal tile with two equally near axes cannot record either coordinate. The two bounds proved below give $u+v>F_1>B_1$, which precludes recording. The choice at such a tilt tie therefore does not alter the sign deductions.

## One wall at a time

Take the actual displacements $u_i,v_i$ from nominal half-integers in the frame of a ray. Put $m=(\min_i v_i+\max_i v_i)/2$ on the ray. Longitudinal centre coordinates along it are nondecreasing by construction. Since transverse differences are at most $K<1$, the inscribed disks force strict longitudinal increase. Any side normal giving a positive separating projection has positive longitudinal component by the same reasoning.

Use (1) and (2) in Rays.md. The proof of (3) works with $v_j-m$ throughout, since the incoming wall has slope zero, and differences between centres are unchanged. Thus
$$
 A_j(p)>K P(p)+2pm .
$$
For a tile $i$ and its predecessor $j$, the incoming separation gives
$$
 2u_i>K P(p)+H(z_i,p)-1+2p(m-v_i)
      \ge H(z_i,p)-1-K(|p|-P(p)). \tag{M}
$$
This holds at the wall with $p=0$. Consequently $2u_i>F_{z_i}$, as desired. The other ray direction gives the same sign and magnitude conclusion in the other coordinate.

At an opposing diagonal pair the two actual differences in coordinates directed towards the opposite cell are nonnegative by ranks and strictly less than one by these signs. Neither can be zero by the inscribed disks. The joining argument of section 3 applies without alteration, except for one observation. For a favourable tile with $v_i\ge1/2$, the definition itself gives $J_i(p)>0$ for every $0\le p\le1$, using $H\ge1$ and $u_i>0$. Hence in examining negativity one may restrict to $0<v_i<1/2$, for which the derivative argument of section 3 still applies.

## The backward implication without fixed coordinates

Keep $E_i,J_i$, recording, favourable and marked adverse tiles as in sections 3 and 4. Suppose a favourable or marked tile has slope $t>0$ and $E_i<0$. A favourable tile then has $u_i+t v_i<B_t$, so $u_i<w_t$, $2v_i<1$ and $2F_t<(1-F_t)t$ using $2u_i,2v_i>F_t$. For a marked tile write $v_i=-V$. The earlier bound $2V<t-(1+t)F_t$ remains valid since the transverse coordinate is recorded. Negativity of the modified gap and $2u_i>F_t$ give $4F_t<t+2tV$. Both types satisfy
$$
 (2+t)F_t<t.
$$
Indeed in the marked case $4F_t<t+t^2-t(1+t)F_t$ and $4+t+t^2\ge(1+t)(2+t)$ on $0<t\le1$. Therefore $t<.82$, by checking $.82$ and monotonicity of $F_t/t$. At $.82$ one has $(1+.82)\sqrt{1+.82^2}<1/K$, so
$$
 T_t=(1-t)/h_t\ge K(1-t^2).
$$

**Nonpositive incoming slopes.** For $p=-a\le0$ we have
$$
 H(t,-a)-H(t,0)\ge K(a-P(a)).
$$
Up to $1/t$ the left side equals $aT_t$ and $(a-P(a))/a\le1-t^2$ for positive $a$ there. After $1/t$ its derivative is $W_t\ge1>2K$. Thus (M) yields $u_i>w_t$. This is impossible for a favourable tile. For a marked tile it gives $E_i>2w_t(1-t)+3F_t-t=2F_t^2/h_t$ since $V<w_t$, again impossible.

**Positive incoming slopes.** Use (4) of Rays.md with the actual displacements. For $0<p\le t$, the bound $2F_t+m_i-L(t-p)$ from that section remains valid. The check at $p=0$ only uses $2F_t\ge t^2/h_t$ and $1-F_t-T_t\le t/h_t$ in the favourable case, and $4F_t\ge 2t^2/h_t$ in the marked case. Checking also $p=t$, concavity shows the part following $J_j(p)$ is at least $2F_p$.

For $t\le p\le1$, the same part is at least
$$
 2F_t+(1+W_t-2v_i)(p-t)\ge 2F_p,
$$
because $2v_i\le1$ and $2(F_1-F_t)/(1-t)=2(1+t)/(\sqrt2+h_t)\le W_t$. Thus for $0<p\le1$, the inequality $J_j(p)+2F_p<0$ and the remaining backward argument for those slopes in Rays.md apply unchanged.

For $p>1$ suppose the predecessor is favourable or marked. The slope $p$ must be supplied by a tile of negative slope, by taking a transverse normal. The current tile and any marked predecessor have positive slope. Hence the predecessor must be favourable of negative slope. Then $J_j(1)>0$ by section 3, and $J_j(p)\ge J_j(1)-(p-1)$ because $H(z_j,p)$ is nondecreasing for $p\ge1$ and $v_j>0$. The part following $J_j(p)$ in (4) is at least $W_t(p-t)\ge p-t$, so $E_i>0$, impossible.

This proves exactly the same backwards implication for all separating directions. The original enumeration in count.py uses only that implication and the opposing diagonal alternatives, giving the asserted counts.
