# Coupling the horizontal and vertical paths

The four grid cases need one more argument. The only input to `grid.py` is the regenerated enclosure. Write $e=E$ for its global slope bound. The verifier checks $0<E\le0.19$. We use the notation and clipping lemma of `Paths.md`. In particular (1) means $0>\sum L$ for a path of five, with the displayed formula for $L$ there. When a path returns to the first row more than once, the same formula holds after reversing the local reading order at every upper-row tile. This follows by collecting the incoming and outgoing transverse terms separately at each tile.

## B1. Verified premises

The labels now occupy distinct unit cells indexed by $(x,y)$ with one vacancy per row and column. The checker reads the vacant row in each column and verifies that the five values form a permutation. The initial states are used only to assign labels to nominal cells. The checker verifies membership from the refined bounds. Every adjacent pair in a row or column separates in the direction along that row or column. The checker uses the forward sign and the sufficient test $w+E X_{\max}<1$, where $w$ is the transverse spread before assuming directions of motion.

Let $E$ be the maximum absolute slope bound rounded up to a multiple of 0.001. Write
$$
m=1+E^2/4,\quad M=1+E^2/2,\quad c_0=1-E^2/2,\quad
\gamma=\frac{1-3E/2-E^2/2}{2(1+E^2)^2}.
$$
For $x(z)=2F(z)$ we have $x(z)\le z^2\le m x(z)$, $c\ge c_0$, and $1/c\le M$. Use the clipping argument of `Paths.md`. Each half-width pays at least $\gamma r$.

For a straight arm from a wall to a selected tile let $D$ denote the longitudinal displacement of its center from its rank, measured away from the wall. Orient transversely so the last slope is $a\ge0$. Let $U$ be the maximum of zero and the last transverse coordinate minus any earlier transverse coordinate. The directional inequality from the perpendicular arm estimate in `Paths.md`, dropping the nonnegative normal excess, is
$$D>f(a)-Ua.\tag{2}$$
Indeed, telescope up to the last incoming half-width, clip the sequence ending at the last tile slope, and pay the residual using $\gamma>w/2$. The total clipped angular increment is $\arctan a$, so the sum of clipped excess half-widths is at least $f(a)$ by concavity. Summation by parts bounds the transverse loss by $Ua$.

The checker verifies that all raw transverse spreads are below $0.4$ and $2\gamma$. As $f(a)\ge a/2-a^2(1+a)/4$, (2) forces strictly positive displacements toward the corresponding vacancies. Write $D_{p,k}$ for the computed upper bound on the positive displacement at site $p$ along axis $k$. The checker also computes a bound $C_{p,k}$ for $\max(0,D-f(|z|))$ by subtracting the minimum $f$ in each bin from the maximum directed displacement in that bin. It rounds the positive maximum upward to a multiple of 0.001. The minimum width occurs at a bin endpoint.

### B2. Every cut needs a switch

Across each pair of adjacent rows select one tile in every column, in the lower row if the vacancy is higher than that row and otherwise in the upper row. These five all shift toward the other row. Repeat in transposed coordinates. We exclude a path where all four consecutive pairs separate along the path axis. This supplies the premise for the cut selection rule below.

Use the local frame of (1). By additionally reflecting longitudinally if needed, take $z\ge0$. Write $d=+1$ or $-1$ for the original direction of the positive longitudinal axis in that frame. Each tile has its own $d$. For a lower tile use the original reading order, and for an upper tile turn the frame through a half-turn. If the slope is negative, reflect the longitudinal coordinate and reverse the local reading order again. These operations preserve $L$. For arbitrary incoming and outgoing slopes direct expansion gives
$$
L=F+c[(p-z)_++(z-q)_+]+(Y-H)(z-p)+(Y+f)(q-z).
$$
Here $0<Y+f<c$ and $Y-H<c$ follow from $0<Y<0.4$ and $E\le0.19$. Thus $L\ge F$ unless $Y<H$ and $p<z$. On that exceptional sector set $K=(H-Y)/z$ and take $K=0$ elsewhere. Then
$$L\ \ge\ (1/(2m)-K)z^2-Kz(-p)_+.\tag{3}$$
A negative $p$ must come from the preceding neighbor, so only one end can charge any edge.

Read the perpendicular arm up to this site. In its coordinates (2) gives $K\le U+z/2$ where $U$ bounds the furthest preceding longitudinal position minus the current one in direction $d$, with zero included. For tile $j$ with slope bound $e_j$, initialize $K_{j,d}$ by this bound using the signed displacement intervals and $z\le e_j$. For an earlier tile $r$ the difference is at most its displacement cap if it moves in direction $d$ plus the current cap if the current tile moves oppositely. An absent term counts as zero.

To tighten the bounds, let $\delta_j$ be the maximum over $d$ of zero and the maximum on $0\le t\le e_j$ of
$$K_{j,d}e_{j-d}t-(1/(2m)-K_{j,d})t^2.$$
At a wall the neighbor term is zero and the quadratic coefficient is checked. These are valid loss bounds by (3). On the exceptional sector, summing from the preceding end of the path through the current incoming half-width gives its signed longitudinal displacement
$$
X>\sum_{\text{earlier along path}}L_i+f(z)+p(H-Y)
\ge-\sum_{\text{earlier along path}}\delta_i+f(z)-K_{j,d} e_j e_{j-d}.
$$
If $R$ is the largest cap among earlier tiles on the perpendicular arm moving in direction $d$, or zero, then $U\le\max(0,R-X)$. Therefore a new upper bound on $K$ is
$$
\max\!\left(e_j/2,\ R+\sum\delta_i+K_{j,d} e_j e_{j-d}+e_j^2(1+e_j)/4\right).
$$
Take the minimum with the previous bound after upward rounding of the new one. Six rounds suffice.

The program enumerates both choices of direction at each site. For every choice use diagonal $1/(2m)-K_{j,d}$ and adjacent off-diagonal equal to minus half the largest permissible directed edge charge, with zero included. This tridiagonal form bounds the sum of (3) from below. All its leading minors are positive by the exact recurrence $P_j=a_jP_{j-1}-b_{j-1}^2P_{j-2}$. All $8\cdot32=256$ matrices pass for each assignment. Thus the supposed path contradicts (1).

All adjacent same-row steps separate longitudinally. For a diagonal, the center order in each coordinate is fixed by the cell bounds, and a reversed normal cannot project a distance of one because $E(1+2\cdot0.4)<1$. At least one diagonal on each such cut must therefore separate perpendicularly. Choose a separating axis once per adjacent pair, consistently in every cut. A diagonal compressed in one coordinate has no intervening vacancy between either endpoint and the wall on its own side, since each center moves toward its vacancy. Extending its lower and upper endpoints to their respective walls gives one five-tile chain with a single switch. For a diagonal whose endpoints move toward one another in both coordinates, select either direction of separation. For each cut still uncovered select a singly compressed diagonal with that separating direction. The Cartesian products in localLP.py cover all these choices. Extra chains may be ignored.

### B3. Bounds specific to each chain

In the two-arm frame the transverse displacement $Y$ is positive at inward sites and negative at outward sites. It has absolute value below 0.4. The switch slope $b$ must be positive. Indeed clipping to nonpositive $b$ gives $p\ge q$ and each $L\ge0$ since $Y<1/2$. Actual half-widths pay the residual because the range of $Y$ on each arm is below $2\gamma$. Now set $B=x(b)$, and for each tile use $x_j=x(z_j)$ for its clipped slope. Let $\eta$ be the sum of absolute changes of the residual sequence on both arms. Every entry changes by at most half the residual variation of its arm.

At an inward site let $U_0$ be the largest cap among earlier sites of the perpendicular arm which move longitudinally toward the switch, including zero. The current tile itself moves longitudinally toward the switch. If its clipped slope is positive, its actual slope has the same sign and no smaller magnitude. Thus (2) gives $Y\ge f(z)-U_0z$ for the clipped value. The program checks $4U_0^2(1+E^2)^3<(1-E)^2$, so $f(t)-U_0t$ is increasing. For clipped $z=0$ the same conclusion follows from $Y>0$.

Use $\beta$ equal to $M(U_0+E/2)$ rounded upward to 0.001. All $\beta<1/2$. The inward clipped contribution is bounded below by
$$P_j=(1/2-\beta)x_j+\beta x_{\rm prev},$$
because $H-f=1-c\le Ez/2$ and $z(z-p)\le z^2-p^2\le M(x_j-x_{\rm prev})$. Here the previous site is toward the wall and a missing predecessor has value zero.

For outward sites use $P_j=-x_j/2+c_0x_{\rm prev}$. In the identity $L=-u+sp+(f+Y)(q-p)$, we have $u\le F(z)$ and $sp\ge c_0x_{\rm prev}$. The excess $\Delta_j=\max(0,|Y|-f(|z_{\rm actual}|))$ incurs the loss $\Delta_j(q-p)$. The additional loss from changing the slope in $f$ is at most $E\eta/4$ summed over the chain, by the Lipschitz bound $1/2$ and $\sum(q-p)=b$ on each arm.

Let $W_C$ be the larger of the two arm spreads using the signed caps with zero included. Define $\lambda_C$ as $\gamma-W_C/2-E/4$ rounded down to a multiple of 0.001. All are positive. We obtain
$$
\sum P_j+\lambda_C\eta <\sum_{\rm outward}\Delta_j(q_j-p_j). \tag{4}
$$
This inequality uses the actual range of each arm. The global range may be much wider.

### B4. Finite contradiction

We spell out the rows used to obtain integer certificates. Here $N$ counts outward terminals and the two terminal sites are the ends of the switch.

* The monotonicity of clipped slopes gives $\sum P_j\ge-NB/2$ for $N$ outward terminals. This also holds for a chain shortened from a wall up to any site, retaining both terminals and resetting that site's incoming slope to zero. A negative nonterminal term is absorbed by the next contribution. For an inward next tile this uses $\beta<1/2$.
* Starting at site $j$, the longitudinal excess $D_\parallel-f(|z_{\rm actual}|)$ is strictly less than minus the sum of actual $L$ on the retained suffix and opposite arm. This follows by adding the artificial incoming wall at $j$ in the telescoping calculation. Clipping is unchanged on that suffix. Hence its positive part is at most $bR_C(j)$ where $R_C(j)$ is the sum of the two maximum retained outward caps plus $NE/2$, increased to 0.01 if smaller. A path shortened to just two inward terminals gives zero excess. At a shared perpendicular site use $ER_C(j)$ to update the excess cap. Repeat four times. For the full chain $\eta_C\le b_C R_C(0)/\lambda_C$.
* At a shared tile the two clipped slopes differ by at most $\eta_A/2$ in the direction from a chain $C$ to a chain $A$ of the same frame sign. More precisely $a_C\le a_A+\eta_A/2$. With opposite signs $a_C\le\eta_A/2$. Put $h=R_A(0)/\lambda_A$. The same-sign upper bounds for $x_C$ are $x_A+E\eta_A$ and $x_A+m(h+h^2/4)B_A$. The opposite-sign bounds are $E\eta_A/2$ and $mh^2B_A/4$.
* A shared excess product on the right of (4) is at most $mR_A(j)(B_A+B_C)/2$. The alternative walks in localLP.py bound the outgoing slope by advancing toward the switch for free and paying $\eta_A/2$ at a shared tile. At an opposite sign the walk ends. For a terminal add the bounds on both terminal slopes, since one equals $b$. Multiply by the current excess cap.

All variables are nonnegative. Necessary rows are oriented as nonnegative or strictly positive, scaled by 10,000 and rounded upward coefficient by coefficient. A nonnegative integer combination with at least one strict row and every resulting coefficient nonpositive is a contradiction.


In these calculations $\eta$ is the sum of residual variations on both arms. The transfer estimates use $2F(t)\le t^2\le m\,2F(t)$, the bound $2F'(t)\le 2E$ for $0\le t\le E$, and the fact that the residual at a tile is at most half the variation on its arm. At a shared tile the actual signed slopes agree up to the sign of the coordinate frames. An inward clipped slope lies between zero and the actual slope in the clipped direction. These observations give the stated same-sign and opposite-sign transfers by squaring or applying the derivative bound. For the shortened path the artificial first edge has its wall support $h(z,0)/2$. The new residual vanishes at both ends, so the clipping comparison still applies. If both retained sites are inward terminals the excess vanishes. The program uses this observation only if the other arm consists of one tile.

The finite checks in this supplement cover 64 selections for row 1608,
96 for 2079, 48 for 3353 and 81 for 6420. For 1608 split at
$y_1=27/8$. The lower closed half ends in an empty domain on the
480-bin grid. Verify all 64 selections on the upper closed half.
The other rows have no such split. These 289 selections have 289
integer contradictions. Each JSON list follows the order of
`localLP.selections`. Each inner list supplies increasing zero-based
row indices and positive integer multipliers. The verifier regenerates
all rows of each system from rational data. Floating-point optimization
was used only to discover candidate multipliers.
