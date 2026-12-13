# Reconstructing the 289 W1 grid certificates

This specifies the numerical conventions and the complete row order for A4. It supplements sections B1–B4 of [the grid proof](../11-cases/grid/Proof.md). All indices start at zero. `grid_rows.py` and `poses.py` use Python integers and fractions. They read data only. The submitted programs were consulted in preparing the specification, so this is a second calculation with known source conventions.

## 1. Inputs and constants

Read the four files in data/ in the order 1608, 2079, 3353, 6420.
Their header is the bin count $g$, tile count 20 and scale $10^7$.
For each tile and bin read 0 for an empty domain or the vertex count
and $x_{min},-x_{max},y_{min},-y_{max}$ in scaled units. The inputs are
the extrema exported at the Q commands of the 11-case replay. Only the
last case uses 120 bins. The others use 240.

For endpoint $j$ set $x=\min(j,g-j)/g$ and
$t=x/4+(x-1/6)_+/4+7(x-1/3)_+/4$. Replace $t$ by $1-t$ if $2j>g$.
Then $(c_j,s_j)=(1-t^2,2t)/(1+t^2)$.
The bin slope cap $e_w$ for $w=[j,j+1]$ is $s_{j+1}/c_{j+1}$ if the bin ends below the diagonal, $c_j/s_j$ if it starts above the diagonal, and 1 if it straddles the diagonal. Set $f_w=\min_{i=j,j+1}(c_i+s_i-1)/2$.

Assign each tile its unique cell $p=(x,y)\in\{0,\dots,4\}^2$ by its extrema. Check all coordinates lie strictly between $p_k$ and $p_k+1$. The vacant row in column $x$ is $v[x]$. Check this is a permutation and that it agrees with the event. Define $\sigma_{p,0}=\operatorname{sign}(v^{-1}[y]-x)$ and $\sigma_{p,1}=\operatorname{sign}(v[x]-y)$. For axis $k$ put $t=1-k$.

Let $\uparrow z=\lceil1000z\rceil/1000$ and $\downarrow z=\lfloor1000z\rfloor/1000$. With $a$ ranging over polygon vertices in bin $w$, set

$$
d_{pkw}=\max_a \sigma_{p,k}(a_k-p_k-1/2),\quad
D_{p,k}=\max(0,\max_w d_{pkw}),\quad
C_{p,k}=\uparrow\max(0,\max_w(d_{pkw}-f_w)).
$$

Use $e_p=\max_w e_w$, $E=\uparrow\max_p e_p$, and

$$
m=1+E^2/4,\quad M=1+E^2/2,\quad c_0=1-E^2/2,\quad
\gamma=\frac{1-3E/2-E^2/2}{2(1+E^2)^2}.
$$

An earlier site $r$ on the perpendicular arm to $p$ satisfies $r_k=p_k$ and $(p_t-r_t)\sigma_{p,t}>0$. Let $U_{p,k}$ be the largest $D_{r,k}$ among such sites with $\sigma_{r,k}=\sigma_{p,k}$, including 0. Put $\beta_{p,k}=\uparrow(M(U_{p,k}+E/2))$.

Check $0<E\le.19$, $D_{p,k}<.4$, $\beta_{p,k}<.5$, and $4U_{p,k}^2(1+E^2)^3<(1-E)^2$. On every straight line of cells the raw transverse spread $w$ is below $.4$ and $2\gamma$. For consecutive cells at distance one check the minimum longitudinal advance exceeds $Ew$ and the maximum advance $X$ satisfies $w+EX<1$. These use the raw boxes before the sign assumption.

## 2. Inward paths

These checks establish the cut premise and have no row numbers in the multiplier files. Use the eight paths from B2. At cut $b=0,\ldots,3$ on transverse axis $t$, order the sites satisfying $2p_t+\sigma_{p,t}=2b+1$ by $p_k$. There is one at each rank $j$. For $d\in\{-1,1\}$ and the site $p$ of rank $j$, let $R$ be the maximum of zero and the earlier perpendicular caps $D_{r,k}$ moving in direction $d$. Start $K_{j,d}$ at $e_p/2$ plus the maximum of zero and the following quantities over earlier $r$,

$$
D_{r,k}[\sigma_{r,k}=d]+D_{p,k}[\sigma_{p,k}\ne d].
$$

Repeat six times. From the pre-update $K$ take $\delta_j$ to be the maximum of zero and both directional maxima of
$K_{j,d}e_{j-d}z-(1/(2m)-K_{j,d})z^2$ on $[0,e_j]$, now writing $e_j$ by rank. At an absent neighbour take $e_{j-d}=0$ and require $1/(2m)>K_{j,d}$. Evaluate the endpoints and any interior maximum. Replace each $K_{j,d}$ by the smaller of its old value and

$$
\uparrow\max\left(e_j/2,\ R+\sum_{r:\ d(j-r)>0}\delta_r+
 K_{j,d}e_je_{j-d}+e_j^2(1+e_j)/4\right).
$$

For each of 32 sign choices use diagonal $a_j=1/(2m)-K_{j,d_j}$ and off-diagonal between $j-1,j$ equal to $b_j=-\max(0,[d_j=1]K_{j,1},[d_{j-1}=-1]K_{j-1,-1})/2$. Check all five pivots $p_0=a_0$, $p_j=a_j-b_j^2/p_{j-1}$ are strictly positive. This tests 256 matrices per enclosure.

## 3. Selection order

List occupied sites lexicographically by $(x,y)$. Visit unordered diagonal pairs in lexicographic order of their sorted endpoints, i.e. $(x,y)$ paired first with $(x+1,y-1)$ then $(x+1,y+1)$ when present. Try longitudinal axis $k=0$ then $1$. Sort that pair by $k$ as $a,b$. Keep the option exactly if $(\sigma_{a,k},\sigma_{b,k})=(+1,-1)$.

An option is a chain $C$ with cut $i=a_k$, rise $s=b_t-a_t$ and frame sign $d_C=(1-2k)s$. Its five sites $p^{(j)}$ have longitudinal rank $j$ and transverse coordinate $a_t$ if $j\le i$, otherwise $b_t$. All must be occupied. The left arm is $0,\dots,i$ and the right arm is $4,\dots,i+1$, both read towards the switch. Ranks $i,i+1$ are terminals. A site is outward if $\sigma_{s_j,t}$ differs from $s$ on the left or $-s$ on the right. List outward ranks in increasing numerical order.

Take one option per doubly compressed pair by Cartesian product, in pair order. For each such choice, mark its covered cuts $(k,i)$. In lexicographic order of the remaining cuts, take one **singly** compressed option per cut, in the same pair order. Append those chains after the double choices. An empty list of factors has one empty product. An empty factor gives no selection. In all products the last factor varies fastest.

| Assignment | Vacancy permutation | Selections checked | Rows |
|---|---|---|---:|
| 1608 | 2 4 0 1 3 | 0–63 | 16,812 |
| 2079 | 2 0 4 1 3 | 0–95 | 28,718 |
| 3353 | 2 4 1 0 3 | 0–47 | 12,992 |
| 6420 | 1 4 2 0 3 | 0–80 | 18,084 |

Row 1608 uses the upper half of the closed split at $y_1=27/8$. The
lower half is excluded geometrically in the 11-case checker. The
original submission checked selection 17 on both halves. This route
checks it once, removing one certificate and its 208 rows. The
enclosures remain hypotheses of the row calculation.

## 4. Row order and shared quantities

Number the selected chains $a$ in product order. Columns $7a+j$ for $j=0,\dots,4$ are $X_{aj}=2F(z_{aj})$ of the clipped tile slopes, $7a+5$ is $B_a=2F(b_a)$ of the switch slope, and $7a+6$ is $T_a=\eta_a$ of the residual variation. All are nonnegative. Every row below is a linear form required to be nonnegative, except the final group, where the form must be strictly positive.

**First group.** In chain order visit ranks 0 to 4. At terminals append $B_a-X_{aj}$. Else let $r$ be the rank one step closer to the switch and append $X_{ar}-X_{aj}$. Record a free arc $(a,j)\to(a,r)$ in the same order. After the five rows append $X_{ai}+X_{a,i+1}-B_a$. The switch normal belongs to one terminal tile, whose slope is unchanged there by clipping.

During this traversal record for each site its occurrences $(a,j)$ in encounter order. Visit distinct sites later in order of **first occurrence**. For a key $(p,k)$ let its pins be the occurrences at $p$ on chains of longitudinal axis $k$, in encounter order. Mark a key as zero when a chain has two inward terminals and either $i=0$ with $p=p^{(1)}$, or $i=3$ with $p=p^{(3)}$, using that chain's longitudinal $k$. This is the two-terminal shortening of B4.

For each arm take the range of the numbers $D_{p^{(j)},t}$ at inward sites and $-D_{p^{(j)},t}$ at outward sites, with 0 included. The larger arm range is $W_a$. Require $\lambda_a=\downarrow(\gamma-W_a/2-E/4)>0$.

Initialize $c(p,t)=C_{p,t}$ for every key used by an outward site. Define $R_a(j)$ for a suffix towards the switch together with the whole opposite arm. Retain ranks $j,\ldots,4$ if $j\le i$, else $0,\ldots,j$. For each arm take the maximum of zero and $c(p^{(r)},t)$ over retained outward ranks $r$. Add the two maxima and $N_aE/2$, where $N_a$ counts outward terminals. Raise the sum to $.01$ if smaller. Four times, update **simultaneously** every key to

$$
 c(p,k)\gets\min\left(\{c(p,k)\}\cup
 \{E R_a(j):(a,j)\text{ is a pin of }(p,k)\}\right).
$$

Recompute $R$ from final caps. Set $h_a=R_a(0)/\lambda_a$. The full-chain rate uses rank 0.

**Second group.** At each distinct site in the order specified above, traverse all ordered pairs of different occurrences $u=(a,j)$, $v=(b,r)$ in nested encounter order. Write $X_u=X_{aj}$. Append the two rows in the indicated order.

| Frame signs | Row one | Row two | Walk data |
|---|---|---|---|
| Equal | $X_v+ET_b-X_u$ | $X_v+m(h_b+h_b^2/4)B_b-X_u$ | Append arc $u\to v$ with fee $b$ |
| Opposite | $ET_b/2-X_u$ | $mh_b^2B_b/4-X_u$ | Append starting label $(b)$ at $u$ |

The residual at any site is at most half the arm variation. Equal signs give $z_u\le z_v+T_b/2$, opposite signs give $z_u\le T_b/2$. The rows follow using $2F'(z)\le2E$, $2F(z)\le z^2$, $z^2\le m\,2F(z)$, $z_v\le b_b$ and $T_b\le h_b b_b$. In the second equal-sign row use $2F(z_u)-2F(z_v)\le z_u^2-z_v^2$ when $z_u\ge z_v$. For the opposite-sign linear row use $z_u^2\le E z_u$.

**Walk order.** A label $L$ at $u$ certifies $2z_u\le\sum_{b\in L}T_b$, counting repetitions. Initialize all starting labels in order without deduplicating. Take the free arcs first, then the fee arcs, in recorded order. Make up to 20 in-place sweeps. On each arc $u\to v$ traverse the current labels of $v$ in order. Append the fee, if any, to each label and sort it numerically. If an existing label at $u$ has support contained in the candidate's support, discard the candidate. Otherwise remove the old labels whose support contains the candidate's support, keep the others in order and append the candidate. Stop after a sweep with no insertion. Support here discards multiplicities **only to choose which valid labels to retain**. It is never used to evaluate a sum. Free arcs use monotonicity and the other arcs use the preceding residual bounds, so every retained walk supplies a valid upper bound. Discarding valid alternatives weakens the search.

**Third group.** In chain order form $-\,\lambda_a T_a-\sum_j P_j$, where $r$ is the rank one step towards the wall on that arm, and $X_{ar}=0$ when absent. At an inward site use $P_j=(1/2-\beta_{p^{(j)},k})X_{aj}+\beta_{p^{(j)},k}X_{ar}$, using the site $p^{(j)}$ as the subscript of $\beta$. At an outward site use $P_j=-X_{aj}/2+c_0X_{ar}$. For clarity, $P_j$ on the left of these last identities denotes the contribution in B3.

For each outward $j$ in increasing order, take key $(p,t)$ at its site. Construct its alternative terms as follows.

1. For a marked zero key use only the zero term and skip the other alternatives.
2. First, for each pin $(b,r)$ of that key append $mR_b(r)(B_a+B_b)/2$. Indeed $\Delta_j(q_j-p_j)\le R_b(r)b_b b_a$ by B4, then use $2uv\le u^2+v^2$.
3. Next, for a nonterminal take the list of walk labels at its successor towards the switch. For a terminal take the product of the lists at ranks $i,i+1$ in that order. For each choice concatenate its labels into $L$ and append $c(p,t)\sum_{b\in L} T_b/2$. This bounds the excess product since the next clipped tile bounds the outgoing slope, and the two terminal slopes together bound the switch.

For each product of the outward lists, add the chosen terms to the base form and append one **strict** row, by B3 inequality (4). With no outward sites there is exactly one such row. An empty list at an outward site gives no strict row for that chain.

## 5. Rounding and comparison

Within a row sum exact terms in each column, omit exact zeros, then replace each remaining $v$ by $\lceil 10000v\rceil$, including for negative $v$. Retain a resulting zero in the serialized row if its unrounded coefficient was nonzero. Increasing coefficients preserves each necessary inequality on nonnegative unknowns.

Read each `../11-cases/grid/<label>.json` as a list in selection order. The label is the original decimal assignment number as a string. Each witness lists strictly increasing row indices and positive integer weights. Require a strict row among them and a nonpositive weighted sum in **every** column. The weighted inequality would then be both strictly positive and nonpositive.

For the comparison hash, in event order and then increasing numeric selection index concatenate the UTF-8 compact JSON serializations of `[label,index,rows]`. Each row is `[strict,coefficient_map]`. Use a Boolean, integer column keys sorted numerically before JSON conversion and no whitespace or record separators. SHA-256 over 76,606 rows, including unused rows, gives

`0877c690033850e8f25dfd6d1f6015f777b64575cdfc368809ae84d59cc50037`

The digest is a reproducibility check. The program performs the integer contradictions first.
