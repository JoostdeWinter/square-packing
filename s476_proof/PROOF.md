# A faster proof replay for 476 squares

**Claim under review.** Write $s(n)$ for the infimum of the side of a square containing $n$ closed unit squares with disjoint interiors. Rotations are independent. The finite certificate in this package gives

$$
   s(476)=22,\qquad
   \mu((0,22)^2)=\frac{294387744499304}{618475290624}
                 =475.9895002471\ldots .
$$

The table is unchanged. The improvement is a sharper estimate of the change in area under motion and a replay that reads the subdivisions from a file. The replay checks every final region with signed integer arithmetic and overflow traps.

**Why the certificate suffices.** The nonnegative measure $\mu$ has piecewise constant area density and extra weight along integer lines. The computational claim is that every closed unit square strictly inside the open board has weight at least one. If 476 tiles fit on a smaller board, enlarge the whole packing slightly, keeping it strictly inside the open board. A concentric closed unit tile lies strictly inside each enlarged tile. These new tiles are disjoint even along their boundaries. Their total weight would be at least 476, exceeding the board's weight. This argument handles weight on shared lines. A grid with eight tiles removed gives the upper bound.

**Measured work.** All rows use the same certificate. Times are CPU seconds summed across workers for one pass, excluding compilation and guide compression. The original measurements come from the earlier study. Machine load varied.

| Check | Numerical bound evaluations | CPU seconds |
|:---|---:|---:|
| Original search in eleven parts | 538,222,840 | 2,267.64 |
| Revised search with guide output | 69,908,189 | 259.26 |
| Guided verification | 35,148,472 | 116.37 |

The guided run used 45.97 elapsed seconds with four workers. A separate invocation of the complete launcher used 52.91 elapsed seconds including compilation and unpacking. There were no unresolved boxes in either run.

**Scope and attribution.** The baseline is asa.jp's MIT-licensed checker from issue #1399 and its proof, supplied in the original folder. The 476 table and this acceleration were developed with OpenAI ChatGPT. This note supplements section 5 of the original proof. The earlier Lean work covers the original method. The revised estimate and C implementation still require independent review.

# A bound for one moving edge

Use the notation of the original section 5.3. On each edge let $t\in[0,1]$ be its linear parameter. Put $g$ equal to the area density minus one. Interpolate linearly in position and angle from the box centre ($\lambda=0$) to any tested position ($\lambda=1$). The sign of each edge's slope in either coordinate stays fixed for positive angles through $\pi/4$.

**Crossing lemma.** Fix one axis, one grid line and one edge. Let $D>0$ be the absolute change in that coordinate along the reference edge, measured in cells. Suppose each coordinate on the moving edge differs from the affine reference coordinate by at most $\epsilon+\lambda H$. Suppose also that the grid crossing used by the reference cell labels is displaced by at most $\delta$ in parameter $t$. The length of parameters whose side of this line differs between those labels and the moving edge, integrated over $\lambda$ from zero to one, is at most

$$
       L=\min\left(1,\frac{\epsilon+H/2}{D}+\delta\right).
$$

**Proof.** Reverse the direction of the coordinate if needed. At fixed $\lambda$ the two sets of parameters below the line are initial intervals. Their difference lies on just one side of the reference crossing. Every changed point is within $(\epsilon+\lambda H)/D+\delta$ of that crossing. This also applies if a crossing lies outside the segment, by extending the affine coordinate first and clipping to $[0,1]$. Integrate and use the trivial upper bound one. The side may vary with $\lambda$, so charge the larger of the two possible jumps at each grid line. A sum of the two jumps is unnecessary.

**From crossings to density.** The radii used below are strictly less than a cell. In each coordinate the label therefore changes by at most one. For each of the four sides of a cell the code stores the maximum of the direct absolute density difference and half of either diagonal difference across that side, rounded up. A change to a direct neighbour is paid by one side. A diagonal change is paid by both crossed sides, each of which supplies at least half the required amount.

For each grid line $m$ take the largest eligible charge $d_m$ on the reference edge from either side. Summing $L_m d_m$ over both axes and all lines bounds the mean absolute density change. This sum is called $J$. The same argument applies after multiplying each charge by any upper bound on a nonnegative local weight. Page 3 gives the weight needed for rotations.

# Applying the lemma to the gradient

Write $c=\cos\theta$ and $s=\sin\theta$. In the edge order of the original proof put $(a_1,a_2,a_3,a_4)=(s^2,sc,c^2,1-sc)$. The rotational derivative contributed by edge $i$ is the integral of $(a_i-t)g$ along that edge. Use the crossing lemma a second time with charges multiplied by a bound for $|a_i-t|$ over each reference segment and the whole angular interval. Call the resulting sum $A_i$.

Let $I_i$ be the integral of the reference density along the edge, with parameter from zero to one. In unit-square coordinates let $h$ bound angular displacement in radians. All four functions $a_i$ and both trigonometric functions have derivative of magnitude at most one. A bar denotes a reference value. For example,

$$
 (a_i-t)g_\lambda-(\bar a_i-t)\bar g
   =(a_i-t)(g_\lambda-\bar g)+(a_i-\bar a_i)\bar g .
$$

The second coefficient is independent of $t$. Its contribution is bounded using $|I_i|$. With exact reference values put $B=h\sum_i|I_i|$. Integrated bounds for the three gradient errors are

$$
\begin{aligned}
 V_x&=(\bar c+h)(J_1+J_3)+(\bar s+h)(J_2+J_4)+B,\\
 V_y&=(\bar s+h)(J_1+J_3)+(\bar c+h)(J_2+J_4)+B,\\
 V_\theta&=\sum_i A_i+B .
\end{aligned}
$$

Consequently the area term at displacement $\Delta$ is at least its centre value plus $\bar G\cdot\Delta-\sum_k V_k|\Delta_k|$, with $\bar G$ the reference gradient. This follows by integration along the segment. Only the integrated error is used. The estimate need not bound the gradient error at the far endpoint alone.

**Movement radii.** In cell coordinates write $C=12c$, $S=12s$. Angular velocities of the four vertices in order are $(0,-S),(C,0),(C-S,C),(-S,C-S)$. At fixed $t$ the velocity is a convex combination of the two endpoint velocities. Thus the four pairs of absolute speed limits are $(C,S),(C,C),(D_*,C),(S,D_*)$, where $D_*=\max(S,|C-S|)$. Take upper bounds over the box and cap at 12. Multiply by $h$ and add the positional half-width in each coordinate to obtain $H$ in the crossing lemma. The code rounds these limits upwards as described next.

# Rounding and the edge traversal

**Scales.** The coordinate unit is $2^{-48}$ of a cell, the edge-parameter unit is $2^{-58}$ and the angle unit is $2^{-52}$ radians. Use the same centre and upper bound $h$ as the original checker. Each reference $C,S$ has error at most two coordinate units. The resulting coordinate error anywhere on the segment is at most four units. For the speed limits on page 3 use the rounded $C,S$ plus $12h$ and a rounding allowance. For $C-S$ use twice that allowance and twice the motion. Specifically, $m=\lceil 12h\,2^{48}\rceil+8$. The code uses $C+m+8$, $S+m+8$, and $\max(S,|C-S|)+2m+8$ in coordinate units, capped by the global speed as above. The radius $r$ includes at least 16 extra coordinate units beyond $H$. Every accepted box has both radii strictly below a cell.

**Reference labels.** In $2^{-58}$ time units let $T=2^{58}$ and let $D$ now denote the positive absolute edge component in coordinate units. The first crossing time at distance $d$ is $\lfloor dT/D\rfloor$. The step is $\lfloor 2^{48}T/D\rfloor$. When this step is unsaturated, multiplying it by $d/2^{48}$ and rounding down undershoots the first time by at most one unit. An integer comparison adds one exactly when needed. Later crossings use the rounded step. Since an edge component spans at most 12 cells, even counting both endpoints the time error is below 16 units. Times saturated at $8T$ may be treated as their unsaturated values outside the traversal interval.

**Which segments are eligible.** Each reference segment tests the preceding and the next line along both axes. With an unsaturated step, $\rho$ is the rounded product of the step by $r/2^{48}$ plus 64 time units. The two downward roundings lose less than two units. Use the interval from crossing time minus $\rho$ to crossing time plus $\rho$. This includes every possible crossing, allowing also the 16 units of time error. The initial preceding line uses first time minus step. Equality at a single endpoint has zero length. With a saturated step, initial eligibility is calculated directly from the distances. Subsequent unsaturated crossing times round down. Capping a future time only starts eligibility earlier. If the radius in time saturates, its cap already covers the full unit interval.

**Charge per line.** The code uses $\min(T,\lceil\rho/2\rceil)$ time units. Before capping this allows at least $rT/(2D)+31$ in the unsaturated case, enough for $(4+H/2)T/D+16$. If saturated, the whole interval is charged. The extra coordinate radius also covers the label error, at most $16\cdot12/1024<1$ coordinate unit. Hence the one-cell neighbour test remains valid.

# Integer checks and completeness

**Angular weights.** On a reference segment $[t_0,t_1]$ the code rounds $256\bar a_i$ and $256t_j$ down. It uses the larger of the two signed endpoint distances, adds $3+\lfloor256h\rfloor$ and caps at 256. The value divided by 256 bounds $|a_i-t|$. Rounding the two endpoints of a difference down costs less than one unit in their difference. The allowance covers this, the downward rounding of $256h$ and the tiny error in the rounded coefficient. The unweighted and weighted maxima for one line are kept separately. When the edge advances to the next cell, its next-line accumulator becomes the preceding-line accumulator, preserving contributions from both sides of that same line.

**Remaining arithmetic.** As in the original implementation the first moments and area integral use the rounded traversal. The angular coefficient error from a product of the rounded $C,S$, including the final downward shift, is at most $(48+1+2^{-44})/(144\cdot2^{48})$, below $8/(12\cdot2^{48})$. Replacing $h$ by $m/(12\cdot2^{48})$ in the coefficient allowances thus covers it, as well as the simpler sine and cosine errors. Jump integrals are rounded up. The original slack of 16,384 ticks and the line formulas in sections 5.4 to 5.6 are retained. The movement argument uses the actual reference cell labels from the traversal, so these labels are the same in the first moments and in the jump estimates.

**Complete replay.** For $u=\tan(\theta/2)$ the two position coordinates each have 132 starting intervals. The 27 angular intervals of width at most $1/64$ end at the upward rounding of $\sqrt{2}-1$. Symmetry reduces to centres in the lower-left quarter. Swapping the two axes within that quarter lets us use nonnegative tilt through 45 degrees. The 470,448 roots are reconstructed independently of the guide. Each split halves the indicated coordinate and checks both halves. Every terminal instruction must pass a fresh calculation. An outside-quarter test uses the minimum width at the lower angle. For positive angles the two numerical rules use the original paired-line or first-order estimate with the revised area term. For zero angle use continuity from above of the finite measure on closed neighbourhoods of the upright tile, as in the original proof.

**Counts.** There were 34,759,717 splits, 28,010,571 first-order leaves, 7,137,901 paired-line leaves and 81,693 symmetry exclusions. Terminal counts sum to the roots plus the splits. The minimum accepted lower estimate was 7,899 ticks after slack, where a tick is $1/(144\cdot2^{44})$. The 478 rational comparisons in the package serve as diagnostics. Only the complete replay checks all regions.

