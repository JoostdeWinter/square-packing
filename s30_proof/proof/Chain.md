# Using the wall margin in a six-tile chain

This note extends sections 8 and 9 of Joost de Winter's 5.98 proof. Every application checks the same separation premise as section 8. In particular, if a path has one edge on which separation was assumed, the test rules out only that direction for that pair. The code needs another path that excludes the perpendicular direction for the same pair before it can terminate the branch.

Write $D=10^6$ and use unit lengths in the argument. Let $g$ be the margin in ticks of the current search row. Each wall has a clear margin of at least $g/D$. In the notation of section 8, summing the five strict pair inequalities and the two wall inequalities gives

$$
 -2g/D > \sum_{i=1}^6 \left[\frac{h(z_i,t_{i-1})+h(z_i,t_i)-2}{2}
                         +(t_i-t_{i-1}) y_i\right].
$$

The sign follows because the span available to the six tiles is at most $6-2g/D$. The strict pair separations follow by scaling the assumed smaller packing, as in section 1. We can rule out the chain whenever the sum has lower bound $-2g/D$.

## 1. A better coefficient for the signed path

For $|z|,|t|\le e\le 0.620$ let $u=|z|$ and $H=\sqrt{1+u^2}$. Direct expansion gives

$$
h(z,t)-1 = H-1+\frac{z(t-z)+|t-z|}{H}
 \ \ge\ H-1+\frac{1-u}{H}|t-z|.
$$

If $e>0$, then $|t-z|\le u+e$. Thus we may use the coefficient
$(1-u)/H+(H-1)/(u+e)$. It is nonincreasing in $u$ on $[0,e]$. The first derivative contribution is $-(1+u)/H^3\le-1/H$ and the second is at most $u/((u+e)H)$. At $u=e$ use $\sqrt{1+e^2}\le1+e^2/2$ and rationalize the numerator of the second term to obtain

$$
 h(z,t)-1\ge
 \left(\frac{2(1-e)}{2+e^2}+\frac e{4+e^2}\right)|t-z|.
$$

The same formula holds at $e=0$ directly. Each fraction is rounded down to integer millionths separately. This changes only the coefficient in the signed level test of section 8. Mode bit 262144 enables this change. A positive conclusion still uses the strict inequality above.

## 2. A wall-margin test for two parts of a chain

Choose a split after tile $m$, with $1\le m\le5$. Read the left part from the left wall and the right part in reverse order after a half turn. Both lists of slopes start at zero and end at the same separating slope $b$. As in section 9, require the absolute slopes to be at most $0.44$ and the transverse range on each part to be at most the corresponding $G(e)$ in that section. The slope bound used for each part includes the opposite tile at the split.

Keep the bounds $Y_i\le y_i-F(z_i)/2$ and $Z_i\ge y_i+F(z_i)/2$ from section 9, where $F(z)=\sqrt{1+z^2}-1$. The original proof checks if all six intervals fit inside a single unit interval. Here they may span more than one unit.

Choose any common reference $M$ and apply the suffix-minimum reduction of section 9 separately to both parts. Its variation estimate needs only the transverse range within each part. In particular this step is valid for unrestricted $M$. The total sum cannot increase and the endpoint slopes remain unchanged. The new absolute tile slopes can only decrease, so the bounds $Y_i,Z_i$ remain valid. For $b<0$, also negate the reduced slopes and replace $W$ by $1-W$ as in section 9. On either part the new sequence is nondecreasing from zero to $|b|$.

For one tile let $p,z,q$ denote incoming, tile and outgoing slopes in this sequence. We have $0\le p\le z\le q\le0.44$. With $H=(1+z/\sqrt{1+z^2}-1/\sqrt{1+z^2})/2$ and $f=(z/\sqrt{1+z^2}+1/\sqrt{1+z^2}-1)/2\ge0$, the tile contribution is

$$
 L=F(z)+(W-H)(z-p)+(W+f)(q-z).
$$

We claim
$$
 L\ge (W-F(z)/2)(q-p)+0.47p^2. \tag{1}
$$

After subtracting the first term on the right, discard the nonnegative term $(f+F(z)/2)(q-z)$. The rest is affine in $p$. At $p=0$ its value is
$[uF(z)+(F(z)-u)z]/2\ge0$ with $u=1-1/\sqrt{1+z^2}$. At $p=z$ it equals $F(z)$. For $z>0$ interpolation gives at least $pF(z)/z=pz/(1+\sqrt{1+z^2})\ge0.47p^2$. For $z=0$ the inequality is immediate.

### Accounting for the level crossings

For almost every $t\in(0,|b|)$ there is exactly one tile $i\le m$ with $p<t<q$ in the left part and one tile $j>m$ in the right part. If $b\ge0$, the sum of their two coefficients $W-F(z)/2$ is at least $1+Y_i-Z_j$. This uses the left and right definitions $W=y-M+1/2$ and $W=M-y+1/2$. For $b<0$ the corresponding bound is $1+Y_j-Z_i$. All contributions of $M$ cancel.

Each of the $j-i-1$ strictly intermediate tiles has incoming slope $p\ge t$ when read from its own wall. The second term of (1) is the integral of $0.94t$ from $0$ to $p$. Thus every such tile supplies at least $0.94t$ at this level. Combining the two terms in (1), the sum in the strict chain inequality is at least

$$
 -\int_0^{|b|} \max\big(0,\ \max_{0\le n\le4}(A_n-0.94nt)\big)\,dt,
$$

where $A_n$ is the maximum of zero and both $Z_j-Y_i-1$ and $Z_i-Y_j-1$ over all $i\le m<j$ with $j-i-1=n$. An empty maximum contributes zero. The same conclusion for $b=0$ follows from the constant reduced sequences. An upper bound on this integral of at most $2g/D$ excludes the chain.

### Integer implementation

Mode bit 131072 enables this test inside the two-part test. The centre bounds $Y,Z$ and the excesses $A_n$ in the code are now in ticks. Let $e$ be the larger of the two integer upper bounds, in thousandths, on the absolute tile slopes at the split. The separator belongs to one of these tiles, so $|b|\le e/1000$. Extend the integral to that endpoint. The integrand is nonnegative and convex, as a maximum of affine functions. Its trapezoidal sum is an upper bound. For $k=0,\ldots,10$ use the exact tick values

$$
 v_k=\max_{0\le n\le4}(A_n-94nek).
$$

The $n=0$ term is nonnegative. It suffices to check

$$
 e(v_0+2v_1+\cdots+2v_9+v_{10})\le40000g.
$$

Before computing the sum, the code also accepts the simpler sufficient bound $e\max(0,\max_i Z_i-\min_i Y_i-D)\le2000g$. If $eA_0>2000g$, the trapezoidal upper bound cannot pass and the test for this split may be omitted. Here $e\le440$, $A_n\le4D$ and the largest trapezoidal product is at most $35,200,000,000$, within signed 64-bit arithmetic. The chain search can stop early without a deduction. Its trials of possible splits do not introduce new assumptions about the actual packing.

## 3. Mandatory levels of the middle separating slope

Mode bit 524288 enables an additional test in the same two-part argument. It can exclude a chain even at zero margin. We use both an upper bound $e/1000$ and a lower bound $a/1000$ for the magnitude of the middle separating slope $b$.

### Geometric lower bound

For the two tiles on the split let $X$ bound the longitudinal centre advance from above, and let $Y$ bound the absolute transverse difference from above, in ticks. If $X\ge D$, this extra test is skipped. Otherwise strict separation of the two inscribed disks in direction $(1,b)$ requires

$$
 X+|b|Y>D\sqrt{1+b^2}\ge D.
$$

The normal must be a side normal of one of these two tiles. For each of their live orientation bins let $l$ and $u$ be outward lower and upper bounds in thousandths on the corresponding absolute slope. The test only uses bins inside the slope limit $0.44$, so the absolute slope is monotone on each such bin and endpoint evaluation suffices. Exclude from this list of possible separating normals any bin with $1000X+uY\le1000D$. This step leaves the centre and angular domains unchanged. If no bin remains, the required forward separation is impossible. Otherwise $Y>0$ and

$$
 a=\max\left(\min_{\rm remaining} l,\ \left\lfloor\frac{1000(D-X)}{Y}\right\rfloor\right)
 \quad\text{satisfies}\quad a/1000\le |b|\le e/1000.
$$

The suffix reduction preserves the terminal slope. When $a=0$, the additional test is skipped.

### Signed integral on the mandatory interval

For $n=0,\ldots,4$ let $B_n$ be the greatest of $Z_j-Y_i-D$ and $Z_i-Y_j-D$ for the pairs with $i\le m<j$ and $j-i-1=n$, using tick coordinates. The implementation initializes these maxima at $-D$, a safe lower limit on the maximum of the two differences because $Y_i\le Z_i$ and $Y_j\le Z_j$. Put

$$
 V(r)=\max_{0\le n\le4}(B_n-0.94Dnr).
$$

For every level below $|b|$ the crossing argument bounds the loss in ticks above by $V(r)$, including its **negative** values. Consequently, an upper bound for the integrated loss is

$$
 \int_0^{a/1000}V(r)\,dr
 +\int_{a/1000}^{e/1000}\max(0,V(r))\,dr .
$$

Indeed the first segment is always traversed and the second covers the unknown remainder using a nonnegative integrand. Both integrands are convex. On either segment starting at $s/1000$ with width $w/1000$ the eleven trapezoid heights are $\max_n(B_n-94n(10s+wk))$ for $k=0,\ldots,10$, with zero included only on the second segment. Add the two endpoint-weighted sums multiplied by their respective widths $w$. The exclusion threshold remains $40000g$. Using signed arithmetic is essential. The value in absolute magnitude is bounded by $20e\cdot4D$, as in section 2. A zero width contributes zero.

The first version of the two-part test remains available after this test fails. This rule assumes precisely the same separation premise, including the treatment of a conditional link. A false result can only mean that the branch requires more work.
