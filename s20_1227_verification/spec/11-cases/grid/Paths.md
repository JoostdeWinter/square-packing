# Why five squares can be enough

Write the board as $[0,5]^2$ and assume positive clearance. All coordinates in the proof are in unit lengths. For the grid calculation here, the extrema are exact multiples of $10^{-7}$, and the common absolute slope bound is rounded up to a multiple of $1/1000$. On a quarter-turn chart $t=\tan(\theta/2)$ the coordinates of the unit direction are $(1-t^2,2t)/(1+t^2)$. The maximum absolute slope relative to a nearest axis occurs at a chart endpoint or is 1 if the chart crosses the diagonal.

## A path with one change of row

Choose five distinct tiles, listed from left to right. At each step suppose an edge normal $(1,t)$ of one of the two tiles separates them strictly in the forward direction. A change of row occurs after tile $r$, where $1\le r\le4$. Up to reflection, write $y=M-1/2+Y$ on the first part and $y=M+1/2-Y$ on the other. The actual center coordinates determine each $Y$. Turn the second part through a half-turn and read it backwards, starting from the right wall. Each arm now ends in the same separating slope $b$ at the change of row. The half-turn leaves slopes unchanged.

For a signed tile slope $z$ from the nearest axis set
$$
 c=(1+z^2)^{-1/2},\quad F(z)=1/c-1,\qquad
 h(z,t)=c(1+zt+|z-t|).
$$
Here $h$ is the full width in the unnormalized normal. Suppose each arm has a bound $e>0$ on the absolute value of every tile slope and every separating slope, including the switch slope $b$. The condition $G(e)>0$ below forces $e<1$, so $1+zt$ is positive and needs no absolute value in $h$. Define
$$G(e)=\frac{1-3e/2-e^2/2}{(1+e^2)^2}.$$

**Path lemma.** The separating normals cannot all exist if, on each arm,

* $G(e)>0$ and the range of $Y$ is at most $G(e)$,
* each tile satisfies $F(z)/2\le Y\le1-F(z)/2$.

Indeed, summing the two wall supports and four strict step inequalities and subtracting the five nominal unit lengths gives
$$
 0>\sum L,\qquad L=\frac{h(z,p)+h(z,q)-2}{2}+(p-q)(1/2-Y),
$$
with $p,q$ the incoming and outgoing slopes in the reading order of each arm. At a wall $p=0$. The switch normal occurs in both terminal widths, with the transverse terms obtained using the two opposite offsets from $M$.

### Removing reversals

Interleave wall slope 0, tile slopes and separating slopes up to $b$. For $b\ge0$ replace each entry by the maximum of zero and the minimum over its suffix. For $b<0$ negate before and after the operation. The result is monotone and preserves endpoints. Every nonzero new increment is contained in the old one with the same orientation. The absolute value of each entry weakly decreases. On any edge, the length removed equals the absolute change $r$ in the residual, defined as original minus new.

Put $A=\arctan e$ and $\phi(u)=\cos u+\sin u-1$. The old and new angle differences on each edge are bounded respectively by $2A$ and $A$. The shortening in angle is at least $r/(1+e^2)$. Concavity gives a lower bound for the secant slope of $\phi$ equal to the secant slope from $A$ to $2A$. For this estimate use
$$
 \phi(2A)-\phi(A)=
 \frac{1+2e-e^2-(1+e)\sqrt{1+e^2}}{1+e^2}
 \ \ge\ \frac{e(1-3e/2-e^2/2)}{1+e^2}.
$$
Since $A\le e$, the right side is positive under the stated condition. The width is $\sqrt{1+t^2}(1+\phi(|\arctan z-\arctan t|))$. Its prefactor weakly decreases. The old width therefore exceeds or equals the new width plus $G(e)r$.

On each arm the residual at both ends is zero. Subtract the midpoint of the range of $1/2-Y$ from the transverse coefficients without changing the total residual contribution. Its absolute value is then bounded by half that range times the total residual variation. This uses the triangle inequality when sampling only the normals. The width savings cover this loss. The actual sum dominates the clipped sum.

### The remaining monotone slopes

For $b<0$ negate all clipped slopes and replace $Y$ by $1-Y$. This preserves $L$ and the hypotheses because clipping decreases $F$. Thus $0\le p\le z\le q$. Set $s=zc$, $u=1-c$, $H=(s+u)/2$, $f=(s-u)/2$. Expansion gives
$$
 L=F+(Y-H)(z-p)+(Y+f)(q-z).
$$
If $Y\ge H$ this is nonnegative. Otherwise
$$
 L\ge F-Hz+Yz=u(F-z)/2+Yz\ge0
$$
since $u\le F$ and $Y\ge F/2$. This contradicts the strict sum. A straight row of five with transverse range at most $G(e)$ follows directly by clipping between two zero wall slopes, with no restriction on the individual offsets.

## Certifying offsets

The upper test and the first lower test use $F(z)/2\le z^2/4$ on each bin. Two further lower tests follow. Write $d=M-1$ on the lower arm, $d=4-M$ on the upper. It suffices to show that the center is at distance at least $d+1/2+F(z)/2$ from the corresponding wall.

**Line through the center.** At the selected center's abscissa its own vertical chord has half-length $\sqrt{1+z^2}/2$. If $d$ other tiles between the center and the wall each contribute a unit chord or longer, the required bound follows. For each predecessor the interval of such lines is centered at its abscissa and has radius $(c+s)/2-cs$, now using nonnegative $c,s$ for the direction cosines. This follows by clipping the line against the four faces. The verifier intersects the guaranteed intervals from all bins and allows the choice of predecessors to depend on the selected bin. Their centers lie at least $0.208$ farther toward the wall. A chord of length at least one lies in a circumdisk of radius $1/\sqrt2$, so its midpoint differs from the center along the line by at most $1/\sqrt2-1/2<0.208$. The selected chord is centered, and disjointness forces the required order.

**An arm perpendicular to the path.** Alternatively follow $d$ predecessors from the wall to the tile, checking that every separation is longitudinal. Clip as above, ending at the last tile slope of absolute value $a$ after reflecting to make it nonnegative. Use the same range test $G(e)$ on all transverse coordinates. The final normal before this tile has clipped slope $p$, or zero at the wall. The wall-to-center distance in excess of $d+1/2$ is at least
$$
 f(a)+F(p)-Up,\qquad f(a)=\tfrac12\left((1+a)/\sqrt{1+a^2}-1\right),
$$
where $U$ bounds the absolute transverse difference between the last center and each earlier center. To see this, the clipped increments in angle sum to $\arctan a$, so the sum of $\phi$ on them is at least $\phi(\arctan a)$ by concavity. Every interior normal occurs twice, thus the prefactor supplies at least $F(p)$ in addition. Summation by parts on the nondecreasing clipped normals bounds the transverse loss by $Up$. The residual is covered as before, extending the sampled normals by zero residual at the final tile.

The verifier uses $e\le0.44$ and $U\le 1/2-a_{\max}^2/4$. Thus $a\le c/2$ and $U\le c/2$ for $c=(1+a^2)^{-1/2}$. Since $F(a)-F(p)\le a(a-p)$ and $f(a)+F(a)/2=(ac+c+1/c-2)/2\ge ac/2$, the distance excess is at least $F(a)/2$ as required.

## Checking the normals

Disjoint closed squares at positive distance strictly separate on some edge normal. For a forward step bound the longitudinal center difference by $[x_-,x_+]$, the absolute transverse difference by $y_+$, and both absolute slopes by $a$. The test $x_->ay_+$ fixes the forward orientation for a longitudinal normal. If $x_+\ge a$ and $(y_++ax_+)^2\le1+a^2$, transverse separation is impossible. Indeed $y_++t x_+-\sqrt{1+t^2}$ increases for $0\le t\le a$ and the inscribed disks require projected distance strictly greater than one on a unit normal.

If all four steps are forced, one path suffices. Otherwise the program looks for two paths, one per coordinate direction, sharing the same unordered switch pair. Either possible separating axis at that pair leads to a contradiction. Both paths test every other step. All decisions use integers or fractions.

