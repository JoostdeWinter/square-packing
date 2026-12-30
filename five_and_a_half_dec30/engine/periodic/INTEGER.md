# Integer bounds for the periodic area correction

The geometric estimate is the one in Section 4 of [the original proof](PROOF.md). This version changes how the bound is evaluated in `src/check.cpp`. It supersedes the floating-point allowance for $E$ in Section 5 of that document. This note treats that change. The original chord estimates, corner integration and proof of the periodic extension still apply.

## Scale and endpoint enclosures

Let $G=10^9$, $D=2^{24}$, $F=2^{18}$ and $R=2^{54}$ (called `UQ` in the source). Coordinates of walls and knots have denominator $G$, densities have denominator $D$, and an affine center coefficient $q$ or $z$ has denominator $GF$. In a positive slope interval $[t_0,t_1]$ both endpoints are multiples of $1/D$. The original initial intervals and every bisection satisfy $t_1/t_0\le 8$ when $t_0>0$. This is asserted. For an interval starting at zero we use the original bound $4\rho_{\max}t_1$ with an integer local maximum.

`ExactSlope` stores $Rt_0$ and $Rt_1$ exactly. The integer $r$ for each endpoint obeys

$$r^2\le R^2+(Rt)^2<(r+1)^2.$$

The floating square root only proposes a starting value. Integer comparisons correct it and certify both inequalities. Thus $\cos\theta$ is between $R/(r+1)$ and $R/r$. Multiplying by $t$ bounds $\sin\theta$. The quantities `dm`, `dx` and `em` enclose, in the necessary directions,

$$\frac{1-t_1}{2\sqrt{1+t_1^2}},\qquad
\frac{1-t_0}{2\sqrt{1+t_0^2}},\qquad
\frac{1+t_1}{2\sqrt{1+t_1^2}}.$$

The first two use the decreasing function $(1-t)/\sqrt{1+t^2}$. The third uses the increasing function $(1+t)/\sqrt{1+t^2}$ on $[0,1]$. The first is a lower bound. The other two are upper bounds. The row traversal encloses the abscissa $X+\sqrt{1+t^2}/2-(y-Y)t$ by choosing the appropriate endpoints according to the sign of the displacement. Its extra three grid ticks only widen the enclosure. The nominal center widths are rounded up using the maximum at the two slope endpoints. The center functions are affine in slope.

## Directed arithmetic

`mulup` returns $\lceil xy/R\rceil$ for nonnegative integers. `units` and `lineUnits` round upwards when converting from grid or fine coordinates. In particular the distance $|q+1/2-\kappa|$ is formed as an absolute integer difference before division by the slope. The maximum over the two values of $q$ bounds the full band. With $V$, $v_t$ and $v_1$ denoting the upper bounds on tangential speed, unrestricted normal speed and normal speed at a vertical jump, the code uses

$$\begin{aligned}
 V&=|z_x|\sin\theta_1+|z_y|+1/2,\\
 v_t&=|z_x|+|z_y|\sin\theta_1+1/2,\\
 v_1&=\min\{v_t,\ w\cos\theta_0/t_0+|z_y|\sin\theta_1+t_1/4\}.
\end{aligned}$$

Here $w=\max |q+1/2-\kappa|$. If the first term of the second candidate already reaches $v_t$, the implementation keeps $v_t$ without dividing. The quantity $h=(t_1-t_0)^2/8$ is exact on this scale since $D^2\cdot8$ divides $R$. The code rounds $h/t_0$ upwards.

For a positive vertical jump the positional coefficient is bounded above by

$$\frac{\min\{(\Delta X)^2,\ 2\sin\theta_1\Delta X,\ 4m^2\}}{8t_0}.$$

The two distances determining $m$ use the endpoint bounds above and an extra four grid ticks. If either upper distance is nonpositive the line does not cross the moving edge except possibly at a boundary of zero length. All three candidates are upper bounds, so their minimum is one as well. The horizontal term is $t_1(\Delta Y)^2/8$. The coefficients used for changes in slope are as follows.

| Contribution | Coefficient before multiplication by the nonnegative jump size |
|---|---|
| Positive vertical | $v_1^2(h/t_0)+v_1 Vh$ |
| Negative vertical | $V^2 h t_1/4$ |
| Horizontal | $(v_t^2 t_1+v_t V)h$ |
| Variation term along an edge | $h t_1/4$ |

The variation term uses the larger of the two signs at each possible jump. Across all four edges the remaining term uses $1.4143>\sqrt{2}$, the sum of the two absolute center slopes, $h$ and the density range. All factors are nonnegative. Every conversion in these products is exact or rounded up.

## Final comparison and range

The three accumulated integers are in units of $1/(RD)=2^{-78}$. Write $A$ for their sum. If $A>RD/5$ the box is subdivided. Otherwise the deduction in checker ticks is

$$\left\lceil\frac{5^{18} A}{2^{60}}\right\rceil+1000
=\left\lceil\frac{10^{18} A}{2^{78}}\right\rceil+1000.$$

The final allowance of 1000 ticks is retained. The algorithm compares integer corner weights after this deduction with the required integer threshold. The computed floating shares only choose how to split a failing box. As in the original implementation, floating estimates can influence the order of subdivision, whether to reuse a valid lower bound, or whether to stop trying to certify a particular box at that resolution.

The board has side at most 40, at most 256 intervals per coordinate, and density at most 64. Center slopes have absolute value at most one. Fine coordinates are below $41GF<2^{54}$ in magnitude. The position and speed enclosures fit signed 64-bit integers at scale $R$. For example, distances with padding are below 43, speeds are at most 3 plus rounding, and $h/t_0\le1$ by the endpoint ratio. The positional vertical coefficient is at most $(\Delta X/4)(t_1/t_0)$ plus outward rounding, and the horizontal coefficient is at most $(\Delta Y)^2/8$ plus rounding. The largest unscaled squared distances in the minimum are below $4(43R)^2<2^{121}$. Each of the four edges crosses at most 256 horizontal and 256 vertical jumps. Even a bound of $2^{12}$ per coefficient before the factor 64 and the $RD$ scale leaves the sum below $2^{110}$. After the cutoff, $5^{18} A<2^{119}$. Intermediate products use signed 128-bit arithmetic. GCC trap builds additionally check signed overflow and shifts during replay.

This is a computer-assisted verification. The analytical estimates for the angle, chords, and interpolation in the original proof remain necessary.

