# Second computation for 94 squares

This optional check uses the charge data and the dilation argument of [the 94-square proof](../ninetyfour/README.md). It adapts the line calculation from the second verifier for the larger integer endpoints. It also uses a different enclosure of directional selectors. Both programs use integer comparisons with directed rounding.

Run from this directory with assertions enabled on a C++17 compiler supporting signed 128-bit integers.

```sh
c++ -O3 -std=c++17 second.cpp -o check94
./check94 ../ninetyfour/lines.txt ../ninetyfour/selectors.txt ../ninetyfour/points.txt
```

An optional extra build adds `-D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all`.

## A common directional lower envelope

For \(0\le t\le1\), let \(s(t)=\sqrt{1+t^2}\). For either of the projection directions \((1,z),(-z,1)\), with \(-1\le z\le1\), the half-width satisfies
\[
 2\rho(z,t)=s(t)+(z-t)_+\frac{1+t}{s(t)}+(t-z)_+\frac{1-t}{s(t)}.
\]
Here \(v_+=\max(v,0)\). The function \((1+t)/s(t)\) increases while \((1-t)/s(t)\) decreases. For a slope interval \([a,b]\) a valid common lower bound on \(2\rho(z,t)\) is therefore
\[
 s(a)+(z-b)_+\frac{1+a}{s(a)}+(a-z)_+\frac{1-b}{s(b)}.
\]
Use half this expression, with each of its three nonnegative coefficients rounded down, for the entire interval of slopes. It is piecewise linear in \(z\), with breaks only at \(a,b\). Each selector interpolates linearly between its seven knots in each sector. For a fixed center the projection inequalities thus hold throughout if they hold at all seven knots and at \(a,b\). The program checks those nine directions in each sector over a rectangle enclosing the centers. At each direction it uses the largest projected center for the lower endpoint and the smallest projected center for the upper endpoint. Hence the inequalities hold for every center in the rectangle. All scalar comparisons are done by cross multiplication and directed rounding.

The transformed selectors are computed from a map keyed by direction, including both signs. The supplementary point check explicitly tests all four corners of the center cell against the disk of radius \(1/2\) around a point. Each charged selector reduces the target in the two children and is removed from their candidate list. Discarding any further candidates is safe since charges are nonnegative.

## Other checks

The line decomposition uses a stack of levels and validates every reconstructed coefficient. The subdivision starts with slope intervals split at \(0,1/20,1/10,1/5,2/5,7/10,1\), giving 12,150 roots before small-slope banding. Endpoint bounds use the [chord formulas](../eighteen/proof.md) with a supporting tangent for \(s(t)\) at the rounded midpoint. For the quadratic term \(\beta t^2\), they use the same midpoint tangent if \(\beta>0\) and the secant otherwise. These give valid lower functions by convexity or concavity. For the reciprocal term the supporting tangent can likewise use the rounded midpoint for \(a>0\). For \(a=0\) the tangent point is \(b\).

The position and charge scale is \(10^9\), the slope scale \(10^7\). All projected positions multiplied by the slope scale and all interpolated scalar numerators have magnitude below \(4\cdot10^{17}\), since each stored scalar has magnitude at most \(22\cdot10^9\). Their further products and all line sums use signed 128-bit integers. The bounds for the line calculation in the main proof apply with the smaller slope denominator. The square roots are corrected by integer comparisons. Only the initial square root estimate and the ancillary magnitude assertion in the signed division routine use floating point in the geometry check.

This second computation shares the input tables and the measure argument with the primary proof. It is provided as an additional check on their implementation. The code was prepared with OpenAI ChatGPT and Codex.
