# A certificate for six missing squares

Let \(s(n)\) be the least side of a square containing \(n\) independently rotatable closed unit squares with disjoint interiors. We use a nonnegative measure with both singular and absolutely continuous parts. The conclusion at an integer side is **equality**, so every exclusion below the integer is understood as a non-strict lower bound on \(s(n)\).

## Why a covering measure works

Suppose a finite nonnegative measure on \([0,k]^2\) gives every contained closed unit square mass at least \(T>0\), and its total mass is strictly less than \((k^2-6)T\). If a packing of \(k^2-6\) tiles existed at side \(L<k\), scale each center by \(k/L\) and leave its tile orientation and size unchanged. Each tile stays in the enlarged board. The closed tiles now have no common points, even at their boundaries. Indeed, each pair had a separating line, by convex separation for the open interiors. Along a corresponding unit normal the distance between the projected centers was at least the sum of the half-widths, a strictly positive quantity. This projection distance increased strictly. Thus even a point mass or a mass along an entire edge can be counted at most once. Summing contradicts the total mass bound. The integer grid gives the matching upper bound.

This is the measure-cover principle used by Vachharajani in [issue 1261](https://github.com/jlevy/squares/issues/1261). His published side-14 measure is the source of the line data below. The checker here implements a different angle interpolation argument.

## Geometry on finite boards

Only positions in the lower-left quarter of a board are needed. Reflecting in midlines preserves the measures. Angles are reduced modulo a quarter turn, and transposition reverses the sign of the angle while preserving the lower-left quarter. Hence take \(t=\tan\theta\in[0,1]\), \(s=\sqrt{1+t^2}\). A tile with center \((x,y)\) has displacement coordinates \((u,v)\) satisfying

\[
 |u+tv|\le s/2,\qquad |v-tu|\le s/2 .
\]

Its axial half-span \(R=(1+t)/(2s)\) increases on this interval. Necessarily both center coordinates are at least \(R\). Where the quarter-board side is \(b\), the verification domains use \([1/2,b]^2\), or strips of this domain for local checks.

At zero tilt the exact check uses cells \([i/10,(i+1)/10]\times[j/10,(j+1)/10]\). Count horizontal lines with tenth indices \(j-4,\ldots,j+5\) and vertical ones with indices \(i-4,\ldots,i+5\). These cross every closed tile at these centers. At an endpoint this can omit a boundary line, which is safe. Each segment's contribution is affine in the tangential center coordinate on the cell. The patch contribution is a product of two affine lengths since its bounds and the half-side are multiples of a tenth. A bilinear sum has minimum at some vertex. Testing all four vertices handles every axis-parallel position, even on the cell boundaries.

## Three interpolation coordinates for tilted tiles

A box has a closed tilt interval \([a,b]\), restricted to positive \(t\), and two intervals of centers. Each endpoint of a center interval is an affine function \(x_0+\alpha t\) or \(y_0+\beta t\). The three interpolation coordinates are the linear parameter of \(t\) on \([a,b]\) and the two linear parameters between the respective center endpoints at that tilt. They give eight nonnegative product weights summing to one. A component of the mass is credited by eight numbers if their weighted sum underestimates that component throughout the box. Such components can be added, or any of them dropped in full since their true masses are nonnegative. Taking the smallest of the eight totals gives a lower bound. In particular it is sound to use any subset of the signed terms chosen by the greedy routine, with the same subset at all eight corners.

For tilt up to \(1/16\), each interval \([q,q+0.1]\) is divided at \(q+t/2\) and \(q+0.1-t/2\). These are ordered. They keep the steep cuts near a line aligned with the tilt. At a wall, an endpoint with base \(1/2\) can have its slope raised to a lower bound on

\[
 (R-1/2)/t=\frac{1-t/(1+s)}{2s}.
\]

The function decreases, so the checker uses the value at the upper tilt endpoint with downward rounding. Explicitly, the function \((1+S-u)/(2S(1+S))\) decreases in \(u\) and in \(S\ge1\) for \(0\le u\le1\). Replacing both \(t,s\) by upper estimates is safe. For larger tilts the boxes have static center intervals and can be clipped using the lower half-span at \(a\). Empty intervals are discarded. A split in a center coordinate gives both children the same new affine endpoint. They cover the parent, including the cut. Endpoint ordering is tested at both tilt endpoints, which suffices by affinity. A tilt split similarly covers both closed halves. If a box cannot be certified or subdivided within fixed limits, the program fails.

## Chords on lines

At horizontal height \(h\) put \(d=h-y\). The right endpoint relative to the center of the untruncated chord is the smaller of

\[
 U_1=s/2-dt,\qquad U_2=(s/2+d)/t.
\]

The left endpoint is the negative of that formula with \(d\) replaced by \(-d\). The same quantities in reverse order of signs give the vertical chord after exchanging coordinates. These signed endpoints are useful even when reversed. For the segment \([l,r]\) on this line the true overlap is at least the signed width

\[
 \min(r,x+U(d))-\max(l,x-U(-d)).
\]

At fixed tilt the signed width is concave in the center and the line height, being a minimum of affine forms. It suffices to obtain tilt interpolation bounds at the four pairs of center endpoints. For each affine endpoint \(y=y_0+\beta t\),

\[
 U_1=s/2+(y_0-h)t+\beta t^2,\qquad
 U_2=-\beta+\frac{1/2+h-y_0}{t}+\frac{t}{2(1+s)} .
\]

For a twice differentiable function with second derivative at most \(K\ge0\), subtracting \(K(b-a)^2/8\) from the secant gives a lower bound on the interval. This follows by applying concavity to the function minus \(Kt^2/2\). For \(U_1\), \(s''=s^{-3}\le1\), so the penalty is \(\max(0,1/4+\beta)(b-a)^2/4\).

In \(U_2\), the final term is concave since its derivative is \(1/(2s(1+s))\), decreasing. For a nonnegative reciprocal coefficient, replace \(1/t\) by its tangent at \((a+b)/2\) if \(a>0\), and at \(b\) otherwise. These tangents lie below the convex reciprocal. A negative coefficient gives a concave term, so use its secant when \(a>0\). If \(a=0\) and a negative coefficient arises, omit that line entirely for this box. The patch strips below are restricted to avoid this case. All estimates at \(t=0\) in this argument are endpoints of affine lower functions for positive \(t\).

The minimum of two affine interpolants is at least the interpolation of the respective endpoint minima. This gives the two lower bounds for the right and negated left endpoints simultaneously, including the clipping to a segment. Interpolation in the two center parameters now supplies the required eight numbers. Multiplication by the nonnegative linear density gives the mass term. Each grid line is factored into superposed constant segments by recursively subtracting the minimum entry of a contiguous row, then processing either side of an index attaining that minimum. This preserves the prescribed weight at every elementary interval, apart from endpoints of length zero.

## The area term

The uniform central patch is \([P,Q]^2\) with \(P=5.8\) and \(Q=k-5.8\). A tile known to lie inside gives its full unit area. If a box avoids the two upper patch edges and meets at most one lower edge, the calculation uses a one-wall formula. For example, when only the lower edge in the first coordinate matters, write the point of the rotated tile as \(x+(u-tv)/s\) in the first coordinate for \((u,v)\in[-1/2,1/2]^2\). After reversing the sign of the integration variable \(v\), the mass equals

\[
 \int_{-1/2}^{1/2}\operatorname{clamp}\big(1/2+(x-P)s+vt,0,1\big)\,dv .
\]

For an affine center endpoint \(x=x_0+\alpha t\) the second derivative of the unclipped expression is at most \(K=\max(0,\sup x-P)+2|\alpha|\), since \(0\le s'\le1\) and \(0\le s''\le1\). Use the secant lower bound with penalty \(K(b-a)^2/8\). Clip above at one. The resulting signed expression admits the lower interpolation rule because the minimum preserves it. Integrate with signed trapezoids over a subdivision of the displayed interval. Each trapezoid can be credited or omitted. Swapping the two coordinates gives the same formula for the other lower edge.

For two or more active patch edges, choose horizontal heights in \([P,Q]\), sort and deduplicate them, and integrate the clipped signed widths from the chord computation. Width is concave in height at fixed pose, so the trapezoid with those two signed endpoints is a lower bound for each strip. Each signed trapezoid also inherits the eight-number bound. The selected strips are disjoint up to area-zero boundaries. Where the tilt interval starts at zero, use only heights in the common intervals \([y_0-1/2,y_0+1/2]\) of the two rails so the reciprocal coefficients are nonnegative. It is safe to omit the uncovered part of the patch. The choices of candidate heights affect cost only.

## Arithmetic and implementation

The integer scales are \(G=10^9\) for positions, slopes and mass, and \(D=2^{24}\) for \(t\). All credited comparisons are in units of \(1/G^2\). The estimated square root in the code is only an initial guess. Both inequalities for the integer root are enforced by correction loops. Taking the square root after flooring the radicand preserves the floor of its square root. Thus the array named `s` rounds down and adding one rounds up. The arrays `r` and `R` bound the half-span from below and above. The arrays `f` and `w` bound the supporting tangent of \(1/t\) and the concave half-angle term \(t/(2(1+s))\) from below at each endpoint. Negative reciprocal coefficients use a signed floor division directly. Position and slope evaluations round outward when enclosing and inward when crediting. For even a negative signed trapezoid the credited half-product rounds down. Signed floor and ceiling operations use explicit division. The right shifts used for floor and ceiling in the root and curvature bounds have nonnegative operands.

The following conservative bounds apply to the pinned inputs and the ranges enforced by the driver.

* \(0\le tD\le2^{24}\), \(Gs<1.415\cdot10^9\), \(G^2(1+t^2)\le2\cdot10^{18}\). The largest denominator in the small-tilt wall bound is below \(2(1.415\cdot10^9)(2.415\cdot10^9)<2^{63}\). The tangent denominator is at most \(4D^2\). Products such as \(G^2D^2\) use signed 128-bit arithmetic.
* Every rail base has absolute value at most \(8G\), its slope at most \(G/2\), and selected heights within \([0,15G]\). Multiplying these or their differences by \(D\) stays below \(2^{60}\). Every reciprocal evaluated at positive tilt is at most \(D\), and its supporting tangent endpoints have absolute value at most \(4D\). The product of a scaled coefficient and a scaled tangent is formed in 128 bits. The left/right endpoints before clipping fit in 64 bits. In particular a singular negative contribution is bounded in magnitude by \(24GD\), while a large positive reciprocal is capped by the first cut.
* Lengths of retained elementary segments are at most \(15G\) in position units. The scaled linear density is at most \(10G\) by the input check. A signed term has magnitude below \(10^{29}\). There are at most \(2\cdot151\cdot150\) line segments and fewer than 48 patch strips. All sums and products used for the proof fit within \(2^{127}-1\). Before division back to the mass scale, the selected total minimum is checked to be in \([0,1000G^2)\). Python computes total charges and margins with arbitrary precision integers.
* The check of `add` reconstructs every elementary density after factoring. A failed assertion, a malformed input, a failed compilation or an unresolved root means the run did not prove the claim. The case arithmetic and the positive-tilt replay must both pass.
