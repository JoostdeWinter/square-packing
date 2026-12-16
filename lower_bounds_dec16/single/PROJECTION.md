# A one-coordinate certificate

Let \(L\) be the board side. Put density \(w(x)\) on the board, independent of \(y\), with \(w\ge 0\) symmetric about \(L/2\). Every tile must have charge at least \(T>0\). The total charge available is \(L\int_0^L w\). The profiles were found by solving linear programs with adaptively added constraints on projected squares. The proof uses only the integer data files and the checker. A complete standalone replay uses

```sh
python3 project.py
```

The checker needs C++17 with signed 128-bit integers. Add `--sanitize` for the undefined-behavior sanitizer. Code and calculations for this method were prepared by OpenAI ChatGPT and Codex. The idea of using a covering density follows earlier square-packing lower bounds, particularly [de Winter #1246](https://github.com/jlevy/squares/issues/1246). The projection test below is self-contained.

## Excluding a packing

Every tile boundary has zero area. Summing the tile charges rules out a packing on the board when the total charge is strictly less than \(nT\). We also permit **equal** total charge if the side is nonintegral. In that case equality of the charges would force the union of the tiles to cover a nonempty open vertical strip of positive constant density. Indeed any missing point there has a relatively open neighborhood disjoint from the finite union of closed tiles, costing positive mass.

Choose a vertical line in the strip missing every tile vertex and the finitely many intersections of nonhorizontal tile edges with horizontal lines of integer height. Edges parallel to the chosen line are avoided as well. A tile covering the line just above zero must have a horizontal bottom edge there and thus must be axis-parallel. It fills the line up to height 1. Inductively at each integer height below the top, the next tile starts there. Its bottom edge must again be horizontal. For this argument, the open line segments of successive tiles have disjoint interiors, since the line crosses each tile in its interior apart from endpoints. The total height would be an integer. This contradiction proves the strict exclusion even at equality. Attainment of the minimum follows from compactness of the centers and angles with closed containment and disjoint-interior constraints. Thus the conclusion in both branches is \(s(n)>L\).

## Reducing to a projection

Reflecting or permuting the two local axes of a unit square does not change it. Write \(a=\cos\theta, b=\sin\theta\), with \(0\le\theta\le\pi/4\), and let \(X\) be its smallest horizontal coordinate. For a uniform point in the tile, the horizontal coordinate is distributed as \(X+aU+bV\) for independent uniform variables on \([0,1]\). Reflect the tile about the midline if necessary. The required common range is \(0\le X\le(L-a-b)/2\le(L-1)/2\). For regular samples the code checks the larger range \(0\le X\le L/2\), which lies inside the domain for all tested angles since \(L\ge3\). For positive angles the desired test is

\[
 J(X,\theta)=\int_0^b\int_0^a w(X+s+r)\,dr\,ds - abT \ge 0 .
\]

For zero angle the interval integral \(W(X)=\int_X^{X+1}w\) is piecewise linear. The routine `axis` walks all breakpoints of either endpoint and checks \(W\ge T\).

## Interpolation between angles

Let \(F\) be the integral of \(w\) from zero, and \(H\) the integral of \(F\) from zero. The first term in \(J\) equals

\[
 H(X+a+b)-H(X+a)-H(X+b)+H(X).
\]

For fixed \(X\), this has Lipschitz first derivative in the angle. At almost every angle its second derivative is
\[
 (a-b)^2 w(X+a+b)-b^2w(X+a)-a^2w(X+b)
 -a[F(X+a+b)-F(X+a)]-b[F(X+a+b)-F(X+b)] .
\]
The last four terms are nonpositive. Including the subtracted \(abT\), the second derivative of \(J\) is at most \(C=\max w+2T\), since \(4ab\le2\). This remains valid through the final sample slightly beyond \(\pi/4\), where both \(a,b\) are positive. Consequently \(2J\) lies at most \(C v(\Delta-v)\) below its endpoint chord at distance \(v\) from the left endpoint of an interval of angular length \(\Delta\). It suffices to have \(2J\ge0\) at the left endpoint and \(2J\ge C\Delta^2\) at the right. The first interval starts with \(J(X,0)=0\), or with the small-tilt lemma below.

Sample at \(q_j=\tan(\theta_j/2)=j^2/D\). Then \(\Delta\le2(2j-1)/D\) by the derivative of arctangent. The inequality \((D+j^2)^2\ge 2D^2\) detects reaching or passing the final angle.

## Exact position test

A file begins with the count, scaled length, scaled threshold, angle denominator and number of intervals. The next two lines give the ordered breakpoints and the density values between them. The weight scale is \(10^8\). For positive counts the coordinate scale \(S\) is \(10^{13}\). A negative count is a file-format flag for the equality branch. There the absolute value is the count, and two additional header entries give the scale \(S\) and the small-tilt parameter \(R\). Endpoints between cells have no effect on any integral.

At a sample, compute \(a=(1-q^2)/(1+q^2)\), \(b=2q/(1+q^2)\) and round both down to the coordinate lattice. This discards only nonnegative charge. In the threshold product, use both rounded values plus one lattice tick each. The curvature penalty uses upward integer rounding. The difference between twice the retained integral and this constant requirement is piecewise quadratic in \(X\). Its breakpoints occur when one of the four arguments of \(H\) crosses a knot. The code merges those four ordered lists. On one piece the difference has the form \(y+2gu+cu^2\), with \(u\) measured from its left edge. Test both endpoints. For an interior minimum, \(g<0<g+c\,\mathrm{width}\), also require \(y+g\lceil -g/c\rceil\ge0\), which suffices since \(g<0\). The exact endpoint and half-derivative are updated by the quadratic formula. On the required range, \(X+b+1\le (L-1)/2+2\le L\), so full unit intervals are available. The optional shortcut in `test` uses that shortening an interval by \(1-a\) loses at most \((1-a)\max w\) before averaging. It is an alternative proof over **the entire angular interval up to this sample** since cosine decreases. It requires the bound to cover the rounded-up value of \(aT\) at the sample. Equivalently, the needed unit-interval charge is at most \(T+(1-a)(\max w-T)\), increasing as \(a\) decreases, with \(\max w\ge T\) from the axis test.

## Small tilts in the equal-mass branch

Use unscaled real lengths and normalize \(T=1\). Here \(L=k+u\), \(u=m/k\), and \(n=k^2+m\). Each interval \([i,i+u]\) has density zero. The remainder of each unit period has seven constant pieces, starting and ending with pieces of width 0.03. Each full period integrates to one. The gap length exceeds 0.03. With \(M=\max w\), the code checks the following facts.

* \(W=1\) on gaps in the range of unit-interval starts. At the six interior knots in each intervening support interval, \(W-1\ge4M/R^2\). These values follow by accumulating differences of the two consecutive profiles. The same holds from the first to the last of those six knots by linear interpolation. Outside the gaps and at least 0.015 from their ends the lower bound is \(2M/R^2\), using the two outer half-pieces as well.
* At the right edge of a gap, let \(p,q\) be the densities immediately to its right and one unit farther right, respectively. Then \(s=q-p>0\) and \(R\ge q+q^2/(2s)\). Therefore \(W-1\) increases with distance into the support with slope \(s\). By reflection the opposite edge has the corresponding property, and the density at the right endpoint of that unit interval on the support side is at most \(q\). Only internal transitions are needed. At zero, use \(R\ge M\).

For \(t=\tan(\theta/2)\le1/R\), put \(e=1-a=tb\). Then \(b\le 2/R\), \(e\le 2/R^2\), \(R\ge200\). Consider the interval \([X,X+b]\) of starts for the inner integral. If all starts have distance at least 0.015 from gap edges, each shortened interval has charge at least \(a\). In a gap no charge is lost. Elsewhere the loss \(Me\) is paid by the slack in \(W\).

Otherwise the entire interval of starts lies within \(0.015+b\le0.025\) of a single edge. The shortening of at most 0.00005 keeps the relevant density within the adjacent constant pieces and gap. Let \(\ell\) be the length of starts on the support side. Their integrated excess in \(W\) is at least \(s\ell^2/2\). Shortening at the right end loses at most \(qe(\ell+e)\), since at most length \(e\) of the starts inside the gap can lose charge. Thus
\[
 J \ge be+s\ell^2/2-qe(\ell+e)
 \ge be-e^2(q+q^2/(2s)) \ge0 .
\]
At the outer edge zero, the entire set of starts is in the first gap and the loss is at most \(Me^2\), also sufficient. This establishes all angles through the last mesh point with \(j^2 R\le D\). The remaining intervals use the chord test.

## Arithmetic

All decisions use integers. In the scaled units \(S\le10^{13}\), \(T\le2\cdot10^8\), \(M\le128\cdot10^8\). A position step is at most \(S\), and all primitive differences at initialization involve lengths below \(2S\). Products and sums for the quadratic steps fit in signed 128 bits. The largest possible mass comparison after the explicit mass cap is at most \(2048\cdot10^8 S^2\). The angle penalty divides before multiplying by the last squared difference and handles the remainder separately. The signed 64-bit position, density and loop variables use the checked input ranges. Floating point is used only to report time or a failed sample. A failure is never accepted as a certificate.
