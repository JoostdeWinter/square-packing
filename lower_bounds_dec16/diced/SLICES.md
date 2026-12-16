# Charging a tile by its vertical chords

This proof treats a board of side \(L=k+u\), with integer \(k\ge3\) and \(0<u\le1/4\). It uses the elementary observation that chords on the same line have an integer limit on how many can be at least one unit long. The result is a family of strict lower bounds for counts just above a perfect square. The two profiles below may be chosen independently, including positions where only one of them is positive.

Run `python3 -B slices.py` here to check the selected certificates using Python 3.10+ and a C++17 compiler with signed 128-bit integers. The optional `--sanitize` flag adds the undefined-behavior sanitizer. The `--audit` flag checks only the file hashes and exact mass comparisons. No numerical optimization is needed for either test. The certificates were found by linear programming with successively added pose constraints. The only data used by the proof are the integer files in `validated/`.

## A constraint on a single vertical line

For \(0\le q\le\sqrt2\) write

\[
 R(q)=(q-u)_+-(q-1)_++(q-1-u)_+,\qquad t_+=\max(t,0).
\]

If \(q_i\) are lengths of the chords of the tiles cut by a vertical line, apart from the finitely many lines through vertices, then
\[
 \sum_i q_i\le L,\qquad \sum_i R(q_i)\le k(1-u).
\]

Indeed write \(q_i=m_i+z_i\), with \(m_i=\lfloor q_i\rfloor\) and \(0\le z_i<1\). Then \(R(q_i)=m_i(1-u)+(z_i-u)_+\). Set \(r=k-\sum m_i\ge0\). If at most \(r\) fractions exceed \(u\), their total excess is at most \(r(1-u)\). If at least \(r+1\) exceed \(u\), their total excess is at most \(r+u-(r+1)u=r(1-u)\).

Choose nonnegative step functions \(f,g\) symmetric about the board midline. Charge each square with chord function \(q(x)\) the amount
\[
 \int_0^L\big[f(x)q(x)+g(x)R(q(x))\big]\,dx .
\]
Here zero is used where the line misses the tile. The total available to a packing is at most
\[
 L\int f + k(1-u)\int g.
\]
The certificate checks this number is strictly below \(nT\), and the rest of the proof shows that every tile receives at least \(T\). This excludes a packing of \(n\) tiles. The minimum feasible side is attained, by compactness of bounded centers and orientations and closedness of the containment and nonoverlap constraints. Thus \(s(n)>L\).

## Calculating the charge

Let \(a=\cos\theta,b=\sin\theta\), with \(0\le\theta\le\pi/4\). The signs and order of the edge directions do not affect the vertical chord length as a function of distance from the leftmost point of the tile. Let \(X\) be that leftmost coordinate. Reflection permits \(0\le X\le(L-a-b)/2\). The code checks through \(X=L/2\), still inside the profile domain since \(L\ge3\).

At zero angle the integrand on the unit interval is \(f+(1-u)g\). The routine `axis` rounds the latter weight down to the density grid and finds its least unit-interval integral. This is a linear interpolation between positions at which either endpoint is at a knot. The routine checks the entire range of possible interval starts.

For positive angles, at position \(X+x\) the chord has length \(h(x)/(ab)\), where
\[
 h(x)=\max(0,\min(x,a,b,a+b-x)).
\]
This follows either by slicing the rotated tile or by convolving the uniform projections of its two edge vectors. For a profile \(v\), let \(F_v\) be its integral from zero and \(H_v\) the integral of \(F_v\) from zero. When \(s ab\le\min(a,b)\) the integral of \(v(X+x)(h(x)-sab)_+\) is
\[
 B_s(v)=H_v(X+sab)+H_v(X+a+b-sab)-H_v(X+a)-H_v(X+b).
\]
Indeed the positive part is a trapezoid with changes in slope at the four displayed shifts. Beyond this cutoff use zero. It suffices to show
\[
 J=B_0(f)+B_u(g)-B_1(g)+B_{1+u}(g)-abT\ge0.
\]
Only the last positive part can change between the two branches for nonzero angles. The program can omit it on an entire interval, which weakens the lower bound. It includes it only when the upper bounds on both \(a\) and \(b\) throughout that interval give \((1+u)\max(a,b)\le1\). Cosine decreases and sine increases. The last sample is slightly beyond \(\pi/4\), where the formula is still symmetric.

## Covering every tilt

Use half-angle tangent \(t=\tan(\theta/2)\), sampled at \(j^2/D\), starting at zero. Two extra rational samples near \(\sqrt{u/(2+u)}\) improve the estimate where the last positive part becomes active. This refinement only shortens the intervals. The iteration finishes when \((1+t)^2\ge2\). Because \(D\ge1000\), the final \(t\) is less than 0.46, so \(b<0.76\). In particular the last positive part, once included, stays included. One upward tick of coordinate rounding cannot change that conclusion. When a new term is first included, the lower estimate at the left endpoint can only increase.

For fixed \(X\), each active formula has Lipschitz first derivative in the angle. Put \(M=\max f\), \(P=\max g\). An upper bound for the second derivative of \(J\), almost everywhere on each interval, is
\[
 C=M+17P+2T .
\]

For details, write \(c=sab\), \(d=a+b-c\). In the second derivative of \(B_s(v)\), the part involving values of the profile is
\[
 (c')^2 v(X+c)+(d')^2 v(X+d)-b^2v(X+a)-a^2v(X+b).
\]
Here \(|c'|\le s\le1.25\) and \(|d'|=|(a-b)(1-s(a+b))|\le1\). Writing \(F(y)=F_v(X+y)\), the remaining part is
\[
 -a(F(d)-F(a))-b(F(d)-F(b))+4sab(F(d)-F(c)).
\]
The first two terms together are between \(-2\max v\) and zero. The last is between zero and \(2s\sqrt2\max v\). Consequently \(-3\max v\le B_s''\le7\max v\), with the sharper upper bound \(\max v\) at \(s=0\). Counting two positive and one negative term for \(g\) gives 17. Finally \((-abT)''=4abT\le2T\).

An interval of tangent width \(\eta\) has angular length \(\Delta\le2\eta\). At distance \(z\) from the left endpoint the lower estimate is its endpoint chord minus at most \(Cz(\Delta-z)/2\). Thus nonnegativity at the left endpoint and \(2J\ge4C\eta^2\) at the right suffice. The initial value is zero. The program rounds the penalty upward.

The shortcut in `test` instead proves coverage at every tilt up through the sample. On the central interval \([X+b,X+a]\) the chord length is at least one, so even the truncated formula gives at least the axis weight. The omitted portion of \([X,X+1]\) costs at most \((1-a+b)(M+P)\). If the least axis integral covers this loss plus \(T\), the conclusion holds. This shortcut can only succeed for \(a\ge b\), since otherwise the loss exceeds the entire possible axis charge.

## Rounding and the continuous position variable

At a sample compute both legs by the rational half-angle formulas. Round them down to the coordinate lattice to obtain a smaller trapezoid \(h\) pointwise. With exact \(ab\) held fixed, the whole expression in the trapezoid height is nondecreasing. This holds also when omitting the last term. With that smaller trapezoid fixed, round the cut heights \(sab\) upward in positive terms and downward in the negative term. These steps can only reduce the integral. The threshold term instead uses upper estimates for both legs. Every comparison uses integer arithmetic.

For that sample merge the ordered breakpoints of each shifted primitive. On one piece the difference between twice the estimated charge and its required value is \(y+2dr+cr^2\), in lattice units at distance \(r\) from the left edge. The code checks the endpoints. For an interior minimum, \(d<0<d+c\cdot\mathrm{width}\), it also checks \(y+d\lceil-d/c\rceil\ge0\), sufficient since \(d<0\). Exact endpoint and derivative updates give the next polynomial. The search covers a continuous range of positions.

## Input and arithmetic bounds

The four lines are the header \(n,L,T,D,N\), the \(N+1\) increasing knots, the values of \(f\) and the values of \(g\). Positions use denominator \(S=10^{12}\) and densities and threshold use \(V=10^8\). The input checks include \(N\le10000\), \(D\le10^{12}\), both densities at most \(25V\), interval widths at most \(S\), and \(L\le32\) in real units. Assertions must stay enabled.

All position, angle-grid, density and curvature coefficients fit in signed 64 bits. Products for the rational tilt, cut heights and extra angular samples are bounded by \(4\cdot10^{36}\). The board mass comparisons are bounded by \(2048VS^2\). At initialization primitive lengths are less than \(2S\), and throughout the walk their arguments are less than \(18S\). Even bounding each term separately by \(25V(18S)^2\) for the doubled primitive, the absolute sum of coefficients is at most 16. The sum is below \(1.3\cdot10^{37}\), with ample room for the derivative updates, the threshold and the rounding term. The penalty divides before multiplying by the squared grid step. Its remainder product is bounded by \(4\cdot10^{36}\) because consecutive squared indices differ by at most \(2\sqrt D\). These totals fit in signed 128 bits. The printed timing and any diagnostic angle use floating point only after the pass or failure decision.

The approach combines the covering-density method used by de Winter and predecessors with a dual feasible function for one-dimensional bin packing. Calculations and code prepared with OpenAI ChatGPT and Codex. The specific estimates here are computer-assisted.
