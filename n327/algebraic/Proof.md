# An algebraic upper bound for 327 squares

Let $f$ be the unique positive zero of

$$
Q(x)=41x^7+523x^6+2024x^5+2302x^4+468x^3+1220x^2+965x-1481.
$$

**Claim.** A square of side $18+f$ contains 327 closed unit squares with disjoint interiors. In particular,

$$
s(327)\le 18+f < 18.580898765874067852130955298112618899922910697755223246185830.
$$

This is an upper bound. The polynomial describes a construction. It imposes no restriction on different packings.

## Reproduce the proof

From the directory containing this note, run `python -I -S -B check327.py`. Python 3.9 or newer, the standard library, and `packing327.json` suffice. Run `python -I -S -B vertices327.py` for independent verification using vertices, or `python -B tests.py` for both checks and eight rejection tests per verifier.

The exact certificate is separate from the slightly expanded rational coordinates in [certificates](../certificates/). The latter support standard project replay. Their side exceeds the algebraic side by about $1.49\times10^{-53}$. Both sides round to the same 50 decimal places.

## The number system

Put

$$
P(z)=z^7-9z^6+3z^5-z^4-z^3+z^2-3z+1.
$$

The file supplies positive integers $a$ and $D$ as `root_lo` and `scale`. Direct integer evaluation shows $0<a<a+1<D$ and that $P$ changes sign between $a/D$ and $(a+1)/D$. Fix any root in this interval. Existence follows by continuity. All the checks below work for every such root.

A list $[d,b_0,\ldots,b_k]$ represents $(b_0+b_1z+\cdots+b_kz^k)/d$, with $d>0$ and $k\le 6$. A list containing only $d$ represents zero. Products reduce modulo the monic $P$, which preserves their values at $z$.

For the numerator $B$ of any reduced expression, set $M=\sum_{i=1}^k i|b_i|$. Since $0<z<1$, the mean value theorem gives

$$
|D^6 B(z)-D^6 B(a/D)|\le M D^5.
$$

The checker uses these two integer endpoints for sign decisions. Zero coefficients give exact zero. Any sign still unresolved causes rejection. No floating-point evaluation is used.

The side $H$ is supplied as a polynomial of degree at most six. Exact reduction shows $Q(H-18)=0$, and the sign test gives $H-18>0$. As $Q(0)<0$ and $Q$ is strictly increasing to infinity for positive arguments, $H=18+f$. The checker also brackets the root of $Q$ between consecutive multiples of $10^{-60}$.

## Geometry

Each row gives a center $(x,y)$ and a half-angle tangent $t$. A literal `"z"` denotes the root defined above. Other tangents are rational. Put

$$
(c,s)=\left(\frac{1-t^2}{1+t^2},\frac{2t}{1+t^2}\right).
$$

The checker confirms the formulas for the algebraic orientation after reduction and verifies $c^2+s^2=1$ for every row. The vectors $(c,s)$ and $(-s,c)$ are therefore orthonormal. Their half-length combinations give the four corners about each center. Half the extent along either coordinate axis is $r=(|c|+|s|)/2$. Checking $r\le x,y\le H-r$ proves containment.

For each pair the verifier first encloses its axis-parallel boxes by rounding the endpoints outward to integer thousandths, using the same rigorous bounds. This separates 52,770 pairs. For each of the 531 remaining pairs let $v$ be the difference of the centers and let $(c,s)$ and $(p,q)$ be their first edge vectors. For at least one of the four edge directions $w$, the verifier checks

$$
2|v\cdot w|\ge 1+|cp+sq|+|sp-cq|.
$$

The right side is twice the sum of the half-widths projected on $w$. The interiors of the projected intervals are disjoint, which proves the two square interiors are disjoint. Equality permits touching. This covers all $327\cdot326/2=53{,}301$ pairs.

## Independent vertex check

The second verifier forms the 1,308 vertices directly, with no polynomial reduction during construction. It encloses powers of the positive root by raising the two endpoints of its rational interval to each power. When this does not determine the sign, it requires exact zero by polynomial division. It checks every vertex against all four walls. A center offset of at least $3/2$ in either coordinate separates 52,160 pairs because each square has circumradius $\sqrt{2}/2 < 3/4$. For each of the other 1,141 pairs it finds an edge of one square such that all four vertices of the other square lie on the edge or on its exterior side, using the sign of a cross product.

## How the coordinates were found

The contact calculation in [Geometry-327.md](Geometry-327.md) suggested the two polynomials. Starting from the rational witness, 23 angles were set to the algebraic orientation and 220 squares were set exactly upright. The remaining 84 tangents were kept rational. With orientations fixed, each chosen contact is a linear equation in the center coordinates. A system of 563 near contacts reduced to 353 independent equations. Solving it over the algebraic numbers moved the centers by less than $2\times10^{-48}$ per coordinate. These search details are unnecessary for verification. The checker uses only the supplied exact coordinates and the stated polynomial identities.
