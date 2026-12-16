# Selecting the comparison branch by tilt

The [whole-interval estimate](README.md) lets either signed insertion compare a tile to one of two translates in the old board. The dividing line between these choices can depend on the tile's tilt. This can lower the needed extra density on wall rows that behave differently in the two directions from the seam.

## Marker and comparison

For \(2561\le A\le3072\), write
\[
 A=2561+256e+32i+16w+s,\qquad
 0\le e,w\le1,\quad 0\le i<8,\quad 0\le s<16.
\]
The phase is knot \(s\). Select the cap numerator \(C\) at index \(i\) from 1, 2, 4, 8, 16, 32, 64, 128, counting from zero. Use \(w=1\) only if \(C\le16\). Define \(\lambda=(-1)^e(1+w)/4\) and \(\Delta=C/1024\).

Take the notation of the [signed strip estimate](../polish/NET.md). In a single insertion the positive strip width is \(\delta\le\Delta\), its left edge is \(a_0\), and the ordered absolute direction cosines are \(a\ge b\ge0\). Put \(t=(a-b)/2\), \(h=(a+b)/2\). For a tile at center \(X\), use the untranslated comparison if
\[
 X\le a_0+\delta/2+\lambda t .
\]
Otherwise compare to its translate by the signed width in the reverse direction. Reflecting the boards reduces that case to the untranslated one with parameter \(-\lambda\). Both coordinates and all parallel seams use the same rule. The actual densities are just those of the signed strip calculation with the newly computed profile.

## Validity of the full-crossing bounds

On the first branch take \(z=a_0-X\). The greatest endpoint displacement from the old seam that can affect the comparison is at most the larger of \(\delta\) and
\[
 h+|\lambda|t+\delta/2\le
 \sqrt{(1+\lambda^2)/2}+\Delta/2<4/5
\]
by Cauchy–Schwarz and the exact cap checks. This retains the entire slab argument and ensures the compared tile fits in the old board.

The proof of the [strip lemma](../wedge/README.md) used the center condition when showing \(q+h\ge0\) and bounding the decreasing term in the left endpoint. Both conclusions follow again from
\[
 t+z+b^2\delta\ge
 t\big[1-\lambda-(a+b)\delta\big]\ge0 ,
\]
since \(1/2-b^2=t(a+b)\) and \(|\lambda|+3\Delta/2<1\). In particular \(t+z+\delta\ge0\). For an axis-parallel tile the left endpoint is at most \(a_0+\Delta/2+|\lambda|/2-1/2<a_0\), so no such slice can lose charge. All full-crossing and loss formulas continue to hold for tilted tiles.

For \(r=b/a\), the potentially losing region requires \(q_0=t-z>0\). Its new upper bound is
\[
 q_0\le(1+\lambda)t+\Delta/2
 =\frac{(1+\lambda)(1-r)}{2\sqrt{1+r^2}}+\Delta/2 .
\]
The interval checker clips each offset bin at this bound, using the left end of the slope bin and an outward rational square-root estimate. It changes the sign of \(\lambda\) when traversing the period backwards. The height \(rq_0\) is at most
\[
 \tfrac12\big[(1+|\lambda|+\Delta)r-(1+|\lambda|)r^2\big]
 \le\frac{(1+|\lambda|+\Delta)^2}{8(1+|\lambda|)}
 \le\frac{25}{128} .
\]
Thus the height parameter is \(J=25\), still strictly less than \(P/5\) for \(P=128\). Window lengths, row bounds, mass integration, central reduction and strict comparison now follow exactly as for the earlier markers. The entry point remains `windows.joined_mass(w,k,d,A)`.
