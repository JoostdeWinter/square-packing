# Trimming the central density closer to the walls

The [periodic board](../large/PERIODIC.md) and [signed strip joins](../frontier/wedge/SIGNED.md) can support a larger central reduction, saving mass without repeating any pose tests. This calculation applies also to the [phase](../frontier/wedge/PHASE_PERIOD.md) and [repeated](../frontier/wedge/MULTI.md) variants. `padcut.py` uses the marker \(1000+A\), with \(A\) the original marker between 0 and 896. In particular 1000 uses an undisplaced periodic board. New calculations and code prepared with OpenAI ChatGPT and Codex.

## Assumptions and claim

Write \(L\) for the final side, \(m\) for the width of a wall band and \(p=1.414214>\sqrt2\). Start with the board **before** central reduction. We use these facts.

* Every unit tile receives at least one. The central square \([m,L-m]^2\) has density at least \(u\ge1\), and side \(L-2m>2p\).
* In a wall band away from the corner squares the density is at least \(v(r)\), where \(r\) is distance from the central square into the band. Take \(v\) to be the row minimum over one period of the old board at inward distance \(m-r\) from the wall.

For clarity, these statements remain true during the signed joins. In a wall band away from the corners, unmodified or translated values always belong to the same period and row. An expansion inserts the row maximum plus a nonnegative extra. A contraction inserts the sum of two values minus the row minimum plus a nonnegative extra, also at least the minimum. When the transverse coordinate is in the center the corresponding minimum is \(u\). Each comparison strip is central in its changing direction. The second direction therefore preserves the wall minima for the first, and the same reasoning applies to repeated joins.

For \(1\le H\le p\), subtract \(e=u-1\) from the density on the square \([m+H,L-m-H]^2\). The original construction uses \(H=p\). To use a smaller \(H\) check, for every \(s\in[0,p-H]\),
\[
 \int_0^s (s-r)(v(r)-1)\,dr + E_H(s)\ge0,
\]
where
\[
 E_H(s)=
 \begin{cases}
 e(H^2+2Hs-1)/2 & 4H^2>5,\\
 13e((H+s)^2-1)/80 & 4H^2\le5.
 \end{cases}
\]
Then every tile still receives at least one.

## Proof

A tile avoiding the reduced square loses no charge. A tile inside the central square still has pointwise density at least one. It remains to treat tiles meeting both the reduced square and one or more wall bands. Boundaries of rectangles have zero area and can be ignored. The tile cannot reach two opposite walls' bands because \(L-2m>2p\). It cannot meet a corner square in positive area since that would require diameter strictly greater than \(\sqrt2 H\ge\sqrt2\).

Write \(a\ge b\ge0\) for the absolute direction cosines of a tile edge, in decreasing order. The tile has span \(\rho=a+b\) on either axis, and \(ab=(\rho^2-1)/2\). If the tile penetrates one band to positive depth \(s\), then \(\rho\ge H+s\), hence \(b>0\) and \(0<s\le\rho-H\le b\). At distance \(z\le b\) from the extreme point in that direction, the chord parallel to the wall has length \(z/(ab)\). Indeed the two incident edges give component lengths \(za/b\) and \(zb/a\) along that chord. The signed excess over density one in the band is therefore at least
\[
 \frac1{ab}\int_0^s(s-r)(v(r)-1)\,dr .
\]

To pay for a possible deficit, let \(Q\) be the tile area in the central square **outside** the reduced square. This area contributes excess at least \(eQ\). The area in the chosen wall band is \(s^2/(2ab)\). The area in the reduced square is at most \((\rho-H-s)^2/(2ab)\), by the same chord calculation at the opposite extreme. If \(4H^2>5\), the tile cannot meet a second perpendicular band. After reflecting toward the appropriate corner, the sum of the two coordinates of any point measured from the two coordinate minima is at most \(\rho+a=2a+b\le\sqrt5\), whereas meeting both bands and reaching the reduced square would require more than \(2H\). Hence
\[
 abQ\ge ab-\frac{s^2+(\rho-H-s)^2}{2}\ge\frac{H^2+2Hs-1}{2},
\]
where the last inequality uses \(\rho\ge H+s\). This covers the deficit by the first test.

In the other case there may be a second penetration, of depth at most \(\rho-H\). Its area is at most \((\rho-H)^2/(2ab)\), so
\[
 Q\ge1-\frac{2(\rho-H)^2}{\rho^2-1}
 \ge1-\frac{2(p-1)}{p+1}>\frac{13}{20}.
\]
Allocate \(13e/40\) to each of the at most two bands. Since \(ab\ge((H+s)^2-1)/2\), the second test suffices for each band. Their interiors within the tile are disjoint by the corner exclusion. This completes the proof.

## Exact replay

The function `wall` lists the rows from the central square outward. At the left endpoint of each piece `adequate` maintains the first and second primitives \(F,G\) of \(v-1\) starting at zero. At distance \(t\) across a row with \(v-1=q\), the second primitive is \(G+tF+qt^2/2\). After adding \(E_H\), the checker tests each quadratic's two endpoints and any interior minimum, using exact rational arithmetic. It stops at the specified depth. The function `pad` chooses \(H\) on a mesh of one millionth and checks that final value directly. Optimality of this choice is unnecessary.

Let \(M_p\) denote the previous final mass using the original pad. The new mass is
\[
 M_p-e\big((L-2m-2H)^2-(L-2m-2p)^2\big).
\]
The verifier compares this exact mass with the source count. The optional search helper `improve` uses the fact that the additional saving is affine in the signed displacement, so the old quadratic-root calculation remains available. No search result is trusted in the verification step.
