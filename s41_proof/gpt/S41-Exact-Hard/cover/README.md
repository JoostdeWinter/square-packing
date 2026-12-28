# Exact covering radius for the 45 marks

**The covering radius of this mark set is exactly 0.4943.** For every unit square contained in the square board of side 6.9267, some mark has both coordinates relative to the centre, measured along the square's own axes, of absolute value at most 0.4943. The axis-aligned unit square centred at (0, −2.5587) attains this bound.

This proves the 0.4944 covering lemma used by the search. Since 0.4943 < 1/2, the selected mark is in the interior. Squares with disjoint interiors cannot select the same mark, even if a nearest mark is tied. Thus 41 squares select 41 different marks and leave four unused. Rotating the grid by a right angle gives the same conclusion for the second grid. This argument also applies to every smaller concentric board.

## Reproduction

Use Python 3 with its standard library. Run in this directory.

```bash
python3 -B check.py
python3 -B tests.py
```

The first command proves the sharp result. Its expected output is recorded in `results.txt`. It checks seven horizontal bands, then 116 angle intervals and 5,143 vertical strips. The second command checks the requested 0.4944 radius directly over a full quarter-turn using 397 intervals and 17,117 strips. It also checks explicit counterexamples for a reduced radius of 0.4850 and an enlarged board of side 7.05.

The inputs in `m41.txt` match the ordinary, hard and paired-search mark files byte for byte. The original `ordinary/cover.cpp` and Step 1 in `exact/gemini/check.cpp` of the handoff use a floating-point interval search over angle and two centre coordinates. This proof uses only integer arithmetic and exact fractions. It sweeps a two-dimensional region for a whole interval of angles at once.

## Set-up

Scale physical lengths by 20,000. The board half-side is \(B=69267\), the unit square half-side is \(H=10000\), and the proposed radius is \(R=9886\). The board is centred at the origin. Write \(c=\cos\theta\), \(s=\sin\theta\), and \(t=\tan(\theta/2)\). For a mark \((x_i,y_i)\) and centre \((x,y)\), the two displacements in the square's frame are

\[
 u_i=c(x-x_i)+s(y-y_i),\qquad
 v_i=c(y-y_i)-s(x-x_i).
\]

The desired inequality is \(\max(|u_i|,|v_i|)\le R\) for at least one mark. Orientations are periodic modulo a right angle. Reflection across the horizontal axis preserves the mark set, so the sharp proof can use \(0\le\theta\le\pi/4\), hence \(0\le t\le\sqrt2-1<1/2\). The centre must satisfy

\[
 |x|,|y|\le A(t)=B-H(c+s),\quad
 c=\frac{1-t^2}{1+t^2},\quad s=\frac{2t}{1+t^2}.
\]

## Near the coordinate axes

For \(0\le t\le 1/32\), we have \(s\le 1/16\), \(c\ge 511/512\), and

\[
 A(t)=A(0)-Hs(1-t).
\]

Divide the possible y coordinates into the seven closed bands defined by the following endpoints.

\[
 -59267,\ -42636,\ -25581,\ -8529,\ 8529,\ 25581,\ 42636,\ 59267.
\]

In one band, take the marks in that band, ordered by x coordinate. Let \(E\) be the largest distance of any of their y coordinates from either band endpoint. For any centre in the band, \(|y-y_i|\le E\). The function `near_axis` checks the following facts.

1. For successive marks, \(|\Delta x|+|\Delta y|/16\le 2R\). Hence the intervals of radius \(R\) around the mark projections \(cx_i+sy_i\) form a connected union.
2. With first and last x coordinates \(x_L,x_R\), we have \(A(0)+x_L\le R\) and \(A(0)-x_R\le R\). Also \(E\le(511/512)(31/32)H\). Thus the projected centre cannot lie more than \(R\) beyond the rightmost mark, since
   \[
   c(x-x_R)+s(y-y_R)
   \le c(A(0)-x_R)+s(E-cH(1-t))\le R.
   \]
   The negated displacement at the first mark has the same bound. The connected union therefore contains the centre projection. Some mark has \(|u_i|\le R\).
3. For that mark, \(cv_i=y-y_i-su_i\). The check \(512E+32R\le511R\) implies \(|v_i|\le R\).

This argument handles equality across the widest projected gap at angle zero.

## Remaining angles

Start with the adjoining parameter intervals \([1/q,2/q]\) for \(q=32,16,8,4\). The function `sweep` bisects an interval whenever the following sufficient test fails. Both children are checked. Hitting a depth limit fails the proof. No point of the parameter range can be omitted.

For a slab \([a/q,(a+1)/q]\), freeze the axes at the angle \(\phi\) whose half-angle parameter is \((2a+1)/(2q)\). Write \(\cos\phi=C/D,\ \sin\phi=S/D\), where

\[
 C=(2q)^2-(2a+1)^2,\quad S=4q(2a+1),\quad D=(2q)^2+(2a+1)^2.
\]

Use transformed coordinates \(U=Cx+Sy,\ V=Cy-Sx\) and the analogous coordinates of each mark. The derivative of \(2\arctan t\) decreases on this interval, so \(|\theta-\phi|\le q/(q^2+a^2)\). Under that rotation the infinity norm increases by a factor at most \(1+|\theta-\phi|\). Thus the entire closed rectangle of transformed radius

\[
 r=\left\lfloor RD\frac{q^2+a^2}{q^2+a^2+q}\right\rfloor
\]

around any transformed mark is safe for **every** angle in the slab.

Let \(A_*\) be the larger endpoint value of \(A\). This bounds all intermediate values because \(\cos\theta+\sin\theta\) is concave on a quarter-turn. Put

\[
 L=\lceil D^2 A_*\rceil,\qquad X=\lceil(C+S)A_*\rceil .
\]

Admissible transformed centres satisfy \(|CU-SV|, |SU+CV|\le L\) and \(|U|,|V|\le X\). Central symmetry allows the sweep to take \(0\le U\le X\). Split this range at every vertical boundary of the mark rectangles. Over a strip \(l\le U\le h\), every admissible \(V\) belongs to

\[
 \left[
 \max\left(-X,\frac{Cl-L}{S},\frac{-L-Sh}{C}\right),
 \min\left(X,\frac{Ch+L}{S},\frac{L-Sl}{C}\right)
 \right].
\]

Both denominators are positive. Round the lower endpoint down and the upper endpoint up. Among the rectangles spanning the entire strip, merge their vertical intervals in increasing order and verify they cover this enlarged interval. Closed intervals include every strip boundary. The checker uses arbitrary-precision integers throughout these tests.

## Sharpness

At angle zero and centre \((0,-51174)\) in scaled units, the square is inside the board. The minimum over all 45 marks of \(\max(|x_i|,|y_i+51174|)\) is exactly 9886. The marks \((\pm9886,-51174)\) attain it. This proves sharpness for this particular grid and choice of board. It gives no claim about the optimal packing side.
