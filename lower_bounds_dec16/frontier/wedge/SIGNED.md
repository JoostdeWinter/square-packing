# Expansion and contraction of general periodic fields

This extends the [central strip lemma](README.md) to the periodic fields with constant central density described in [PERIODIC.md](../../large/PERIODIC.md). It works for both signs of a displacement and uses only nonnegative area densities. The formulas below apply to the unreduced extension, followed by a single reduction of the central square.

## Contracting by a positive width h

Use the hypotheses and notation of the strip lemma, including the conditions on A,B,g for width h ≤ 1/8. Set c = L/2. Replace the old interval [c−h,c+h] by [c−h,c], shortening the board by h. On this new strip put

$$
 f(x,y)+f(x+h,y)-m(y)+g(y).
$$

This dominates both densities appearing in the sum. To the left retain the old field f(x,y), and to the right use f(x+h,y). The new field covers each tile at least as well as the old one after translation by zero if X ≤ c−h/2, or by +h otherwise. As before, reflection reduces the argument to the first case.

Fix a horizontal slice [l,u]. If u ≤ c, all substituted densities dominate the old ones. If l ≤ c−h and u ≥ c, the new charge is

$$
 \int_l^{u+h} f(x,y)\,dx-hm(y)+hg(y).
$$

The final h of the integral contributes at least hm(y), so the gain is at least hg(y). The remaining slices have l>c−h and u>c. For l ≥ c the shift can lose at most hV(y), by cancellation of any common part. If c−h < l < c, the part up to c dominates the original charge, and the shifted part from c on can again lose at most hV(y). All the old horizontal positions involved in these possible changes lie between c−h and c+h/2+√2/2, within the slab of the lemma.

The strip midpoint is c−h/2, so the slice geometry in the strip lemma applies verbatim with width h. The neighboring full crossings pay the possible loss. The density on the new strip integrates to the integral on the old double strip plus h(g(y)−m(y)) for each y. No singular measures or boundary conventions are needed.

## Periodic fields and the two insertions

To avoid conflicting letters, write b for the width of the wall bands (the quantity `w.m` in the periodic field code) and u ≥ 1 for the constant density of the center. Let L = k+α be the original extended side. Its central interval has length L−2b ≥ 3. In particular |x−L/2| ≤ 1 is inside that interval. For transverse coordinate y at inward distance less than b from a wall take M and m to be the maximum and minimum of the corresponding row over one period. Elsewhere M=m=u. For 0 ≤ y < b compute the integrals of these extrema from the original knot widths.

For the variation V = M−m on the wall, the code takes an upper envelope on a mesh of width 1/1024, by keeping the largest variation among cells with positive overlap with each mesh interval. The adjacent-interval inequalities from the strip lemma use this larger nonnegative function. The support of the resulting g at one end is contained in [0,b+B]. Outside the ends take g to be zero. At both the old and new side length, the distance between the wall bands exceeds A+2B. Thus each test for an interval and its two neighbors involves at most one wall's variation. The two reflected copies of g suffice. For enlargement the new strip has density M+g. For shortening it has the double-copy density above.

In the second join the transverse span has changed to L+x, where x is the signed displacement. For old cells outside the first strip, the inward distance from the nearer wall is preserved under the corresponding translation. Along the first strip in the slab |y−L/2| ≤ 1, every old density used is u and g vanishes, since b+B < b+1/2 ≤ L/2−1. Both joins therefore have exactly the stated M,m bounds and the same g profile at each end. The central square after both joins has density at least u. This holds even where g is positive, since every relevant old coordinate there is in the constant central interval. Consequently one can subtract u−1 throughout its smaller concentric square of side L+x−2b−2p with p = 1.414214. This side is positive since 3−1/8 > 2p. A tile meeting the smaller square stays inside the larger central square and has density at least one everywhere after the reduction.

## Mass arithmetic

Let G be the integral of the extra profile g for one end. Put

$$
 E=
 \begin{cases}
 \int_0^b M(y)\,dy + G & x>0,\\
 \int_0^b m(y)\,dy - G & x<0.
 \end{cases}
$$

The first join changes the unreduced mass by x[(L−2b)u+2E]. The second changes it by x[(L+x−2b)u+2E]. Write M₀ for the mass of the original extension with the old central reduction, as returned by `w.mass(k)`. Adjusting the reduction to the new side gives the final mass

$$
 M_0+x\big(2(L-2b)+4E+4p(u-1)+x\big).
$$

The checker `signed.joined_mass(w,k,d,c)` uses x = d/S and cap c/1024 ≥ |x|, with S the original integer coordinate scale. It derives the end profiles and checks all arithmetic exactly. A strict comparison with the source count gives a strict exclusion by additivity and compactness as in the main proof. The optional search procedure is not a premise of any certificate.
