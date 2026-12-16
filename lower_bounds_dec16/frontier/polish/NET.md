# Full-crossing gains for signed parallel strips

This refinement of [parallel strips](../wedge/MULTI.md) uses the right-endpoint and left-endpoint ranges in [the modified half-integer proof](README.md). It works with either sign of displacement on any of the [periodic boards](../../large/PERIODIC.md) having a constant center of density \(u\ge1\). It keeps the board's original corner proof and uses [the wall-minimum test](../../large_end/PADCUT.md) for the final reduction. The modified Karakuş corner and G70 are specific to the half-integer construction and are unnecessary here.

Call `net.joined_mass(w,k,d,A)` for markers \(2049\le A\le2304\). Decode \(A=2049+32i+s\), where \(s\) is the zero-based period knot and \(i\) selects the cap numerator from 1, 2, 4, 8, 16, 32, 64, 128 in order from zero. Let \(L=k+\alpha\) denote the extended side of witness \(w\), \(b\) the wall depth, \(S\) the coordinate denominator and \(x=d/S\) the total signed displacement. Take all \(N\) parallel seam locations congruent to the selected knot in \([b+1,L-b-1]\). Require \(0<|x|\le1/8\) and per-seam width \(\delta=|x|/N\) at most the selected cap numerator divided by 1024.

## Comparison at a seam

Use the decreasing order and the two coordinate directions of the parallel-strip proof. At a seam of old-board coordinate \(c\), follow [the signed construction](../wedge/SIGNED.md). Let \(a_0\) be the new strip's left edge, so \(a_0=c\) in expansion and \(a_0=c-\delta\) in contraction. For the comparison branch with tile center \(X\le a_0+\delta/2\), keep the old tile fixed. The other branch follows by reflection. Use the old density \(f\), and let \(m,M\) denote the old row minimum and maximum near the seam. The new strip density is \(M+g\) for expansion and \(f(z,y)+f(z+\delta,y)-m+g\) for contraction at position \((z,y)\). Both are nonnegative.

For a horizontal slice with left endpoint \(l\) and right endpoint \(v\), a full crossing means \(l\le a_0\) and \(v\ge a_0+\delta\). A loss is possible only if both inequalities \(l>a_0\) and \(v>a_0+\delta\) hold. Let \(F(t)=f(c+t,y)\) on the row in expansion, and \(F(t)=-f(c+t,y)\) in contraction. The negative sign is used solely to evaluate the bounds. The following two estimates apply to both directions.

1. On a full crossing the gain is exactly
\[
 \delta(\max F+g)-\int_0^\delta F(v-a_0-t)\,dt .
\]
Here the maximum is over the full row period, or over the constant central part when away from the walls. In expansion this is the original gain identity. In contraction the charge increases by \(\int_v^{v+\delta} f(z,y)\,dz-\delta m+\delta g\), which gives the displayed formula after reversing the integration direction.

2. On a potentially losing slice the loss is at most \(\delta\) times the greatest nonnegative rise of \(F\) between ordered points in
\[
 [\max(0,l-a_0-\delta),\ l-a_0],\qquad
 [v-a_0-\delta,\ v-a_0].
\]
For expansion this is the [one-sided variation estimate](../wedge/PHASE.md). In contraction with \(l\ge c\) the loss is the integral on \([l,l+\delta]\) minus that on \([v,v+\delta]\). Pair by equal offsets from the starts. For \(a_0<l<c\) it is
\[
 \int_c^{l+\delta} f(z,y)\,dz +(c-l)(m-g)
      -\int_v^{v+\delta} f(z,y)\,dz .
\]
Pair the first integral with the initial part of the last having the same length. The rest contributes at most zero. In both cases the first point precedes the second and the relevant old distances from \(c\) lie in the indicated ranges. A drop in old density is a rise of \(F\).

## Verifying the extra profile

Use the endpoint formulas and the interval checks from [the half-integer proof](README.md), substituting \(a_0\) for its seam coordinate in the tile geometry. The height denominator \(P\) remains 128. The slope \(r\) and offset \(q_0\) now use 16 and 48 bins respectively. For the overall wedge height take the maximum of the integer bounds from [the signed phase proof](../wedge/PHASE_PERIOD.md) using 512 angular bins, then round up to denominator 128. The checker ensures the last half unit is on the required edge and the window and adjacent bands span less than 5/2. Only one end can affect a window, since the wall bands are separated by at least \(3-1/8\). The first direction preserves wall profiles by translation in the comparison slabs for the second direction, and within the inserted strips there it retains the constant central density, as in the parallel-strip proof.

The old knots have arbitrary positive widths. Round each distance interval outward to units of \(1/S\), and include every cell of the directed period having positive overlap. The code unfolds two periods and checks that they suffice. For a height step of width \(1/P\), use the largest loss bound among the wall rows with positive overlap, and the smallest extra gain bound among those same rows. Every other transverse step is central and contributes zero. These are conservative bounds for the actual integrals. As in the half-integer proof the demand for a window is the largest sum of losses minus gains, with zero included as a choice. This uses one summand per height step. The common factor \(1/P\) cancels against that for the window integral. The final cumulative sums of the nonnegative extra profile must dominate every demand. Affine interpolation between mesh positions then proves the inequalities for all window starts.

The implementation computes several integer demands in parallel using lanes of \(B\) bits. Put \(T=2^{B-1}\). Each lane holds one window, and \(T>2P\max W\), where \(W\) is the original array in integer density units. Given a current nonnegative requirement \(q\) and a new signed sum \(z\), form \(T-q+z\). Every partial sum stays in \([0,2T)\), since the sum contains fewer than \(P\) terms bounded by \(\max W\). Thus no carry or borrow crosses lanes. The top bit is set exactly when \(z\ge q\). In those lanes use the lower bits to add \(z-q\) to \(q\). Other lanes retain \(q\). The scalar check `net.profile(w,s,c,neg,plain=True)` computes the same result by ordinary sums, with \(c\) here the cap numerator and `neg` indicating contraction.

## Final mass

Let \(G\) be the integral of the computed extra profile on one end. Use
\[
 E=\int_0^b M(y)\,dy+G\quad\text{in expansion},\qquad
 E=\int_0^b m(y)\,dy-G\quad\text{in contraction}.
\]
The new profiles are nonnegative, so the central density and wall minima assumed by the [wall-minimum test](../../large_end/PADCUT.md) remain valid. Its selected distance \(H\) depends only on the original witness. Write \(M_H\) for the mass at zero displacement with that reduction. Before the reduction both sets of operations together add \(x[2(L-2b)u+4E+xu]\). Adjusting the removed mass by \((u-1)[(L+x-2b-2H)^2-(L-2b-2H)^2]\) gives final mass
\[
 M_H+x\big[2(L-2b)+4E+4H(u-1)+x\big].
\]
The root verifier compares this exact value to the source count. A strict mass deficit excludes a packing and gives the strict side bound by compactness. The search helpers and discovery caches play no role in verification.
