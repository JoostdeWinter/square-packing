# Choosing a phase for either signed displacement

This method uses the [two signed strip formulas](SIGNED.md) for a periodic field with uniform center. Its geometric input is the original finite board proof for that field. Only the placement of the strip and the estimate on the potentially losing slices change. The earlier central-strip and translated-seam choices remain independently usable.

The arithmetic entry point is `phase_period.joined_mass(w,k,d,A)`. As for the signed strip, the displacement is d/S, where S is the coordinate scale. The positive integer marker A is 129 + 128i + s, where i = 0,1,2,3 selects respectively a cap C = 4,16,64,128 in units of 1/1024, and s is the zero-based index of a knot in one central period. This format uses 129 through 640. The proof checks the selected phase directly. The search for the strongest such choice need not be repeated.

## Placement

Write L=k+α, b for the wall depth, and h=|d|/S ≤ C/1024. Take the old-board seam origin c congruent modulo one to the selected knot and nearest to L/2. If tied, take the larger value. Use the same c for both coordinates. As in the signed proof insert [c,c+h] for expansion, or replace [c−h,c+h] by [c−h,c] for contraction. The branch choice still compares the tile center with the strip midpoint. Reflection takes the old origin c to L−c and swaps the two comparison branches.

Since L≥2b+3 and |c−L/2|≤1/2, both distances from c to the board ends are at least b+1. All old horizontal coordinates involved in a possible charge difference lie within h/2+√2/2 < 4/5 of c, or within h of it. Thus the relevant region is central. The extra profiles extend less than 1/5 past b, so the first strip still has constant central density in the slab needed by the second join. The two end profiles cannot be involved in a single adjacent-interval test. Indeed A₀+2B < 5/2, where A₀ is the chosen full-crossing height and B bounds all tested wedge heights, and even in contraction the gap between the wall bands is at least 3−1/8. The central reduction is unchanged.

## Direction of the variation

Use the slice geometry of the [strip lemma](README.md), reflecting the boards when needed so the tile center lies to the left of the strip midpoint. If the left edge of the strip is a₀, a potentially losing horizontal slice [l,u] has l>a₀ and u>a₀+h. The slice geometry yields the height and reach bounds in [the phase proof](PHASE.md), with width h. In particular for the ratio r of smaller to larger absolute edge direction cosines,

$$
 u-a_0\le D(r)=\tfrac12\left((1-r)\sqrt{1+r^2}+h(1+r^2)\right).
$$

For expansion a₀=c. The loss is at most h times the greatest rise among old row values from c through c+D(r), as proved by pairing the two short intervals in the phase proof.

For contraction a₀=c−h. We claim the loss is at most h times the greatest **drop** among old row values from c through c+D(r). When l≥c the loss equals

$$
 \int_0^h (f(l+t,y)-f(u+t,y))\,dt.
$$

These paired positions are ordered and u+h ≤ c+D(r). In the remaining case c−h<l<c<u, the new strip has density f(x,y)+f(x+h,y)−m(y)+g(y). Subtracting the new charge from the old gives the loss

$$
 \int_c^{l+h} f(x,y)\,dx +(c-l)(m(y)-g(y))-\int_u^{u+h} f(x,y)\,dx.
$$

Pair the first integral with the first l+h−c of the final integral. Each difference is bounded by the greatest drop in that direction. The remaining part contributes at most zero because m is a lower bound and g is nonnegative. This proves the claim. On the reflected branch the same argument traverses the old period in the opposite direction.

## Exact checks

The proof of the angular bounds is identical to [the mesh-16 variant](PHASE.md), with R = 512 equal bins for r, P = 1024 for heights, and the reach expressed in units of 1/Z with Z = 64. In the reach comparison replace 16 by Z and use the reach numerator as the unknown. The checker verifies each bin by integer inequalities. The full-crossing length A₀ is the largest multiple of 1/P at most √(1−(C/P)²). Write J/P for the wedge height in one bin and z/Z for its reach.

Starting at the selected knot, take successive cells in each direction until their total width reaches z/Z, allowing wraparound. Within every transverse wall row compute the greatest rise along this sequence, or reverse the sequence first for contraction to obtain the greatest drop. Each gives a nonnegative vector of variations. A vector already bounded in every row by one with at least its wedge height can be discarded. The upper mesh envelope for each remaining vector is constructed as in [the signed proof](SIGNED.md), by taking the maximum among all rows with positive overlap with a height cell.

For each length-A₀ window, take the largest demand over both neighboring intervals and all retained vectors and associated heights J/P. The code constructs g and independently checks its cumulative sums against these demands. As before all relevant interval integrals interpolate affinely between mesh points. Both joins use this g. Evaluating the signed mass formula now completes the proof.

The optional `search` function returns candidate displacements in the same form as `signed.search`. Its quadratic-root test uses the equivalence of aq²+bq+c < 0 and (2aq+b)² < b²−4ac for positive integer a after clearing denominators. Only the final rational mass comparison is needed to verify any one row.
