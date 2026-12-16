# Review of periodic area witnesses and signed joins

The `period/` rows of the three tables passed a source-level review during the search. The different tables reuse certificates and their counts overlap. This review concerns how a finite periodic field yields a lower bound on a larger board. It assumes that every admissible unit square on the original finite board has integral at least one. That premise needs its own pose replay.

## Reproduce the arithmetic checks

Run the following from the package root with Python 3.10 or newer and assertions enabled.

```sh
python3 -B audits/period.py
python3 -B frontier/wedge/check_integral.py best.csv
```

The first command checks all three tables. It reads the actual rectangles and interval ranges produced by the proof scripts. It independently reconstructs their densities, verifies the geometric enclosures with integer arithmetic, checks the closer central cuts by a second quadratic calculation and integrates the overlapping maximum joins. The second command re-integrates the undisplaced and signed rows of a chosen table, sharing the extra profile calculated by the primary code. Replace `best.csv` with another ledger as needed. For full geometry of a selected count use `python3 -B verify.py --replay best --whole --case 498 --match`, substituting a count of interest. Results and receipts remain subject to external review.

## Why the comparisons work

1. **Finite grid.** The checker takes nonnegative weights on reflected tensor cells. For each merged rectangle the supplemental audit divides its mass by its area and uses four corner differences to reconstruct every represented cell value. The result agrees with the original field up to the quarter-board boundary plus the three-quarter buffer and never exceeds it elsewhere. The buffer exceeds the maximum coordinate half-span of a unit tile. Finite verification uses the symmetries before any joining takes place.
2. **Integer extension.** Every central cell, including those in rows touching a wall, agrees in width and density with its representative in the first period. The central interval is longer than three. A tile meets at most one outer band per coordinate. If its projection lies in the central interval, translate its first endpoint into the first period. The far endpoint is then at distance at most \(1+\sqrt2\) from the beginning. This permits independent translations in the two coordinates without changing tile shape or charge.
3. **Overlapping maximum.** On the two-copy seam the overlap exceeds the entire tile span. Each coordinate can use a single admissible copy throughout the tile. The audit integrates by four corner squares, four walls split at the two sets of translated knots and a uniform center. It checks equality to the primary two-dimensional maximum integral and a strict deficit at the source count.
4. **Signed parallel strips.** For an insertion of width \(d>0\), the row maximum plus a nonnegative extra profile pays for the new strip. For a shortening by \(d\), two old intervals of total width \(2d\) collapse into one interval of width \(d\). The summed values minus the row minimum dominate both old values, and adding the profile retains nonnegativity. The negative sign in the directed variation calculation only exchanges a drop and a rise. Enumerating the seams in decreasing coordinate order verifies separation from old changes, space at both ends and the cap on each width. A later perpendicular seam sees constant central density in its comparison slab because the first profiles end less than one fifth of a unit past the wall bands for the phase and window methods. The centered coarse method has a larger available clearance.
5. **Central cut.** An intervening join preserves the old wall minimum away from the corner and the old central lower density. For penetration depth \(s\), twice the integrated excess from a piecewise constant wall minimum \(v\) is \(\sum_i \Delta v_i(s-u_i)_+^2\), with breakpoints \(u_i\) measured outward from the central square and initial value 1 before the first jump. The supplemental check adds twice the appropriate geometric budget from [the wall proof](../large_end/PADCUT.md). It checks both endpoints and any interior minimum on each quadratic piece. The strict source inequality uses this reduction once, after both joins.

## Tilt, reflections and window arithmetic

For a tile with ordered absolute direction cosines \(a\ge b>0\), put \(r=b/a\), \(t=(a-b)/2\). At a seam let \(z\) be the left edge of the new strip minus the tile center, \(q_0=t-z\), and let \(\lambda\) be the tilt coefficient. On the retained branch \(z\ge-d/2-\lambda t\). The reflected branch uses \(-\lambda\) and reverses the period. In particular
\[
 t+z+b^2d\ge t(1-\lambda-(a+b)d)\ge0 .
\]
This is the sign needed to exclude a second potentially losing interval at the opposite vertex. The case \(b=0\) has no losing slice. Every comparison stays within the stated slab of radius \(4/5\) since \(\sqrt{(1+\lambda^2)/2}+d/2<4/5\) for the allowed caps.

The adjacent possible loss has height at most \(rq_0\). The full crossings available to pay for it have length \(\sqrt{1+r^2}-rd\). At depth \(w\) into the full crossings the right endpoint relative to the strip is
\[
 \min\left((1+r^2)q_0+rw,\ (\sqrt{1+r^2}-w)/r\right).
\]
Both terms matter for a long window. At height \(w\) into the possible loss the endpoints are \(w/r\) and \((1+r^2)q_0-rw\). The translated comparison uses up to one strip width immediately preceding each endpoint. These formulas also hold under shortening in the old seam coordinates. The supplemental checker uses rational square-root enclosures on a scale of \(10^{10}\), integer distances and the actual ranges returned by the generic window code. It checks both directions and each reflected steering parameter. A separate 2,048-bin slope test verifies simultaneous reach and height for phase profiles.

For each height step, taking the largest possible loss and the smallest guaranteed gain across all intersected wall rows gives a valid bound. The extra profile must dominate the sum of losses less gains on every adjacent full window. Between neighboring mesh starts, each fixed set of step integrals is affine. Verifying each inequality at both ends suffices, even if the maximizing pattern changes in the interior. The signed packed sums have enough guard space to prevent borrow or carry between windows. The supplemental script checks the input intervals to this step. The primary verifier evaluates the profile and integrates its mass.

Further details are in [the finite extension](../large/PERIODIC.md), [signed strips](../frontier/wedge/SIGNED.md), [the directed comparison](../frontier/polish/NET.md), [full windows](../frontier/strict/README.md) and [tilt selection](../frontier/strict/ASYMMETRIC.md).
