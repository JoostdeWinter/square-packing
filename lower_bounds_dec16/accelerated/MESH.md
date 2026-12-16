# Mesh-16 corner and wall verification

The [accelerated mesh replay](mesh.py) checks the local geometry for the [eight adjusted entries](../frontier/strict/README.md) and [four adjusted entries](../frontier/polish/README.md). The main driver runs the corresponding endpoint inequalities using the original measures. The two changes below concern local coverage alone.

## A uniform contribution

Let \(f\) denote the adjusted corner with the adjoining wall and center cells. Let \(p\) denote the additional patch density. The original corner test uses \(f+p+\beta\), with \(\beta=0.000006\) for `strict` and \(0.00004\) for `polish`. Write \(T=116/16\) for the band depth. Every eligible unit tile \(Q\) in the original corner test lies inside the local array of side \(35/4\). Indeed, the lower walls constrain the tile to the first quadrant. Each center coordinate is at most \(T+3/4=8\), and the half extent is at most \(\sqrt{2}/2<3/4\).

The area of \(Q\) is one. Consequently

\[
\int_Q(f+p+\beta)\,dA \ge 1
\quad\Longleftrightarrow\quad
\int_Q\frac{f+p}{1-\beta}\,dA \ge 1 .
\]

The checker reconstructs the original coalesced rectangles. It subtracts \(\beta\) times each rectangle's area from its mass, checks that the result is nonnegative, drops zeros and divides the remaining masses and patch mass by \(1-\beta\). This uses exact fractions before the usual inward and outward rounding. This removes 15 coalesced rectangles in each field and gives every eligible tile the full uniform contribution without any loss from inner polygon approximation or interpolation. Every pose required by the proof lies inside the local array, even if outward rounding includes additional candidate centers.

## Which poses require the corner test

For the folded half-angle parameter \(0\le t=\tan(\theta/2)\le\sqrt2-1\), the half extent on either axis is

\[
 h(t)=\frac{1+2t-t^2}{2(1+t^2)}.
\]

The derivative is \((1-2t-t^2)/(1+t^2)^2\ge0\). Interchanging coordinates preserves the field, its symmetric corrections and its patch, so this angle range suffices.

* A tile meeting both inward bands must have both center coordinates in \([h(t),T+h(t)]\). The original angle generator provides the lower endpoint at the left of the bin, rounded down in lattice units. For the upper endpoint, the checker evaluates \(T+h\) at the right of the bin and rounds outward. If the bin reaches the fold, \(707107/10^6>\sqrt2/2\) bounds \(h\) instead. The coordinate scale \(G=2^{30}\) makes \(TG\) integral.
* A tile meeting neither band has central density one.
* A tile meeting only one band lies in the side region where the array equals the single-wall field continued with density one inward. Indeed, the other inward coordinate is everywhere at least \(T\), so the corner array has no area in the tile. The two sides have the same wall field after exchanging coordinates. Subtracting \(T\) in the tangential coordinate aligns the phase of the wall array. Translate by a whole number of periods to put the tangential center in \([1,2]\). Reflection preserves each periodic row and allows the same folded angle range. The last three wall rows and the central continuation have density at least one, as checked by the field reader. Hence a minimum normal coordinate at least \(113/16\) already suffices. The other tiles have normal center at most \(113/16+h(t)\) and are covered by the complete wall proof below.

The last two cases establish unit charge from the base field alone, so adding the nonnegative patch and uniform terms is safe. Boundary contacts have zero area. Together the three cases cover the entire original corner domain.

## Interaction with the translated boxes

The [grouped checker](group.h) can extend the final unit intervals beyond the root's upper coordinates. Each root reads its own bounds. For the mesh, the corner upper coordinate lies strictly between 7 and 8. The lower edge and the translates of the unit interval by 1 through 7 cover the entire required coordinate range. The checker may certify a larger box, discard a translated subbox only when its lower coordinate is strictly beyond the corresponding root upper limit, or intersect it with those limits before handing it to the single-box routine. Each true pose remains covered, including equality at the upper boundary. Angular descendants may retain a wider ancestor upper limit. Clipping to a child's own necessary bound is safe as well. Reusing the translations leaves the root and angle bounds independent. The wall domain has tangential upper coordinate 2, so the single-box traversal handles it directly.

## Complete replay

The same 84 angle roots cover the corner. The [low-angle wall program](../frontier/periodic/upstream/wall.cpp) verifies 116 levels through half-angle parameter \(1/100\). The remaining 82 wall roots begin at \(3/400\), so the domains overlap. The original G70 routine checks its mass and all 84 roots. Each batch must exit successfully and produce one ordered result per root with positive leaf count and minimum at least \(2^{48}\). A failed batch proves nothing. The original `checked.py` programs remain available for independent replays at the unscaled densities.
