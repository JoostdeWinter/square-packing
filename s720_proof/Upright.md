# A finite formula for the upright limit

This independent calculation checks the boundary of the rotation domain for a whole class of measures. A complete proof also needs positive tilts. The checker in `verify.c` covers both.

Use a square of integer side $K$ with an integer mesh of $q$ cells per unit. Measure coordinates in cells, so the tile has side $q$ and the board has side $Kq$. The measure has nonnegative area density on cells and nonnegative line density on mesh segments along the internal lines $x=mq$ and $y=mq$. There is no mass on the board boundary and no point mass. Densities are integers divided by $d$, per unit of physical area or length.

**Claim.** For positive tilts tending to zero, the smallest limiting weight of a unit tile strictly inside the board can be computed by examining only $(Kq-q+1)^2$ possible pairs of mesh indices. At each pair, the two pairs of opposite edges can be treated separately. The same number is a lower bound for all upright tiles.

## The formula

Consider integer indices $0\le i,j\le Kq-q$. Start with the area sum of the $q$ by $q$ block based at $(i,j)$. Add the two line sums below, each multiplied by $q$, and divide the final number by $dq^2$.

- For $mq<i<(m+1)q$, the vertical sum is the sum of the $q$ line entries at $x=(m+1)q$ starting at height $j$. For $i=0$ use the line at $q$. For $i=Kq-q$ use the line at $Kq-q$.
- For $i=mq$ in the interior, let $a_r$ and $b_r$ be the line entries at heights $j+r$ along $x=i$ and $x=i+q$. Use the minimum over integers $0\le t\le q$ of

$$
\sum_{r=0}^{t-1}b_r+\sum_{r=t}^{q-1}a_r.
$$

For the horizontal sum exchange the two coordinates and the order of the low and high lines in the split formula. The bottom line supplies the prefix and the top line supplies the suffix. Empty sums vanish. The least result over all $(i,j)$ is the claimed bound.

## Why these possibilities suffice

Take a convergent sequence of bounding box minima, with limit $(x,y)$, for tilts $\theta\downarrow0$. Such subsequences exist by compactness, including for a sequence converging to the lower limit of the weight. The area weight converges to the area weight of the axis-parallel block. At a nonaligned limiting abscissa, the tile has a single vertical chord converging to length $q$ on the indicated line. No other vertical chord survives.

If $x=mq$ in the interior, put $S=q\sin\theta$ and $C=q\cos\theta$. Write $x_0,y_0$ for the current bounding box minima. The four vertices measured from that corner are $(0,C),(S,0),(C+S,S),(C,C+S)$. Set $\alpha$ to the limit along a further subsequence of $(x-x_0)/S$ clipped to $[0,1]$. The line $x=mq$ collects the upper section of the limiting vertical interval, starting at $y+q(1-\alpha)$. The line $x=(m+1)q$ collects its lower section, ending at the same height. This follows by linear interpolation on the two nearly vertical edges and $(q-C)/S\to0$. Cases outside the clipping interval give one full chord. At the left wall strict containment forces $\alpha=0$. At the right wall it forces $\alpha=1$ in the limit. The horizontal split follows by the same calculation with the bottom and top edges, with the opposite order.

Conversely, an arbitrary choice of the two interior split fractions can be approached simultaneously. For vertical fraction $\alpha$ and horizontal fraction $\beta$, take $x_0=x-\alpha S$ and $y_0=y-\beta S$ in the aligned coordinates. Use a constant minimum for a nonaligned coordinate. At either wall use the corresponding extreme fraction with an inward adjustment of order $S^2$. The adjustments vanish after division by $S$. This realizes each limiting weight and justifies minimizing the two sums independently. For negative tilts, a reflection gives the positive case when the table has reflection symmetry, as here.

It remains to show that nonintegral minima cannot improve the result.

1. With neither coordinate aligned to an integer unit line, the limiting weight is bilinear on each mesh cell. The minimum over the closure occurs at a corner. If a corner lies on an integer unit line, the chord selected from that side is an allowed extreme split there.
2. With one coordinate aligned, say $x=mq$, consider $j\le y\le j+1$. The area and unsplit horizontal contribution are affine on this interval, using the corresponding one-sided choices at its ends. The vertical cost as a function of its splitting height is piecewise affine, with breakpoints only at integer mesh heights and at $y,y+q$. It suffices to try those two endpoints and the fixed heights $j+1,\ldots,j+q$. For each choice the cost is affine in $y$. Its least value is attained at one of the endpoints of the mesh interval. The interchanged case is identical.
3. With both coordinates aligned, both are already integer indices. The splits have integral breakpoints, so the stated formula applies directly.

At exactly zero angle, a closed tile on an aligned edge receives both full chords. By nonnegativity this can only increase the weight relative to a permitted split. For an open board a tile can also be moved slightly away from the zero angle while keeping the same bounding box minimum. This completes the lower-bound argument for the upright case.

The calculation in `upright.py` uses integer prefix sums, with no numerical optimization. For $K=27$ and $q=24$ there are $625^2=390625$ pairs. A pass at zero tilt gives no quantitative interval of positive angles by itself.
