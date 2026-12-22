# A scan with the five interior integer points

Use $D=10^6$ ticks per unit. In this note the geometry is in ordinary units unless tick values are specified. The board contains thirty closed unit squares that are pairwise disjoint and strictly inside the open board $(0,6)^2$. Take any vertical line $x=m$. A tile is called active on this line when it contains one of the five points $(m,j)$, $1\le j\le5$. At most five tiles can be active. A horizontal scan uses the quarter-turned coordinates $(y,6-x)$.

## 1. Guaranteed activity can extend beyond a unit chord

Write the tile centre as $(x,y)$, and its angle in $[0,\pi/2]$ as $\theta$, with $c=\cos\theta$, $s=\sin\theta$. A vertical chord at offset $d=m-x$ has length at least one whenever
$$
 |d|\le h=\frac{c+s}{2}-cs .
$$
This is the chord bound of the background proof, with closed endpoints allowed since the tiles are closed. A unit chord meets an integer and the two board walls are excluded. We now show how information on $y$ can certify a wider interval of activity.

Take $0\le d\le1/2$. The vertical chord contains the point $(m,y)$ by the inscribed disk. If the tile is inactive, the entire chord is strictly between consecutive integer levels $j,j+1$, $0\le j\le5$. In particular $j<y<j+1$, and $d>h\ge|c-s|/2$. Both $c,s$ are positive since the axial case has $h=1/2$. The lower and upper heights of the chord are then
$$
 y+\frac{sd-1/2}{c},\qquad y+\frac{1/2-cd}{s},
$$
respectively. These formulas follow by solving the two side inequalities of the square and using $d\ge|c-s|/2$. Inactivity therefore implies both strict inequalities
$$
 d>\frac{1/2-c(y-j)}s,\qquad d>\frac{1/2-s(j+1-y)}c .
 \tag{1}
$$
For $d<0$ rotate by half a turn, using $6-y$ in place of $y$.

Suppose the centre heights of a tile in a fixed angular bin belong to $[l,r]$. For every possible $j$ in (1), the first fraction is bounded below using $r-j$ and the second using $j+1-l$. Each fraction is minimized over the bin separately. The larger of those two lower bounds is a necessary lower bound for an inactive offset in that cell. Taking the least over the candidate cells and capping at $1/2$ gives a guaranteed activity radius in the positive direction. Take its maximum with the old lower bound for $h$. The negative radius comes from the same calculation with $[6-r,6-l]$. The two radii may differ.

For an exact implementation round each argument $r-j$ or $j+1-l$ upwards to thousandths. When an argument is at least $1/2$, the checker uses zero for this particular radius test. This is safe because $d>h>0$ whenever it is needed. For $0\le u<1/2$ precompute the minimum over the bin of
$$
 (1/2-u\cos\theta)/\sin\theta .
$$
The derivative has sign $u-\tfrac12\cos\theta$. The minimum is at an endpoint, disregarding a zero denominator, or where $\cos\theta=2u$ if this value occurs in the bin. In the latter case the minimum is $\sqrt{1/4-u^2}$. The second orientation uses $\pi/2-\theta$ instead. The table in deepmark.h rounds down to whole ticks with integer division and integer square root. It takes the running minimum as $u$ increases. Products of tick values for the square root are below $10^{12}$. Products of a tick value and a frame numerator or denominator are below $1.4\cdot10^{11}$.

## 2. Sweeping and branching

For angular bin $k$ write $[x_k^-,x_k^+]$ for the current projected coordinate bounds and $a_k,b_k$ for the negative and positive activity radii. All are in ticks here. Positions where activity is guaranteed include the interval
$$
 [L,R]=\big[\max_k(x_k^+-a_k),\ \min_k(x_k^-+b_k)\big].
$$
The capacity-five sweep and choice of branching line use these intervals in place of the older unit-chord intervals. If five other tiles are active throughout an open interval $(A,B)$, a candidate centre in bin $k$ cannot have $A-b_k<x<B+a_k$. The three alternatives in the line branch are now
$$
 x\le m-b_k+1,\qquad m-b_k+1\le x\le m+a_k-1,
 \qquad x\ge m+a_k-1.
$$
The middle condition guarantees activity on $m$, so the old first-exception argument still applies. The transverse box only narrows when a centre polygon is cropped, hence the computed radii cannot decrease for retained bins. The final central case explicitly checks all six guaranteed intervals.

It is important that the original chord intervals are separately maintained. All tests that actually require chord length at least one still use those original intervals. Only activity tests use the larger intervals.

## 3. A set of tiles with exactly enough labels

With mode bit 2097152, hall.h makes an additional sweep. For each tile bound the set of numbers $j$ it can cover by its transverse projection expanded by the maximum half-width in each bin. Take the interval from the smallest lower to the largest upper endpoint and include all integers $1\le j\le5$ in it. This is a conservative set of labels for the tile on any line.

Consider any group of $k$ tiles whose guaranteed activity intervals have common intersection $I$ of positive length. Every line in $I$ requires $k$ distinct labels, one for each tile. If the union of possible labels has fewer elements, the state is impossible. When it has exactly $k$, each label in the union is covered throughout $I$. Thus all other tiles avoid the corresponding closed line segments. This conclusion needs no assumption that the tiles keep the same owners as the line changes. The test visits groups by their last starting interval, breaking ties by tile number. It may immediately reject six active intervals.

The implementation also identifies some individual owners. At a given $m\in I$, the active vertical chord of each group member contains its own centre height. Since the chords are disjoint, the order of the assigned labels is exactly the order of these heights. If a tile has $u$ other members proved below and $v$ proved above it, exclude the $u$ smallest and $v$ largest labels for this tile. The counts come from disjoint ordered centre intervals, permitting equality of bounding endpoints since the actual heights cannot coincide. Intersect the remaining label choices with the tile's label set. An empty set is impossible. A singleton fixes this label for the whole interval $I$. When several groups require a fixed tile to cover subintervals of the same line, the tile covers their convex hull by convexity.

To exclude every other tile from a segment use the earlier rectangle exclusion of the background proof with zero transverse extent. For the required owner, each segment endpoint $M$ must belong to its square. Let $n$ run through the four frame normals at the midpoint of the bin in half-angle parameter, represented by integers. A necessary inequality for the centre $p$ is
$$
 n\cdot p\ge n\cdot M-\max_\theta H_\theta(n),
$$
where $H_\theta$ is the support of the centred tile. Angular distance from the midpoint stays below $\pi/4$. The support increases with this distance, so the larger of the two endpoint supports is a valid upper bound. Round it up to whole projection ticks. The stronger inequality along the segment is at the endpoint with larger $n\cdot M$. The new midpoint normals have components below $2\cdot512^2$, keeping the support products below $1.5\cdot10^{17}$. All clipping uses the existing outward-rounded polygon routine.
