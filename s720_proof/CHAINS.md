# Opposite-wall chains in optimal packings

**Consequence at side 27.** In any packing of 720 unit squares in a closed square of side 27, there is a chain of 27 axis-parallel tiles from one wall to its opposite. Consecutive tiles share a segment of positive length. The chain may step sideways. The conclusion does not require the centers to be collinear or the whole packing to be a grid.

The argument applies to a class of covering certificates. The only computer-assisted premise needed for the chain at 720 is the same one as for [the minimum side](README.md). The stronger numerical results near the end use a second short integer calculation.

## 1. A contact inequality from an open-board cover

Let $K\ge2$ be an integer. Let $\mu$ be a nonnegative finite measure on $(0,K)^2$ of total mass $M$, consisting of an integrable area density and integrable length densities on the internal lines $x=i$ and $y=i$ for $1\le i<K$. Suppose

$$
\mu(Q)\ge1\quad\text{for every closed unit square }Q\subset(0,K)^2.
$$

We apply this to a packing of $n$ unit squares in the **closed** board $[0,K]^2$, allowing rotations and boundary contacts. Call a tile upright if its sides are parallel to the board. A grid tile is an upright tile with both coordinates of its lower-left corner integral.

Form the horizontal directed graph from the upright tiles with integer left edge. Such a tile occupies one strip $[i,i+1]\times[0,K]$. Draw an arc from a tile in strip $i-1$ to one in strip $i$ if they share a vertical edge segment of positive length. Give the arc weight equal to the line mass of the shared segment. The leftmost strip is the source set and the rightmost strip the target set. Interchanging coordinates gives a vertical graph. Keep arcs of zero weight if the contact has positive length.

A cut puts all source tiles on the first side and all target tiles on the second side. Only arcs from the first side to the second count toward its weight. Write $F_x,F_y$ for the least cut weights in the two graphs.

**Lemma.** Every such packing satisfies

$$
n\le M+F_x+F_y.
$$

**Proof.** Choose any cut in each graph. For every tile of the horizontal graph, assign horizontal translation $+\varepsilon$ on the first side and $-\varepsilon$ on the second. For every tile of the vertical graph assign the analogous vertical translation. The two choices can be made independently even for a tile in both graphs. In any coordinate not assigned this way, translate inward by $\varepsilon$ at a wall, and use zero away from the walls. The width in either coordinate is at most $\sqrt2<K$. The assignments at the walls are consistent, and for all sufficiently small $\varepsilon>0$ the individual translated tiles are strictly inside the board.

**We apply the cover separately to each translated tile.** The translations need not preserve a packing. The sum of the masses of the translated tiles is at least $n$.

In the limit the area terms sum to at most the area part of $M$, by disjoint interiors and dominated convergence. Consider a fixed vertical line carrying weight. Except for finitely many endpoints or crossings, its points are outside all original tiles, inside a single tile, or on one or two collinear vertical edges. The points in the first two classes contribute at most once in the limit. A vertical edge at an integer abscissa belongs to an upright tile of the horizontal graph. Its right edge is counted after a positive horizontal shift and its left edge after a negative shift. On a shared segment, both tiles count the point exactly when the left tile is on the first side and the right tile on the second. That is a forward cut arc. No point of positive line measure can be counted three times, because on either side of the line two tiles covering the same open subsegment would have overlapping interiors. The shifts in the other coordinate affect only endpoints in this limit.

Consequently the limiting vertical contributions are bounded by all the vertical mass plus the horizontal cut weight. The horizontal lines give the other cut weight. Dominated convergence is applicable on each line since all the densities are integrable, the exceptional points have zero mass and the multiplicity is bounded by $n$. Minimize over the two cuts. This proves the lemma.

## 2. Chains and the number of upright tiles

If a directed graph has no path from source to target, the set reachable from the sources gives a cut of weight zero. Thus when $n>M$, the lemma forces a path in at least one direction. Each arc advances by just one strip. The path consists of exactly $K$ distinct upright tiles, with a positive-length shared segment at each step. This argument works for arbitrary real tile positions.

Write $p_x,p_y$ for the maximum numbers of pairwise tile-disjoint spanning paths within the two graphs, respectively. A horizontal path and a vertical path may use a common tile. If

$$d=n-\lfloor M\rfloor>0,$$

then $p_x+p_y\ge d$. In fact, the directed vertex version of Menger's theorem gives a set of $p_x$ tiles meeting all horizontal paths, with endpoints eligible for removal, and likewise for $p_y$. For completeness, split each vertex into an entrance and exit with unit capacity between them. Give all original arcs, and connections from a new source and to a new target, capacity $n+1$. Augment by integral units while a residual path exists. At termination the reachable vertices in the residual network give a cut of capacity equal to the flow. The cut has capacity at most $n$, hence consists only of split-vertex arcs. The integral flow decomposes into that many disjoint paths. This proves the required vertex statement. Remove the union of the two sets. The remaining packing has no spanning path and therefore has at most $\lfloor M\rfloor$ tiles. This proves $p_x+p_y\ge d$.

**Crossing observation.** A horizontal and a vertical spanning path share exactly one tile, and it is a grid tile. Write the lower-left corners on the two paths as $(i,a_i)$ and $(b_j,j)$ for indices $0,\ldots,K-1$. Positive-length contacts imply $|a_{i+1}-a_i|<1$ and $|b_{j+1}-b_j|<1$. Interpolate linearly to obtain functions $a,b$ on $[0,K-1]$ taking values in that same interval, each with Lipschitz constant strictly below one. By the intermediate value theorem $b\circ a$ has a fixed point $t$. Write $v=a(t)$ and choose nearest integers $i,j$ to $t,v$. Then

$$|a_i-j|\le |a_i-a(t)|+|v-j|<1,\qquad |b_j-i|<1.$$

The corresponding tile interiors overlap, so they must be the same tile. Its corner is $(i,j)$. Two different common tiles would give two fixed points of the strict contraction $b\circ a$, which is impossible.

Select $p$ horizontal and $r$ vertical paths, disjoint within each direction, with $p+r=d$. Their union has exactly $Kd-pr$ tiles. Consequently the number $U$ of upright tiles satisfies

$$
U\ge Kd-\lfloor d^2/4\rfloor .
$$

At least $\lceil d/2\rceil$ mutually disjoint chains run in one direction. These statements also hold with any positive integer $d\le n-\lfloor M\rfloor$, by taking a subset of the paths.

At side 27 the [verified measure](side27.txt) has $719<M<720$. At $n=720$ the first conclusion gives the claimed chain. For $n=721$ at least 53 tiles must be upright, and for $n=722$ at least 79 must be upright.

**Extension using earlier measures.** If the stated open-board covering inequalities in the earlier work hold, the same proof applies to every integer $K\ge27$ and $K^2-9\le n\le K^2$ with $d=n-K^2+10$. In particular every packing at $n=K^2-9$ and side $K$ has a spanning chain. This consequence uses the form of the measures and their total masses, beyond the reported side equalities. The other inputs are [#1498](https://github.com/jlevy/squares/issues/1498) at 28 and 29, [#1496](https://github.com/jlevy/squares/issues/1496) at 30, [#1490](https://github.com/jlevy/squares/issues/1490) at 31, and asa.jp's [updated measures for all $K\ge32$](rigorous/CORE-PROOF.md) associated with [#1450](https://github.com/jlevy/squares/issues/1450). Those earlier full geometric replays are outside this calculation. All conclusions at side 27 use the supplied side-27 proof alone.

## 3. Bounds from line densities at side 27

These are consequences of this specific certificate. [Chain deletion](ALIGNMENT.md) strengthens several entries further. The combined counts are on page 7 of [the short note](Side-27.pdf). No claim is made that the lower bounds on the counts of upright or grid tiles are sharp.

Use the units $D=24\cdot2^{32}$ for line mass, so a mesh segment of length $1/24$ contributes exactly its integer table entry to $D\mu$. The vertical and horizontal line arrays are identical by symmetry. For internal line $i$ define $B_i(m)$ as the largest mass, multiplied by $D$, of up to $m$ unit intervals on that line with disjoint interiors.

**Exact interval calculation.** An optimum can be attained with all endpoints on mesh points. Indeed, measure distances in mesh cells and send every starting coordinate $z$ to $\lfloor z+t\rfloor$ for the same $t$ uniform on $[0,1)$. Separation by at least 24 cells and containment are preserved. For a window of width 24, mass varies affinely between consecutive integer starts. The expected rounded mass is therefore the original mass. Some simultaneous rounding does at least as well. If $P_j$ is the prefix sum through the first $j$ segments, the maximum on those segments with at most $m$ windows is

$$
V_m(j)=\max\{V_m(j-1), V_{m-1}(j-24)+P_j-P_{j-24}\}
$$

for $m>0,\ j\ge24$, and zero for $m=0$ or $j<24$. The two choices are to leave the last segment unused or end a window there. Thus $B_i(m)=V_m(648)$.

**Counting with cuts.** Put $X=DF_x$ and $Y=DF_y$. On each internal line $i$ the cut separating all strips before $i$ from the others costs at least $X$ in scaled units for a vertical line. Its charged contact segments are disjoint up to endpoints and lie within the unit edges of the tiles in strip $i-1$. They also lie within the edges of the tiles in strip $i$. Thus each adjacent strip must contain at least

$$r_i(X)=\min\{m:B_i(m)\ge X\}$$

tiles from the horizontal graph. Set $r_0=r_{27}=0$ and $R(x)=\sum_{j=0}^{26}\max\{r_j(x),r_{j+1}(x)\}$. The horizontal graph has at least $R(X)$ tiles. The vertical one has at least $R(Y)$. Both scaled cut weights are bounded above by $H=\min_i B_i(27)=465109856748$.

Write $\delta=D(n-M)$. We have $X+Y\ge\delta$. Hence one graph contains at least $R(\delta/2)$ tiles. For a bound on the sum of the graph sizes, try each breakpoint $x$ among all the $B_i(m)$ from 0 to $H$ and minimize

$$
R(x)+R(\max\{0,\delta-x\})
$$

over those with $\delta-x\le H$. Rounding $X$ up to the nearest breakpoint leaves $R(X)$ unchanged and only reduces the other requirement. All breakpoints are integers, so $R(z)=R(\lceil z\rceil)$ on the admissible range. This explains the integer ceilings in [contacts.py](contacts.py).

The graphs intersect exactly in the grid tiles. If the bound on their summed sizes is $b$, at least $b-n$ tiles must be grid tiles. If $\delta>H$ both cut weights are positive, so there is at least one path in each direction. For $d\ge2$ one can then choose $p+r=d$ with both positive, giving at least $pr\ge d-1$ different grid tiles by the crossing observation. In this example both directions are forced from 725 onwards, since $M+H/D<725$.

| Tiles | Chain bound | One graph | Sum of graph sizes | Upright at least | Grid tiles at least |
|---:|---:|---:|---:|---:|---:|
| 720 | 27 | 27 | 27 | 27 | 0 |
| 721 | 53 | 27 | 54 | 53 | 0 |
| 722 | 79 | 54 | 108 | 79 | 0 |
| 723 | 104 | 106 | 187 | 106 | 0 |
| 724 | 129 | 158 | 293 | 158 | 0 |
| 725 | 153 | 231 | 447 | 231 | 5 |
| 726 | 177 | 316 | 626 | 316 | 6 |
| 727 | 200 | 422 | 842 | 422 | 115 |
| 728 | 223 | 551 | 1098 | 551 | 370 |
| 729 | 245 | 701 | 1389 | 701 | 660 |

A zero in the last column means the estimates here give no positive bound. At 729 the simple area argument is stronger. The board is tiled, the bottom edge must be covered by full unit edges, and their removal leaves a rectangle. Repeating by rows forces the entire grid.

Run `python -IB contacts.py` to reproduce the table. The calculation uses integer segment weights and rational comparisons. The geometric covering premise is checked by `python -IB replay.py --threads 4`. The argument in Sections 1 and 2 can be read independently of the numerical refinement in Section 3.

### Second arithmetic calculation

[strip_check.py](strip_check.py) unfolds the measure independently. For a fixed number of ordered windows on a line, write their mesh starts as $24j+u_j$ with $j$ starting at zero. The offsets are nondecreasing. Maximizing over the last offset with prefix maxima gives the line capacities for all counts. For a strip with $c$ tiles, the smaller of the two neighboring line capacities at $c$ bounds the flow through it. At a wall, only the one internal line is relevant. The program distributes a budget of tiles over successive strips, maximizing the minimum of these strip bounds. It then tries every pair of horizontal and vertical budgets and compares all 60 entries to the table above. Run `python -IB strip_check.py` for this alternative calculation.
