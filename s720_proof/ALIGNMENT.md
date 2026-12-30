# How much empty space permits a tilted tile?

For positive integers $a,b$, put $n$ freely oriented closed unit squares with disjoint interiors in $[0,a]\times[0,b]$. A tile is **upright** if its sides are parallel to the rectangle. All other tiles are called tilted. Write $d=ab-n$ for the unused area. This is an integer.

**Theorem 1.** If $d\le2$, every tile is upright. The threshold is sharp for every $a,b\ge2$.

**Theorem 2.** If $d=3$, at most 33 tiles are tilted, regardless of the dimensions. If $d=4$, at most 106 tiles are tilted. These two bounds are not claimed to be sharp.

**Theorem 3.** With $d=1$ the packing, after possibly interchanging the axes, is a unit grid except in one row. The exceptional row contains $a-1$ upright squares that can slide horizontally subject to staying inside and having disjoint interiors. This description includes a missing grid square.

The sharpness construction for Theorem 1 is to remove a $2\times2$ corner block of a grid and place one unit square turned through $45^\circ$ at the center of the empty block. Its bounding box has side $\sqrt2<2$. The resulting unused area is exactly 3. The conclusion for $d\le2$ concerns orientation. Individual upright tiles need not have integer coordinates.

## Evidence and relation to earlier work

The proof uses an open-rectangle covering inequality. It has two routes for rectangles with both sides at most 27. The [side-27 certificate](README.md) suffices for **all** results here in that range. The general theorem for $d\le2$ uses only asa.jp's earlier [C9 measure](https://github.com/asa20261224/squares-k2-minus-9/tree/fe374ed5898eb224bfd5237345328c46210ced64) for arbitrarily large squares, together with the argument below. For Theorem 2 we use both measures. Their geometric coverage is the computer-assisted premise. The finite deductions below use only the table entries and integer arithmetic. See [the replay notes](rectangle/README.md).

H. Nagamochi's [Packing Unit Squares in a Rectangle](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v12i1r37), Theorem 1 and the sentence following it, discusses the minimum size at a fixed aspect ratio for $ab-2$ unit squares. Our question concerns the orientations of **every packing at the exact dimensions**. We do not rely on that paper for the proof, and make no claim to a complete priority search.

## 1. A removable chain

Take $a,b\ge2$. Suppose a finite nonnegative measure on the open rectangle has an area density and length densities on internal integer lines, with no atoms. Let its total be $M$, and suppose every closed unit square strictly inside has mass at least one.

If $n>M$, the [contact inequality](CHAINS.md) forces a spanning chain. The proof in Section 1 there applies verbatim with $a$ columns of width 1 and $b$ rows of height 1. More explicitly, form a graph of upright tiles with integer left coordinate and join consecutive columns by arcs across positive-length contacts. Use the transposed graph for rows. If neither has a spanning path, in each graph mark the tiles reachable from its first layer. Move marked tiles infinitesimally forward and all others in that graph backward. Move inward at walls in any unassigned coordinate. Each moved tile is inside the open board. Almost every point of each weighted line is counted at most once in the limit, because double counting on a segment would be an arc from a marked to an unmarked tile. Area is counted at most once in the limit as well. This gives $n\le M$, a contradiction.

**Deletion lemma.** A horizontal chain can be removed to give a packing in an $a\times(b-1)$ rectangle, preserving the unused area and all tilted tiles with their orientations. A vertical chain gives $(a-1)\times b$ in the same way.

**Proof.** Write the chain tiles as $[i,i+1]\times[h_i,h_i+1]$ for $0\le i<a$. We have $|h_i-h_{i+1}|<1$. Every other tile is either above or below the chain. To see this, intersect its interior with any open column $(i,i+1)\times(0,b)$. The intersection is convex. If nonempty it must lie wholly above or wholly below the chain tile there. These choices agree in adjacent columns that the tile meets. Otherwise a point of the tile's interior on their common boundary, which exists by convexity, would have height at least $h_i+1$ and at most $h_{i+1}$, or the reverse. Either contradicts the strict overlap of the two chain intervals. The columns met by a tile's interior are consecutive.

Remove the chain, keep the tiles below it fixed, and translate all the tiles above it down by one unit. In each open column, the tiles below now end at or below $h_i$, while those from above start at or above $h_i$. Within each group relative positions are unchanged. Any overlap of interiors would meet an open column. The new containment follows column by column and then by closure. The area and tile count both drop by $a$. All removed tiles were upright. This proves the lemma.

Consequently, whenever the **mass deficit** $ab-M$ strictly exceeds $d$, we can shorten a dimension. Apply the argument anew to the smaller rectangle. The sum of dimensions decreases at every step. A rectangle with a side of 1 admits only upright unit squares because a tilted unit square has both coordinate widths greater than 1.

## 2. Mass deficits from corner restrictions

Restriction to $(0,a)\times(0,b)$ in the lower left of a larger board is legitimate. A closed tile strictly inside this rectangle was strictly inside the original board. The restricting rectangle is open, so the lines at $x=a$ and $y=b$ are excluded. Both measures are symmetric in the two coordinates. Assume $2\le a\le b$.

**Direct route for $b\le27$.** For the side-27 table let $U=576\cdot2^{32}$. Sum, for each unit cell, its 576 area entries plus 24 times the sum of its 24 left-edge and 24 bottom-edge entries, treating the outer walls as zero. Adding these cell costs over $0\le i<a$, $0\le j<b$ gives $UM$. Over all 351 sizes, every deficit exceeds 1. Every deficit outside

$$
\mathcal E=\{(2,2),(2,3),(2,4),(3,3)\}
$$

is at least $5230119435265/U>2$. This gives the required deletion step outside $\mathcal E$ for $d\le2$. The four exceptions are treated in Section 3.

**Route for all sizes.** Use the [C9 pattern](rectangle/cover_c9.txt) of asa.jp on an integer square of side at least $\max(38,2b+2)$. In the rectangle under consideration, each block index is simply capped at $L=18$. This follows from the distance-to-wall rule in [Section 3.2 of the original proof](rigorous/CORE-PROOF.md). Put $C=144\cdot2^{20}=150994944$. In units of $1/C$, let $A_{ij}$ be the area mass of block $(i,j)$ and $V_{ij}$ the line mass on its left edge. The mass of its bottom edge is $V_{ji}$. Read $A$ by summing the 144 area entries and $V$ by summing its 12 entries and multiplying by 12. The two line rows after each block give $V_{ij}$ and $V_{ji}$, respectively. Also $V_{0j}=0$.

For $a,b\le L$ the scaled deficit is

$$
D(a,b)=\sum_{0\le i<a,\ 0\le j<b}(C-A_{ij}-V_{ij}-V_{ji}).
$$

For $a\le L$ and $b\ge L$ it is

$$
D(a,b)=D(a,L)+(b-L)V_{a,L}.
$$

Indeed the row identity $A_{L,j}+V_{L,j}+V_{j+1,L}=C$ for $0\le j<L$ makes the extra row telescope. At $a=L$ this slope vanishes because $V_{L,L}=0$. For $a,b\ge L$ the deficit stays $D(L,L)$, by the same argument in the other coordinate and $A_{L,L}=C$.

The following exact comparisons are made by [rectangles.py](rectangles.py).

* Among the 153 pairs $2\le a\le b\le18$, every deficit exceeds 1 in physical units. Outside $\mathcal E$ the smallest scaled deficit is $314244676>2C$.
* For $2\le a\le18$, $D(a,18)\ge502602727>3C$. Also $D(18,18)=689174352>4C$.
* For $5\le a\le18$, $D(a,18)+10V_{a,18}\ge607605335>4C$.

This supplies a deletion step for all $d\le2$ outside the four exceptions. It also supplies a step whenever $b\ge28$, $a\ge5$ and $d\le4$.

## 3. Small rectangles, by hand

**The $2\times2$ box.** If the coordinate width of a tile is $w=\cos\theta+\sin\theta$, with the angle folded into $[0,\pi/4]$, its center differs from the board center by at most $1-w/2$ in either coordinate. The absolute projection of this difference along either side of the tile is at most

$$
w(1-w/2)=\tfrac12-\tfrac12(w-1)^2\le\tfrac12.
$$

Every tile therefore contains the board center, strictly if tilted. If there are at least two tiles this rules out a tilt, since any neighborhood of a point of a closed square contains interior points of that square.

**A line cover for the other three boxes.** Use vertical lines at the internal integers, each trimmed by $\delta=1/16$ at both ends and carrying constant length density $29/24$. Its total is

$$
M=(a-1)(b-1/8)\,29/24.
$$

This is less than $ab-2$ for $(2,3),(2,4),(3,3)$. For the last case the total is $667/96<7$. For $2\le a\le4$ and $b\ge28$ we also have $ab-M>4$.

Here is the covering proof. An upright square strictly inside crosses an integer line in a segment of length at least $1-\delta$ after trimming. For a tilted tile write $c=\cos\theta$, $s=\sin\theta$, $w=c+s$ with $0<s\le c$. Reflection in the board's midlines and the symmetry of the tile allow the lowest vertex to be $(s,0)$ relative to its bounding box. The remaining vertices are $(0,c),(c,w),(w,s)$. At abscissa $x$ measured from the left of the box the vertical chord length is

$$
\ell(x)=\frac{\min(x,s,w-x)}{sc},\quad 0\le x\le w.
$$

The sum of untrimmed chords at integer board abscissae is at least $(w-1)/(sc)=2/(1+w)\ge 2/(1+\sqrt2)>24/29$. Indeed, if the first line has relative coordinate $x\in[0,1)$, then for $x\le w-1$ the chords there and at $x+1$ sum to $(w-1)/(sc)$. Otherwise each of $x,s,w-x$ is at least $w-1$. There are at most two lines. A tile cannot reach both end strips because $w\le\sqrt2<b-2\delta$.

If $s\le1/12$, the remaining total is at least $24/25-2\delta>24/29$ since $w\le1+1/12$. For larger $s$, if any chord is shortened, use a half-turn if necessary to put the affected end at the bottom. Its lower endpoint is at height at most $\delta$ relative to the bounding box.

* If $x<s$, its lower height is $(s-x)c/s$. Hence the untrimmed chord is at least $1/c-\delta/c^2\ge1-\delta$. The last inequality follows since $z\mapsto 1/z-\delta/z^2$ decreases for $z\ge 2\delta$.
* If $s\le x\le c$, its length is $1/c\ge1$.
* If $x>c$, its lower height is $(x-s)s/c$. Thus the chord is at least $1/s-\delta/s^2$. The function just used has a single interior maximum, so its minimum over $[1/12,1/\sqrt2]$ occurs at an endpoint. The two values are $3$ and $\sqrt2-1/8$, both greater than one.

This chord alone retains at least $1-2\delta=7/8>24/29$. The claimed covering inequality follows. The deletion lemma now completes the proof of Theorem 1.

## 4. Counting the tiles that can still be tilted

The previous two sections show that when $d=3$ or $4$ every rectangle with $b\ge28$ and $2\le a\le b$ has a removable chain. Once both dimensions are at most 27, keep applying the side-27 restriction for as long as its deficit exceeds $d$. For each $d$, the maximum $ab-d$ among the remaining sizes with $a,b\ge2$ is a bound on the number of tilted tiles. This proves Theorem 2. The same calculation gives further bounds if we start with both sides at most 27.

| $d$ | A largest remaining rectangle | Tilted at most | Upright at least on the side-27 board |
|---:|:---:|---:|---:|
| 1 | All upright | 0 | 728 |
| 2 | All upright | 0 | 727 |
| 3 | 6 × 6 | 33 | 693 |
| 4 | 10 × 11 | 106 | 619 |
| 5 | 16 × 16 | 251 | 473 |
| 6 | 20 × 21 | 414 | 309 |
| 7 | 23 × 24 | 545 | 177 |
| 8 | 25 × 26 | 642 | 79 |
| 9 | 26 × 27 | 693 | 27 |

The one-dimensional cases give zero tilted tiles. This calculation strengthens the last rows of the earlier [contact table](CHAINS.md). The contact table remains useful for crossings and numbers of grid tiles. [LONG.md](LONG.md) gives a separate, dimension-independent bound for up to nine missing tiles. It is intended for large boards.

## 5. One missing tile

By Theorem 1 all tiles are upright. Apart from finitely many edge heights, a horizontal cross section has integral uncovered length. Let $E$ be the set of heights where the length is positive. Define $F$ analogously on the other axis. At $d=1$, both sets have length at most one. Except for a null set, every uncovered point lies in $F\times E$, so both lengths equal one and the uncovered region agrees with this product up to a null set.

If a tile has noninteger left coordinate, almost every horizontal line through its interior is deficient. In fact a length-$a$ interval fully covered by $a$ unit intervals with disjoint interiors is the integer partition. Thus $E$ agrees with that tile's vertical interval up to a null set. A tile with noninteger bottom coordinate would likewise make $F$ a single unit interval. If both types occur, the uncovered region is a unit square up to a null set. On an interior horizontal slice of this gap outside the exceptional null set, the intervals on either side of the gap are filled with unit intervals. Its left endpoint must therefore be integral. Slicing vertically shows that the lower endpoint is integral as well. Every generic slice then has only integer endpoints on its occupied intervals. This contradicts either type of noninteger coordinate.

Consequently, up to swapping axes, all bottom coordinates are integral. The $b$ rows have at most $a$ tiles each. Their total is $ab-1$, so exactly one row has $a-1$ tiles and all others are full integer rows. This proves Theorem 3.

**Grid counts.** At $d=1$ this gives at least $ab-\max(a,b)$ grid tiles, in particular 702 for 728 tiles at side 27. At $d=2$, $E$ and $F$ each have length at most two and are defined as above. Each deficient horizontal slice has at most $a-1$ unit intervals. Integrating bounds the number of tiles with noninteger left coordinate by $2(a-1)$, and similarly for the other coordinate. At least $ab-2-2(a+b-2)$ tiles are on the grid, giving at least 623 for 727 tiles at side 27.

GPT-6.3 Astra (OpenAI) developed these deductions and ran the arithmetic checks under Joost de Winter's direction. The covering measures and their verification have the separate credits in [Changes.md](Changes.md) and [the source notes](rectangle/README.md).

