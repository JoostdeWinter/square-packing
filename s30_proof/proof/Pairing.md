# When the four assignments leave one vacancy in each six-mark row

This is a structural observation about a restricted family. It is separate from the numerical exclusion. Assume thirty disjoint closed unit squares lie strictly inside the open side-six board. Make an assignment of distinct covered marks to the tiles in each of the four rotated copies of the Bentz arrangement. Suppose all four assignments use **every mark on every five-mark row, and exactly five marks on each six-mark row**. Nearest-mark tie conventions will play no role.

Write $d=17/20$, $a=d/2$, and $Y_r=7/8+rd$ for $0\le r\le5$. Superimpose the first arrangement and its half-turn. The six rows of their union each have integer and half-integer abscissae in the open interval $(0,6)$. Their two colours, denoting the two assignments, alternate both along the row and between successive rows. Each row has five assigned integer points and five assigned half-integer points. Each tile pairs its two assigned points of opposite colours. They can come from the same row or from two adjacent rows, since $2d>\sqrt2$.

Let $m$ be the number of tiles whose absolute slope to the nearest axis exceeds $111/680$, and $n$ the number whose absolute tilt $\theta$ satisfies $\cos\theta+\sin\theta>40/29$. Across both the horizontal and the transposed pairings, the **total number of pairs joining different rows is at most**
$$
 2m+2\min(4,n).
$$
In particular at least $30-2m-2\min(4,n)$ tiles contain a horizontal segment of length $1/2$ from adjacent assigned marks and a vertical one from the transposed assignments. When all absolute slopes are at most $111/680$, these segments in each row are forced by that row's single vacancy.

## Crossings between adjacent rows

Any pair in a single row differs in abscissa by $1/2$, since the colours alternate and $3/2>\sqrt2$. Across two adjacent rows the two abscissae have the same parity in half units, so they differ by zero or one.

Suppose they differ by one. In local coordinates put the marks at $(0,0)$ and $(1,d)$. The near-horizontal normal cannot have positive slope. Indeed $\cos\theta+d\sin\theta>1$ for $0<\theta\le\pi/4$ by concavity and the endpoint values. Let the signed slope be $-t$, where $0\le t\le1$. The transverse width requirement gives $d+t\le\sqrt{1+t^2}$, so $t\le(1-d^2)/(2d)=111/680$. In the tile coordinates proportional to $(x-ty,tx+y)$, both $(1/2,0)$ and $(1/2,d)$ lie coordinatewise between the two given marks since $dt<1/2$. Both intermediate marks are therefore also in the tile. Neither can be assigned, since this tile has used its one assignment of each colour and the other tiles are disjoint. Thus this diagonal pair must have integer endpoints and requires the two intermediate half-integer vacancies.

Fix a horizontal cut between rows $r$ and $r+1$. The rows below the cut have equal numbers of assigned marks of the two colours. Consequently the numbers of pairs crossing the cut from each colour below it are equal. Their lower endpoints are all on row $r$. Integer and half-integer lower endpoints are therefore equally numerous among the crossing pairs. Each crossing with half-integer abscissa must be vertical by the preceding argument. It suffices to bound the number of such vertical pairs, and to apply the transposed statement as well.

## A steep tilt and a small box for the centre

A vertical half-integer pair occupies $(0,\pm a)$ in coordinates centred at its midpoint. Its four neighbours $(\pm1/2,\pm a)$ are excluded from the tile. They are either mandatory integer marks of other owners or points on the walls. Reflect as necessary to write the tile coordinates as $(cx+sy,-sx+cy)$, where $c=\cos\theta$, $s=\sin\theta$ and $0\le s\le c$. Denote the centre in these coordinates by $(X,Y)$. The given pair implies $|X|\le1/2-as$ and $|Y|\le1/2-ac$.

The point $(1/2,a)$ has second coordinate $ac-s/2$, of absolute value at most $ac$. It must be excluded in the first coordinate, which is positive. Using the opposite point as well gives
$$
 |X|<A=c/2+as-1/2.
$$
Now $(1/2,-a)$ has first coordinate $c/2-as\ge0$, at distance from $X$ less than $c/2-as+A=c-1/2\le1/2$. Excluding it and its opposite in the second coordinate gives
$$
 |Y|<B=s/2+ac-1/2.
$$
Necessarily $B>0$. Squaring $s/c+d>\sqrt{1+(s/c)^2}$ gives $s/c>111/680$. If the abscissa is $1/2$ or $11/2$, wall clearance also requires $(c+s-1)/2<cA+sB=dcs-(c+s-1)/2$, hence $c+s>23/17$.

## How many times a steep tile can be counted

The offsets for the analogous horizontal pair at half-integer ordinate obey the exchanged bounds $B,A$ in the same tile frame, since quarter turns exchange the two axes. The preceding absolute bounds are unchanged when reflection makes the local slope negative. For a tile counted in both pairings, the two frame components of the difference of the midpoints must therefore each have magnitude below
$$
 A+B=\tfrac{37}{40}(c+s)-1.
$$
In either board coordinate, the distance between the midpoints is the difference in absolute value between a half-integer and one of $1.3,2.15,3,3.85,4.7$. Thus both magnitudes are at least $.2$, and a magnitude above $.2$ is at least $.35$. One frame component is the sum of those magnitudes multiplied by $c,s$ in some order. If either magnitude is at least $.35$, this sum is at least $.2c+.35s$. That would require $.725c+.575s>1$, impossible by Cauchy–Schwarz. If both are $.2$ we obtain $.2(c+s)<37(c+s)/40-1$, giving $c+s>40/29$. The only half-integers at distance $.2$ are $1.5$ and $4.5$, paired with $1.3$ and $4.7$ respectively. This leaves four possible vertical pairs, each belonging to at most one tile.

The count of vertical half-integer pairs and its transposed count thus sum to at most $m+\min(4,n)$. Doubling by colour balance proves the claim. In a row without crossings, the vacancy in half-integer position splits the ordered points into two paths of even length. Matching adjacent marks forces the pairs successively from the ends.
