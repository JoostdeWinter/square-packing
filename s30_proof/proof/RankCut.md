# A forbidden rectangle from rank widths

The separate [wide-rank proof](rank/RankSpan.md) shows that in any strict side-six packing at least one of the twelve ranks has width greater than $\sqrt2-1$. A rank here consists of five consecutive coordinates from one of the two sorted lists of thirty centre coordinates, with groups starting at indices $0,5,10,15,20,25$. Use $W=414213$ in millionths of a unit, which is strictly smaller than $\sqrt2-1$ in ordinary units.

For each coordinate, sort the lower and upper bounds separately. Each true order statistic is between the corresponding values in these two sorted lists. In particular a rank starting at index $r$ cannot be wider than upper entry $r+4$ minus lower entry $r$. If every one of these differences is at most $W$, exclude the whole state. The code also cuts individual centres as follows.

## Fix one coordinate

Remove tile $i$ and use the 29 sorted lower and upper bounds of the other tiles. For this rank let

- $c,d$ be the lower entries at indices $r-1,r$,
- $a,b$ be the upper entries at indices $r+3,r+4$.

Use a sentinel below the board for $c$ if $r=0$, and one above the board for $b$ if $r=25$. If the removed tile's coordinate is $t$, insert $t$ in each list. The resulting bound on the width of this rank is

$$
 F(t)=\operatorname{clamp}(t,a,b)-\operatorname{clamp}(t,c,d),
 \qquad \operatorname{clamp}(t,u,v)=\min(v,\max(u,t)).
$$

We have $a\ge d$ because each upper order statistic is at least the corresponding lower one and $r+3\ge r$. Hence the minimum of $F$ is $a-d$, attained for $d\le t\le a$. To the left $F=a-\operatorname{clamp}(t,c,d)$, and to the right $F=\operatorname{clamp}(t,a,b)-d$.

If $a-d>W$, no value guarantees narrowness by this test. Otherwise, when $c<a-W$ impose $t\ge a-W$, and when $b>d+W$ impose $t\le d+W$. These give exactly the interval where $F(t)\le W$. Intersect over the six ranks. The code uses the whole board as soon as the unconditioned bounds already prove all six ranks narrow on this axis. In that case the interval is needed only for feasible values of $t$.

## Combine the axes

For each tile take the Cartesian product of its two resulting intervals. A feasible centre in this rectangle would make all twelve rank widths at most $W$, violating the theorem. Remove the open rectangle with the usual four-plane polygon routine, conservatively retaining boundary points. Dimensions, threshold sums and sentinel values fit signed 32-bit integers. All comparisons use unrounded integer centre bounds. A branch closed by this deduction counts in the sweep counter.

The replay uses `rankcut.h` only for rows with mode bit 8388608. The control test checks the interval calculation against explicit sorting after substituting coordinates, including interval endpoints. Its check of the underlying theorem runs the slope-$1/9$ verifier and the moving-rank calculation. The mathematical ingredients are in [ProofNinth.md](slope/ProofNinth.md), [Rays.md](rays/Rays.md), [SharpRays.md](rays/SharpRays.md), [Moving.md](rays/Moving.md) and [RankSpan.md](rank/RankSpan.md).
