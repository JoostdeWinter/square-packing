# Matching a packing to three other orientations of the board

## One order for all classes

A packing on a board of side strictly less than six would give strictly separated closed unit tiles with positive wall clearance in the side-six board, by enlarging it and replacing the enlarged tiles by concentric unit tiles. There are one million ticks per unit. The calculation uses no fixed positive lower bound on any gap.
 
Write $U=6{,}000{,}000$, $R(x,y)=(U-y,x)$ and $S(x,y)=(U-x,y)$. For each of the four quarter-turn copies of the packing, assign each tile a nearest mark in its own frame. Ties may be resolved arbitrarily. The covering lemma and disjointness give thirty distinct assigned marks per copy. Since the set of all 33 marks is invariant under $S$, the reflection of a mask of thirty assigned marks gives the same class. The ordinary enumeration has 2,751 classes.

Use the same permutation in `order` for the whole proof. Among the four assigned classes, choose a copy whose class is last in this permutation. Reflection of this copy to the canonical mask, including an optional axial-owner cut on a reflection-fixed mask, is still possible. The identity $R^jS=SR^{-j}$ permutes and reflects the three other copies, carrying their assignments to admissible assignments. Their classes still lie in the prefix ending at the chosen class.

Suppose all four classes are in the union of the tested direct and conditional sets. If any direct class occurs, its own exclusion already gives a contradiction. Otherwise all four belong to the conditional set. Whichever of them comes last would have all three other copies in its prefix, which the corresponding conditional exclusion forbids. The prefix can include untested classes. A conditional exclusion alone has only this latter meaning. Earlier entries in the order do not need to be solved before running a later job. No CPU timing is used as a geometric claim.

## Auxiliary states

For each raw mask of the prefix, including both reflections when distinct, start from the verified initial polygons with the current wall margin and perform the occupied-mark test and ordinary propagation. No reflection cut is applied to an auxiliary state. A mask giving a contradiction can be dropped. A surviving tile has an outer polygon for each surviving angular bin. Label alternative copy $j$ as $R^{-j}P$ for the current packing $P$. The alternative owners are transformed into the current frame by $R$, $R^2$ and $R^3$ respectively. A quarter turn preserves a tile's orientation modulo a right angle, so the same closed angular bin may be chosen throughout, including at a bin endpoint.

Record integer endpoints of four projection intervals for $x,y,x+y,x-y$. Rotation sends these four expressions to $U-y,x,U+(x-y),U-(x+y)$. The code also supports enclosing unreflected states in groups by taking the smallest enclosing interval of each projection across the contributing masks for each mark and bin. This only enlarges domains. The jobs with at most 1,024 raw masks use one mask per group.

The process can retain the unrotated root enclosures for reuse on later jobs. A batch changes only the class being checked and keeps the geometry, wall margin, search parameters and ordering fixed. New prefix entries are prepared as needed. The stored mask at every reused ordinal is checked against the current prefix. Search nodes have no access to the results or descendants of earlier searches.

## Filtering edges

Compare a current owner with a possible auxiliary owner. Both assigned marks must lie in the same closed unit square, hence their distance cannot exceed its diagonal. With $D=10^6$ and mark difference $z$, two further necessary inequalities are
$$
 |u(\theta)\cdot z|\le D,\qquad |\det(u(\theta),z)|\le D,
 \qquad u(\theta)=(\cos\theta,\sin\theta).
$$
If the same signed component exceeds $D$ strictly at both endpoints, the entire bin can be discarded for that edge. Indeed, between angles $\alpha<\beta$ the unit normal is a nonnegative linear combination of the endpoint normals with coefficients $\sin(\beta-\theta)/\sin(\beta-\alpha)$ and $\sin(\theta-\alpha)/\sin(\beta-\alpha)$. Their sum is at least one by the triangle inequality. The same coefficients apply to every signed component. The program tests the endpoints using the exact rational frame for $t=\tan(\theta/2)$. The integer products have magnitude below $2\cdot10^{12}$.

For each possible raw mask of this view, construct a bipartite graph between thirty current owners and thirty alternative owners. An edge needs at least one bin satisfying the preceding restrictions in which both domains are live and all four projection intervals overlap inclusively. A true packing supplies a perfect matching of owners. An augmenting-path search finds such a matching or discards the mask. Given one matching, direct each matched right-hand vertex to all right-hand choices of its owner. An edge can occur in a perfect matching precisely when it closes a directed cycle, including a loop. A cycle rotates the matched partners. Conversely two matchings differ by disjoint alternating cycles. Transitive closure computes the set of all such edges.

For larger prefixes a second implementation avoids redundant comparisons. The two paths are shown equivalent in [Prefilter.md](Prefilter.md).

## Intersections without inward rounding

For an edge and bin passing these checks, intersect the two intervals for each projection separately. Write the resulting four intervals as $[X,u],[Y,v],[P,p],[Q,q]$ in the order above. Any point they contain must also satisfy
$$
\begin{aligned}
 \max(X,P-v,Q+Y,(P+Q)/2)&\le x\le\min(u,p-Y,q+v,(p+q)/2),\\
 \max(Y,P-u,X-q,(P-q)/2)&\le y\le\min(v,p-X,u-Q,(p-Q)/2).
\end{aligned}
$$
These follow directly by adding or subtracting the defining bounds. Half-sums in the lower bounds use integer division by two. With a nonnegative numerator this rounds down. A negative numerator cannot increase the maximum above $X$ or $Y$, which are nonnegative. Upper half-sums use integer division after adding one. This rounds upward for nonnegative numerators, the only possible case at a feasible point since $x,y\ge0$. Every sum here fits in a signed 32-bit integer. In particular a centre at a half-tick survives.

For each current owner and bin collect these rectangles across all surviving edges and all surviving raw masks of this one view. Their enclosing rectangle contains every admissible centre. If the collection is empty the bin is impossible. Otherwise intersect the current polygon with the enclosing rectangle by the existing outward crop routine. The three views impose successive necessary restrictions. The solver repeats matching at the root and visits even depths. A child receives the parent's remaining masks. Sibling deletions are separate. Skipping small changes when scheduling further propagation can only omit deductions.

The slope propagation from `Profiles.md` is used with one algebraic simplification in `affast.h`. In the incoming transition of `ray`, for fixed incoming and outgoing knots the only angular-bin dependence is through the corrected transverse coordinate. Use its minimum over bins if the knot change is positive and its maximum if negative. At zero change the term vanishes. Computing these two extrema once gives precisely the same minimum as the nested bin and knot loops.

## Controls

`views_test.cc` checks the matching code on all 65,536 four-by-four graphs embedded in thirty-by-thirty problems, and by deleting proposed edge endpoints in larger examples. It checks rotation on 4,096 point sets and retains 32,768 rational intersections through the tightened bounds, including an intersection at half a tick. For every angular deletion on a close pair of marks it independently minimizes a signed quadratic on the bin, testing endpoints and any interior minimum. This quadratic is the signed component minus $D$, multiplied by $1+t^2$. The separate `profile_control.cc` exercises the slope bounds on the supplied rational 29-tile example and other checks. These tests complement the mathematical arguments.

## Additional batches

The entries in `views-rank.csv` use the same class permutation. Each batch specified in `views-rank-batches.txt` starts with an empty root cache. Only entries with mode bit 8388608 use the extra necessary condition described in [RankCut.md](RankCut.md). That build of the solver is `sight-rank.cc`. At search depths of at least three, before the ordinary arm check, it removes centres that would force all twelve ranks to be too narrow. The three auxiliary enclosures receive the ordinary root propagation used for the other jobs. Their computation uses no rank-width hypothesis. The separate `rank_control.cc` checks the interval calculation against explicit sorting after substituting coordinates. The replay also runs the underlying slope and rank-width controls.

### Choosing a bisection

The optional mode bit 16777216 in the rank build selects a coordinate by a short lookahead. For depths of at least twelve, the code in `picks.h` tries at most six bisections on a scratch layer. It favours a coordinate whose two children contract many widths or angle sets after a short propagation. The scoring does not serve as a proof. It can select any candidate. The temporary changes are discarded and the counters used for terminal accounting are restored. The source-visit count includes trial work.

The actual search then makes a fresh pair of children of the unchanged parent and checks both. The tests use the two inclusive half-planes through the selected coordinate midpoint, covering the whole parent with possible overlap at their common boundary. The scratch layer is number 92, separate from the search depths through 88 and the auxiliary root at 90. Tile edits there use the same copy-on-write and versioned cache rules as descendants. Any cache item from a discarded tile requires its matching tile version before reuse.
