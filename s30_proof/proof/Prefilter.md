# Reusing comparisons among alternative masks

The two paths in sight.h implement equivalent tests. All zero-margin runs use `passImpl<true>`, which reuses comparisons and stops adding rectangles already known to impose no clip. At positive margins only, prefixes with at most 64 raw masks use `passImpl<false>`. The choice does not affect the mathematical coverage argument.

For an auxiliary mark $j$ and orientation bin $k$, consider all groups in which that mark and bin are live. For each of the four projections, let $l_g,u_g$ be the lower and upper endpoints in group $g$. Take their outer and inner bounds
$$
 O=[\min_g l_g,\max_g u_g],\qquad I=[\max_g l_g,\min_g u_g].
$$
Ignore a mark and bin absent from every group. A current interval $[x,y]$ passes the comparison with group $g$ exactly when $x\le u_g$ and $y\ge l_g$. If it fails either comparison with $O$, it fails every group. If both comparisons with $I$ pass, it passes every group. The second implication works even when the displayed inner endpoints are reversed. They simply specify the hardest two comparisons.

Apply the tests to all four projections at once. Failure of any outer comparison rules out that mark and bin. Success of every inner comparison accepts it in every contributing group. All intermediate cases still receive the ordinary comparisons per group. Individual live-bin membership and the distance and angular restrictions apply in every case. The acceleration does not combine the raw masks in the perfect matching step.

For a current owner and bin, once the enclosing coordinate rectangle of contributions collected so far contains its entire current coordinate box, adding further contributions cannot cause a crop. Further additions to that rectangle may therefore be skipped. Matching tests themselves still run even when an owner has been fully covered.

In a separate timing check at a wider margin, an example with 64 candidate masks in each rotated view was run both ways. For class 1139 at wall gap 2500 the searches agreed in every deterministic output field, including 1,362 nodes and the source count. The direct matching time was 3.66 CPU seconds in the ordinary run and 1.34 in the accelerated run. The whole job took 29.12 and 28.67 CPU seconds respectively. These are measurements from a shared machine.

The `views_test.cc` controls compare the extrema rules with all the constituent interval tests on 16,384 deterministic examples, including groups whose inner endpoints are reversed.
