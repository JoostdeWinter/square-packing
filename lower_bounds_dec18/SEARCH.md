# How the line weights were found

The numerical search is optional background. To check a result, use the supplied integer array and the replay programs. The search uses inexact arithmetic and makes no claim of optimality for the measure.

## One tile at a time

Choose a mesh on the board and put a variable on each horizontal segment together with its reflected and transposed copies. For a fixed placement $Q$ of a single tile, compute the length of intersection with every segment. If a group has been scaled to unit cost, write $A_{Qi}$ for its contribution to $Q$ at that cost. For a finite collection $S$ of placements, solve the problem

$$
\min \sum_i x_i,\qquad
x_i\ge0,\qquad
\sum_i A_{Qi}x_i\ge1\quad (Q\in S).
$$

A value below $n$ is encouraging. It says nothing yet about moves or rotations omitted from $S$.

For speed we kept a subset of the variables and added new ones when their prices in the dual solution looked favorable. We also added a diagonal quadratic penalty on changes from the preceding array. This made it easier to keep masses near one on a changing set of constraints. We then varied the position and angle of the tile to look for small payments and put the problematic placements back into the optimization. The tests included poses sampled near previous minima, centers close to the wall and orientations very near zero.

At a small positive angle, translating a center by a distance comparable with the slope can change how much of a nearly parallel edge overlaps a charged grid line. We specifically searched for those changes. The affine center bands in the checker address the same behavior using rigorous inequalities.

## Four integer boards

* **317 tiles.** A grid with ten intervals per unit was enough after refining the charge at low-payment poses. The released integer table has a margin of 475,264.
* **282 tiles.** In a late search pass two initial regions remained undecided. We increased the integer weight at row 35, column 15, using zero-based indices, and at the three reflected entries by 105,000 each. The vertical copies are implicit. We adjusted the threshold and tested every region again.
* **249 tiles.** We used twelve intervals per unit and fed the unresolved positions from a full-domain trial back into the search.
* **218 tiles.** We raised the resolution to fourteen intervals per unit. Four successive arrays left 7, 8, 7 and 5 initial regions undecided in a diagnostic run. The difficult placements changed as the weights changed. For each fixed tile its charge depends linearly on the weights. We therefore averaged the four real-valued arrays, rounded down to the integer grid, recomputed the budget and started a new traversal. All 67,228 initial regions passed.

A trial that stops undecided has no evidentiary role. Even in the last case the averaging is only a way of proposing a new array. It is the coverage check on that array that proves the result.
