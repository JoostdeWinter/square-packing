# Can twenty unit squares fit below side five?

**A candidate computer-assisted proof · 12 December 2026**

## Claim

Let $s(n)$ be the minimum side of a square containing $n$ unit squares with disjoint interiors, with rotations allowed. The claim is
$$
\boxed{s(20)=5}.
$$

Place five rows of four unit squares on the integer grid for the upper bound. For the lower bound assume a packing in side $S<5$. Scale to side five, then shrink each tile about its center back to unit side. The resulting tiles have positive clearance. It is enough to exclude every such configuration, however small its clearance.

## Strategy

The continuous and discrete parts of the argument serve different purposes. Two sets of 22 points assign each square a pair of labels. A covering check makes the labeling exhaustive. Symmetry and geometric constraints then reduce the possible matchings. Every computation keeps *outer* bounds on possible centers and *inner* bounds on the area a tile certainly occupies. A failed search for a packing could never establish the claim.

| Stage | Count after the stage |
|:---|---:|
| Pairs of subsets of 20 marks from each set | 53,361 |
| Representatives under the eight board symmetries | 6,787 |
| Bijections after compatibility checks | 8,400 |
| Surviving assignments after 32 angle bins | 594 |
| Surviving assignments after 64 angle bins | 88 |
| Surviving assignments after additional geometry | 47 |
| Branches covering these 47 assignments | 62 |
| Unresolved branches after the final checks | **0** |

The key shortcut applies to just five tiles. Choose a chain crossing the board in two adjacent rows. Every change of separating direction consumes projected width. By replacing the sequence of inclinations by a monotone one, we can bound the benefit from those changes. At a shared diagonal, one path can forbid horizontal separation while a second forbids vertical separation. This argument handles independently rotating tiles. Four grid cases use a coupled version with 290 integer certificates. One corner case requires a separate estimate allowing large rotations.

## One concrete obstruction

In the branch whose identifier ends in `7d10633491d52df9`, consider tiles 0 and 2. If their separating normal is closer to horizontal, the five tiles $(0,2,7,12,16)$ give the width contradiction. If it is closer to vertical, use $(2,0,3,1,4)$ with the coordinates interchanged. The other three steps of each path are forced. A tie can use either path. The path test alone closes 24 of the 62 starting branches using their own path choices.

## Scope of verification

This is a research proof for independent review. The calculation uses integer and rational inequalities and includes the programs that perform the case reduction. Correctness still depends on the geometry, rounding rules and their implementation. Repetition with the same code cannot eliminate a shared mistake. The argument does not use a fixed gap below five, a prior exclusion table or an external packing solver.

The companion archive contains the full replay, a faster check of the final analytic steps, and the per-branch records. The following sections give the details needed to inspect each component.

