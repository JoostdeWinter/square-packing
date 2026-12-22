# Does the argument for twenty squares hold?

This review and its programs were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. In the text below, "I" and "my" refer to the model.

**Assessment on 14 December 2026.** My assessment is that the computer-assisted argument establishes $s(20)=5$. I found no fatal mathematical or computational error. The strongest evidence is a second route through the finite part of the proof. A different enumeration bounds the required work by 403 assignments. Fresh elimination code excludes each one, starting with the assigned points. The conclusion depends on the soundness of the mathematical rules and their implementations. This review combines source inspection with exact computation. It provides no formal proof-assistant certificate or independent human referee report.

The public [submission and replies](https://github.com/jlevy/squares/issues/1227) identify two inputs.

* The [original proof](https://github.com/JoostdeWinter/square-packing/tree/97eaa74bf7f18730136682ca3f39b1ca7aecb27d/s20_proof) has 62 final branches. The main concern in the [Stage 4 review](https://github.com/jlevy/squares/blob/main/docs/project/reviews/review-2026-12-13-de-winter-1227-s20-optimality.md) was reliance on the submitted C++ for the reductions and enclosing regions.
* The [alternative certificates](https://github.com/JoostdeWinter/square-packing/tree/a01a436750ce728bb87e968eb0d0ee1996b48a68/s20_w1_review) work directly from each of 8,400 assignments. The maintainer agreed that independent verification of coverage and these exclusions could address the mathematical objective. The [case page](https://squaremath.org/cases/20.html) still lists the result as reported, with verified status open.

## Why this proves the desired inequality

An ordinary five-by-four array fits inside side five. Conversely, enlarging a packing in side $S<5$ by $5/S$ and shrinking the enlarged tiles concentrically back to side one places each closed tile strictly inside its enlarged copy. This gives positive distances between tiles and from all walls. No lower bound on those distances is required.

For every orientation a tile must contain a mark of each colour. Choosing any nearest mark of each colour in the tile's own infinity norm therefore selects contained marks. Two tiles cannot select the same mark. A board symmetry takes the pair of selected subsets to a representative and preserves the nearest-mark property, including ties. Let $A$ be all assignments arising in this way from genuine strict packings, $U$ the surviving assignments of the separate coverage run, and $L$ the published list. The argument needs

$$A\subseteq U\subseteq L,\qquad \text{every assignment in }U\text{ is impossible}.$$

The smaller coverage count is compatible with the original census. Two valid exclusion methods may keep different supersets of the assignments made possible by their preliminary tests. In particular a difference between the counts 393, 403 and 414 is no evidence of an omitted packing.

## What was checked

| Check | Result |
|---|---|
| Point covers | The base plus 28 displacements used by the alternate proof pass. Every single-mark deletion control has a counterexample. The same polynomial method also verified all 141 original uses separately, without taking symmetries. |
| Coverage | All 53,361 ordered mask pairs give 6,787 representatives. Five passes keep 138,241, 16,194, 3,522, 1,491 and 403 assignments. The last 403 occur directly in the pinned list across 328 representatives. |
| Necessary exclusions | 360 assignments close by geometry alone, 31 by paths alone, 7 use both, and 5 require the grid or corner arguments. This gives 426 geometric leaves, 57 path leaves and 5 special leaves. |
| Additional exclusions | The same implementation excluded the other 7,997 listed assignments by geometry alone. These rows are redundant once coverage is established. |
| Coupled grid | For the new bounds the four cases have 64, 96, 48 and 81 selections. All 289 combinations pass. The digest of the 76,606 regenerated rows matches the supplied specification. |
| Original terminal records | A separate parser and the new arithmetic checked the 58 path leaves, 290 integer combinations across 76,814 rows, and both corner frames on the original enclosures. |
| Original replay | All 148 manifest entries matched. The computation from the raw marks reproduced both screens, the 47 assignments split into 62 branches, and all final decisions. The final decision table and all 65 enclosure hashes match. All 8,730 deterministic outputs match the reference digests. |

The direct comparison between the two calculations is informative. Among the 403 assignments, 37 ended at the original first screen, 280 at the second, and 86 survived both. This means the new elimination calculation checks hundreds of cases that the submitted C++ had already discarded. I compared the first-screen counts in all 6,787 classes and the complete 594-row and 88-row survivor sets. Their agreement with the comparison labels serves as a consistency check. The new exclusions never use those labels as proof.

### Why the exclusions are safe

**Point coverage.** For a fixed angle the missed centres of a closed tile form an open set inside the open wall-compatible region. In the moving frame each mark covers an axis-aligned square of centres. The polynomial checker encloses what is left after each subtraction. It drops a piece only on a verified separation or absence of area. Finite unions of lines cannot contain a nonempty open set. Substitution of a ratio of two linear functions of $w\ge0$ makes coefficientwise comparisons sufficient on a whole angle interval. The limiting endpoint follows by continuity. The blue result follows by rotation.

**Coverage enumeration.** I reviewed the 517-line coverage program, including symmetry, perfect-matching recursion, outer clipping, projection bounds, chord tests and splitting. Its separate mathematical notes are in coverage-lemmas.md. In particular the perfect matching search tries every unused adjacent blue index for every red index, and a depth limit retains unresolved rows. A line through an axially aligned closed square at distance exactly $1/2$ cuts a segment of length one. In the zero-product case the chord routine checks the distance before skipping division. All entries at a stage are re-read for the next stage. The final membership comparison uses both masks and all twenty blue indices. No label, row count or checksum establishes a geometric exclusion.

**Separating axes.** For a strictly disjoint pair, an edge normal of one tile strictly separates their projections. In an angle bin that normal is a nonnegative combination of its endpoint rays. Let $m$ be the owner's midpoint unit normal. Replacing the owner's half-width by $m\cdot u/2$ gives a lower bound at its true unit normal $u$. In distinct bins the other tile's support is linear over this cone, as neither signed projection changes sign in its interior. At an endpoint the other support has its minimum over the other bin at an endpoint by concavity between sign changes. Thus at least one endpoint inequality is necessary. For equal bins, use the two inscribed disks and the lower bound $m\cdot u$. Minima over source polygons and flooring weaken each test. The new implementation stores three alternatives separately for target ownership, source ownership and equal bins. It includes the last-to-first angular boundary by a quarter turn.

**Rounding and branches.** On a polygon edge with just one allowed endpoint, the portion outside a convex forbidden region starts at the earliest admissible crossing measured from the rejected endpoint. Exact cross multiplication selects this crossing. The hull of all its floor and ceiling corners keeps the rational crossing, including in dimension zero or one. All arithmetic for proof decisions uses signed integers or fractions. For the input grids the direction denominators are at most $2(3840)^2$. Coordinates remain in $[0,5\cdot10^7]$. Dot and cross products, including products of ray numerators, are below $10^{16}$. Large support products, interpolation and crossing comparisons use signed 128-bit temporaries with products below $10^{33}$. A chord radius rounded down may miss an exclusion but cannot create one. Five guaranteed unit chords on one line are impossible by strict clearance. Every gap split therefore has some ordered pair with strictly disjoint intervals. The checker enumerates all pairs still possible. Both coordinate halves include equality, angular refinements retain endpoints, and a conditional angular conclusion restricts only the bins to which its hypothesis applies.

**Five-tile lemma.** The signed transverse terms telescope when the second arm is read from the opposite wall. Each nonzero increment after suffix-minimum clipping lies inside the original increment with the same orientation. Hence the width reduction controls the total variation of the residual slopes. The secant argument uses the upper bounds $A$ and $2A$ on the new and old angle differences. Concavity gives the required lower bound even where the derivative of the angular width becomes small. Centering the transverse coordinates charges at most half the arm spread times that variation. For the monotone sequence the remaining lower bound is nonnegative by $1-c\le F$ and $Y\ge F/2$. For a two-path argument the implementation checks the same unordered switch pair and perpendicular axes. It includes the opposite switch tile when bounding the common normal. It checks the offsets on both sides by direct estimates, guaranteed chords or a perpendicular arm.

**Coupled grid.** Two steps of the written argument deserve particular attention. In B2 an adverse incoming normal with negative local slope has to come from the neighbouring tile. The same edge cannot incur two such charges. Each nonzero incident tile slope has a definite sign in that edge's common frame, and the adverse edge joins opposite signs. The normal belongs to one of the two, so in its owner's frame it cannot be adverse. A zero tile slope costs zero. This justifies taking the maximum of the two directed charges. The checker verifies all 256 tridiagonal pivot tests per enclosure and enumerates every admissible selection of diagonal directions.

In B4 a nonterminal negative contribution is paid by its successor. At an inward successor the bound is at least half the preceding $X$ by monotonicity and $\beta<1/2$. At an outward successor its positive preceding term has coefficient $c_0>1/2$. This works on a shortened arm because suffix clipping is unchanged and the new incoming wall normal is zero. At an actual switch the owner retains the switch slope under clipping. For each integer witness at least one positively weighted inequality is strict. Every combined coefficient is nonpositive, contradicting strict positivity on nonnegative unknowns. The alternate calculation uses one fewer witness because it geometrically excludes the lower half of the split at $y_1=27/8$ for row 1608.

**Corner.** Coordinate transposition swaps tiles 7 and 9 with the stated involution. The original upper offsets for tile 9 are 0.432713 and 0.421100. A common upper bound 0.433 works. In the new calculation they are 0.350054 and 0.3498596. These are bounds from different enclosures. The new boxes allow the simpler transverse-spread test of 0.433 on each perpendicular strip. The original transposed case needs the qualification on tile 2 that the 0.75 tilt cap applies when its offset is below 0.15. For the separate $2,7$ edge the whole boxes do not force a nearly horizontal separator. The proof explicitly treats the large-slope possibility by capping the normal at unit slope after combining the first step and wall. The loss is less than 0.102 when the capped slope is positive, while tile 7 has a surplus at least $0.8(1-0.16)$. The negative case already pays 0.19. In the small-tilt strip estimate the secant lower bound 0.705 exceeds 0.702, the spread needed for the residual estimate. The checker bounds the secant with rational alternating series.

## Differences and limitations

My first implementation used a weaker bound when two distinct bins share an endpoint. This left 12 of the 64 combinations on row 1608 inconclusive. Separating the ownership alternatives as above fixed the discrepancy and recovered the full published row digest. The final checker also rejects truncated records instead of trying additional sweeps at the end of one.

The alternate proof steps are treated as hints. With my rounding and operation order, eight direct sequences gave contradictions before the recorded endpoint. I retained shorter proofs. On row 7064 the supplied 235 steps left a nonempty set in my implementation. Thirteen further valid operations closed it. All nine revised proofs were run again from the marks. Only 1639 and 5330 are among the required 403. The table gives geometric operation counts before and after the adjustment. Some replacement proofs also change the index of the first empty tile. The replacement computations leave the public inputs unchanged.

| One-based row | Supplied | Checked |
|---|---:|---:|
| 1639 | 606 | 565 |
| 2327 | 288 | 267 |
| 2342 | 233 | 231 |
| 4298 | 239 | 231 |
| 4307 | 232 | 224 |
| 4420 | 160 | 156 |
| 5330 | 385 | 382 |
| 6547 | 308 | 262 |
| 7064 | 235 | 248 |

I repeated all 403 necessary eliminations from the marks with the automatic retry disabled, including both revised direct proofs. The repeat agreed on every outcome and reproduced the published grid-row digest. The archived analytical boxes are from that strict run. One preliminary and final enclosure for 2079 differed slightly. Both gave exactly the same 28,718 grid rows and passed all 96 combinations. The coverage run was separate and its final file was compared byte for byte with the input to this repeat.

The original program was available during this review. I read the issue and review, the proof notes, parts of the original implementation, and the separate coverage program. I wrote the alternative elimination, path, grid and corner checks from the specifications without using the author's alternative C++ verifier. I reused the prior coverage implementation and the polynomial cover checker. This is therefore a second implementation of key steps with prior exposure. I would not describe the overall review as clean-room. It supplies evidence for the maintainer to evaluate and does not change SquareMath's status.
