# Lower bounds for counts through 100

Each claimed value L is an exact terminating decimal. If a placement of n independent unit squares at side L were possible, the sum of their masses would be at least n. All tile boundaries have measure zero, and interiors are disjoint, so that sum cannot exceed the total mass of a nonnegative integrable density. We use a density with total mass strictly below n. The minimum feasible side is attained by compactness of the centers and angles in a bounded board and closedness of containment and interior-disjointness. Thus the exclusion rules out equality as well, proving s(n) > L.

## Replaying a bound

These scripts use the reference archive in `../ref` or `../../ref`. The environment variable `DW1246_ROOT` can point to the extracted archive instead. This directory must contain `quick.cpp`, `replay.py`, `extension.py`, `gridverify.py`, `catalog.csv`, the headers and data they load, and the original `upstream/` subtree. Use Python 3.10+ without optimization and a C++17 compiler with signed 128-bit integer support. The following commands run inside this directory.

```sh
python3 replay_small.py --audit-only
python3 replay_small.py 54 --workers 2
python3 replay_small.py --workers 2
python3 replay_economy.py --audit-only
python3 replay_economy.py --match --workers 2
python3 replay_economy.py --whole --workers 2
```

The audit checks recorded data, input hashes, symmetry, exact mass and receipt structure. Only a geometry run recomputes coverage. One or more counts can be appended as positional arguments. Use `--sanitize` for undefined-behavior checks. Standalone geometry replay builds the original #1246 checker from `quick.cpp`. During discovery some receipts used its optimized variant `integer.cpp`. Both use fixed-point calculations with outward rounding for the pose domain and inward rounding for overlap lower bounds. For each of 84 angle roots the checker must return PASS and an integer mass lower bound of at least 2^48. The reference archive's `ARITHMETIC.md` and the review linked below explain the octagon, clipping, square-root concavity and triangle steps.

## Complete proofs

Each `proofs/N.json` records a full-board result and identifies a file under `witness/`. Its roots are [index, angle refinement depth, nodes, accepted leaves, least lower integer]. Measured times include preparing input and running the checker on a shared machine and can vary considerably across systems. Node counts are provided for planning. Strict improvement is measured against the corresponding #1246 endpoint, except for 28, for which the comparison uses Gold14526's 5.74608 from #1260. Independent external review and checks against later records are separate questions.

A text grid uses the original symmetric tensor-grid format. The header gives the count n, frame numerator V, number of intervals N, denominator S for coordinates and denominator D for densities. The second row gives the N+1 symmetric grid coordinates divided by S. The final row lists nonnegative densities divided by D. Reflect each coordinate index inward, then sort the pair to p ≤ q. Its zero-based table location is p + q(q+1)/2. Each cell's mass equals density times area. The verifier computes their exact total, including any omitted cells.

A gzipped JSON field lists axis-aligned rectangles with orbit masses as exact rationals. Divide each listed mass equally among all eight symmetry images with multiplicity. Contributions from overlapping rectangles add. Each image has constant density on its rectangle. Reflection and transposition give symmetry about the frame center. In both formats the claimed board of side L and the frame of side S₀ share that center. Outside the frame the density is zero. Its entire mass is charged even if the frame extends beyond the board.

Under the eight symmetries one need check only centers in the lower-left quadrant and tilts from zero to 45 degrees. Positive and negative tilts can be exchanged by transposition after reflecting the center. For tilt θ in this range, set h = (cos θ + sin θ)/2. Both reduced center coordinates lie between (S₀ − L)/2 + h and S₀/2. Full-board checks cover that entire domain, using a lower bound on h for each angular interval. Discarding nonnegative mass from cells outside the retained part of the frame is safe.

## Shorter checks

The entries under `strips/` are separate bounds, potentially weaker than the complete proofs. Each uses the identical #1246 field or grid at the earlier side B. Its proof assumes the earlier whole-board coverage result for that specific measure. With the new board and old board concentric, each newly eligible pose must have x or y at most (S₀ − B)/2 + h. Hence two strips plus the old board suffice. The original `extension.domain` computes enclosing boxes using upper and lower bounds on h for each angle range. The two strips are both needed after folding the tilt by symmetry.

A strip receipt has one row per edge and angle root, in the order [edge, index, increment, depth, nodes, leaves, least]. The checker tests side B + increment/10^8. Every row's tested side is at least the claimed L. The containment of smaller concentric boards permits reuse of a stronger check in an individual root. The optional `--match` compares the recorded statistics. The `--whole` option discharges the old coverage premise by checking all eligible poses directly on the expanded board.

## Discovery

For replacement grids the search began with masses from #1246 or from another grid in this search and a mesh periodic under integer translation. It repeatedly solved finite covering linear programs over nonnegative orbit masses, searched for low-mass poses by numerical boundary integration and local minimization, and inserted additional constraints. The mesh search also used finite differences of the active constraints with respect to the side and reflected knot positions. Trust regions kept the grid ordered. Only final rounded coordinates and densities enter the proof. A custom interior-point solver, following work in the parallel search for counts above 100, accelerated discovery.

For the free rectangle searches, one candidate family moves endpoints near integer lines and their reflected images in opposite directions, and adds a small global dilation. New orbit masses are normalized before checking the geometry from scratch. For 28, the initial transformation follows Gold14526's construction, recentering the #1246 field in a 5.745 frame and moving endpoints in [0.997, 1] down by 0.00024 and the corresponding reflected interval up by 0.00024. Subsequent optimized movements, if used, are included in the exported rectangle file. Some searches also solve covering linear programs over individual rectangle masses and use dual pose weights to propose new rectangles near peaks in weighted occupancy. The final witnesses alone specify the proofs. No assertion about a floating-point minimum or LP optimum is required.

## Sources and attribution

* Joost de Winter, [issue 1246](https://github.com/jlevy/squares/issues/1246), [review](https://github.com/jlevy/squares/blob/main/docs/project/reviews/review-2026-12-14-de-winter-1246-220-lower-bounds.md), [pinned archive](https://github.com/JoostdeWinter/square-packing/blob/284c9ff0e939c6b0ef180048f1b8eb0e6d02d604/attachments/SquarePacking-LowerBounds.zip). SHA-256 `33bee8cb8d91aa5c032b39d0514a01fc3aa553f99817270ab8afe078d9291b00`.
* Gold14526, [issue 1260](https://github.com/jlevy/squares/issues/1260), for the 28 comparison and initial endpoint shifts.
* The reference archive's `SOURCES.md`, `notices/`, `upstream/PROVENANCE.md` and `upstream/licenses/` cover the inherited data and checker, including Hiroaki Hosono's measures, David Park's 30-square measure, work by Joost de Winter and Hakan Karakuş, and The Squares Project. The new computational search and verification scripts were prepared with OpenAI ChatGPT and Codex.
