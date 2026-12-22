# Computer-assisted exclusion of thirty squares below side six

This schedule covers all 2,751 classes. Subject to checking the geometric reductions and program, it proves that a packing in a board of side less than six is impossible. A six-by-six grid holds thirty unit squares, which gives $s(30)=6$. This is an AI-assisted result prepared for independent review. There is no claim of formal verification, uniqueness or priority.

The seven-page **S30-Zero-Margin.pdf** explains the reduction, the roles of the searches and how to reproduce them.

## Reduction

Consider thirty unit squares in a square board of side $L<6$ with pairwise disjoint interiors. Rotations may be chosen separately. Dilate the whole board and its contents by $6/L$. Each enlarged square contains its concentric unit square of the same orientation strictly in its interior. Thus it suffices to exclude pairwise disjoint **closed** unit squares strictly inside a square of side six. The program uses a wall margin of zero millionths throughout. It never assumes a uniform positive lower bound for a gap. Strictness is important for the geometric tests. Touching configurations at exactly six are allowed by the original problem.

The 33 marks from Cover.md are used in each of four copies of the packing related by quarter turns. For every tile, assign a nearest mark in the maximum norm in that tile's local axes. Coverage ensures that the tile contains its chosen mark. Different tiles have distinct marks, leaving three unassigned. The 5,456 raw vacancy triples have 2,751 classes after left-right reflection. An index is zero-based in the increasing list of canonical occupied bit masks, with smaller mask chosen in each reflection pair. Initial.md and initial.py check the outer enclosures of all possible owners.

A direct exclusion of a class forbids it in any one view. For a conditional exclusion, the other three classes are restricted to the prefix ending at this class in **order**. If all four views were in the tested union, take their last member in that single order. A direct search would exclude it unconditionally. A conditional search would exclude it because the remaining three must be in its prefix. This argument allows repeats, ties, different assignments in the four views and both reflected variants. A single conditional result does not in general exclude that class in isolation.

In this release, the first 164 classes of the order are exactly the conditional ones. The verifier checks this and checks that all other classes were excluded unconditionally. One can thus start by eliminating 2,587 classes in every view. The hypothetical four assignments would then all lie in the initial 164. Their latest member has no allowed packing, a contradiction. No uniform positive separation is needed. The 164 initial entries consist of 108 representatives from the family with a vacancy in every six-mark row, and 56 additional representatives. The order can influence the running time but does not restrict which configurations are allowed.

## Search inventory

| Search | Classes | Nodes | Terminal cases | CPU seconds |
| --- | ---: | ---: | ---: | ---: |
| Ordinary | 1,034 | 288,152 | 1,612,514 | 3,884.5 |
| Extra line and projection tests | 1,553 | 787,782 | 3,076,348 | 12,545.1 |
| Conditional on the other views | 164 | 284,576 | 781,860 | 6,678.8 |
| Total | 2,751 | 1,360,510 | 5,470,722 | 23,108.4 |

The totals combine the successful scheduled jobs run during the investigation. The CPU column sums search process time, excluding compilation, controls, separate auxiliary proofs and unsuccessful exploratory attempts. Conditional batches share auxiliary enclosures, making the cost dependent on the ordering. Search counters are collected for comparison and are never inputs to an exclusion. The search budgets can stop work. A stopped tree is never accepted. For the extra solver the recorded node count is also a sufficient budget for a deterministic replay.

## Replay

Extract the archive. From its main directory on a Linux computer with Python 3.10+ and a GNU C++17 compiler supporting signed 128-bit integers, use

    python3 -IB verify.py --audit-only
    python3 -IB verify.py --smoke
    python3 -IB verify.py --jobs 4 --out reproduced.csv

The first command checks the hashes, the mask enumeration, the disjoint schedules, the list of missing masks and the internal consistency of the tree counts. The second runs the computational controls and a few representative jobs. The third reruns all scheduled trees starting at the checked initial polygons, on four workers in this example. Choose a new output file. The job comparison ignores only CPU time and peak resident memory. A nonzero exit indicates failure. FULL PASS requires all 2,751 recomputed trees. The reference totals and a subset run cannot give that message. A clean replay and source audit are recommended before citing a result. There are no downloads or external optimization libraries.

The options --classes followed by a list of indices, --scalar, --portable and --ubsan allow shorter rechecks and additional tests. A selected conditional class can trigger replay of a complete batch. A changed heuristic or platform can produce a different tree. The verifier treats discrepancies as errors.

## Files and proof rules

1. **Cover.md**, **Initial.md**, **background/PROOF.md**, **Chain.md** and **Fast.md** give the marked-point reduction, outward rounding, separating-axis tests, chain bounds and branch logic. The checker uses one set of possible orientations for each tile across all its pair constraints. Both search meshes conservatively regroup the uniform 64-bin table.
2. **schedule.csv** and **reference.csv** correspond to driver.cc and plus.cc. **extra.csv** and **extra-reference.csv** use direct.cc, including the headers named in that file. **Directions.md** and **Bands.md** explain the stronger width estimates, separating-axis alternatives and integer-point scan used for those cases. The new headers are choice.h, axis.h, deepmark.h and hall.h. Control tests are in control.cc. Search mode bit 8388608 requires the additional rank proof.
3. **FourViews.md**, **Prefilter.md** and **Profiles.md** explain the conditional matching tests and width bounds. The source is sight-rank.cc with sight.cc, sight.h, affast.h, picks.h and rankcut.h. The input and outputs are views-rank.csv, views-rank-reference.csv and views-rank-batches.txt. The three analogous files without the rank suffix contain no cases. **Pairing.md** discusses a restricted family separately and is not required by the verifier.
4. **RankCut.md** describes an additional rejection rule on sorted coordinate groups of five. The supporting slope and rank proofs under **slope** and **rank** are rerun before the additional test is used. Branching and lookahead can use numerical choices. All geometric contradictions and enclosures are checked by integer inequalities.
5. The sources build on earlier work by Joost de Winter, wlo2, Wolfram Bentz and others. See **background/SOURCES.md**, **LICENSE** and **data/LICENSE** for details. The archive contains its own copy of the input file. No results of a previous proof have to be assumed.

The zero-margin jobs use only the width threshold 414213 in rankcut.h, invoked for the 164 conditional classes. The stronger 480000 estimate investigated separately is unnecessary. The file remaining.csv has only a header.

These are AI-assisted mathematical materials for review. The calculation does not rely on the separate strip and rectangle research.

## Second grouping of the conditional searches

The optional review.py script is separate from verify.py. It reconstructs the mark list by rows in units of 1/40, reflects triples by their geometric coordinates, and enumerates the assignment classes. It checks the schedules, counts the raw triples in each of the three parts, checks that the 164 conditional classes come first and that the first 108 have one vacancy on each six-mark row, and recomputes the terminal-count identities.

The same 164 conditional searches were repeated with a fresh build of sight-rank.cc and 11 batches. The order of the classes in **order** and the mathematical restrictions on each class are unchanged. The grouping changes only reuse of the auxiliary root polygons. The alternative run used a budget of 30,000 nodes per class. These jobs had already closed on smaller budgets. All branch counts, terminal reasons, depths and fine checks agree with the first run. The file names in **second/** identify batches. Each line is a solver result in the column order given by HEAD at the beginning of review.py.

    python3 -IB review.py
    python3 -IB review.py --rerun --jobs 4

The first command compares the two sets of recorded counts. The second additionally rebuilds the conditional solver and reruns the second grouping. CPU times and peak memory are ignored. The source-visit counter includes the work of generating auxiliary domains, so it can differ between the two groupings. The rerun checks this counter against the second grouping's own records. A successful rerun covers only the conditional searches. The main command remains **python3 -IB verify.py --jobs 4**. That command checks the prerequisites and covers all three types of searches. It uses the original grouping and requires its own source-visit counts to match.

The second grouping used about 5,584.2 CPU seconds in the recorded runs. The comparison tests reproducibility of the same solver with changed work sharing. It cannot detect a geometric or implementation error common to both runs.
