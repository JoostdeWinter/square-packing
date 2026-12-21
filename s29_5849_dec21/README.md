# Fast verification of s(29) > 5.849

The package verifies that 29 independently rotated and translated unit squares with disjoint interiors cannot fit in a square of side 5849/1000. Boundary contact is allowed. The six-page paper, `S29-5849-Fast.pdf`, gives the geometry and explains the finite computation.

## Run the whole proof

Extract the ZIP and open a terminal in the extracted directory. Use Python 3.10+ and a C++17 compiler with signed 128-bit integer support, such as GCC or Clang on Linux or WSL.

```sh
python3 -IB verify.py --compare
```

This command compiles the checker once, runs the controls, starts from the mark coordinates, and recomputes all 1,255 cases offline. It uses up to five workers by default. Choose `--jobs 2` or `--jobs 1` to limit CPU use. No package installation, solver, external data, or precomputed search path is needed. The optional `--compare` reads `expected.txt` only after all fresh results have passed. Omit it for a self-contained verification without the recorded output.

A successful run ends with these results and a timing line.

```text
PASS. 1255 EMPTY representatives covering 4960 triples. 5691 nodes. Maximum depth 11
s(29) > 5849/1000.
```

To keep a fresh ledger, add `--out fresh.txt` with a new filename. Each row gives the three unassigned mark indices, the verdict, the node count and maximum depth. Labels start at zero and run left to right from the bottom row up. The root has depth zero. Of the 1,255 cases, 661 closed at the root. The largest tree had 93 nodes. The limits of 301 nodes and depth 60 yield OPEN on exhaustion, which fails verification.

### Measured time

On the same shared Linux host, the previous version took 248.2 seconds and this version took 27.9 seconds with five workers, including compilation and controls. That is a 8.9× speedup. Two workers took 65.7 seconds with the new version. See `replay.txt` for the individual runs and checks.

## Why this is faster

The first mark arrangement and its transpose ensure that one of them hits every tile. After reflection if needed, symmetry reduces the three unused marks to 1,255 representatives. A second enumeration expands the verified cases to all 4,960 triples. The original and fast versions agree on all 1,255 verdicts. The search trees differ.

- The verifier uses 48 nonuniform angular intervals, with shorter intervals near the coordinate axes. It gives the two central rows a 30% weight increase when selecting a split. The two closed children always cover the parent.
- Source projections use both signs of two perpendicular axes in one pass. A bounding box can rule out a direction only if even its best corner cannot meet the lower bound. Endpoint directions of the target are handled separately.
- The verifier batches tests against the marks and can skip small changes. This leaves extra positions in the search. Every applied cut uses unshifted integer inequalities. Empty polygons and complete two-child splits are the only ways to close a case.
- A stack identifies redundant directions. The checker verifies the target-width inequality for every relevant triple of rays at startup and the source inequality at each removal. Section 5 gives the argument. A second full run with this optimization disabled produced an identical ledger.

## Additional checks

```sh
sha256sum -c SHA256SUMS
python3 -IB verify.py --all-rays --compare
python3 -IB audit.py
```

The first command checks the archive contents. The second runs the entire proof without the redundant-direction shortcut. The third uses undefined-behavior checks on a root closure, an intermediate tree and the largest tree, with that shortcut disabled. Use `--sanitize` on the main verifier for a full sanitizer run. The optional `crosscheck/partition.py` requires SymPy and independently checks the planar partition and the wall-polynomial roots.

`python3 -IB verify.py --controls-only` runs the controls. They reject a broken wall inequality, missing coverage and an insufficient search budget. They also exhibit a tile missed by the first mark layout and verify a slightly expanded rational approximation of David Ellsworth’s feasible 28-square construction. A separate input mode with four unused marks checks that the same geometric engine leaves that example open. The rational coordinates themselves prove feasibility.

## Optional second implementation

The comparison uses FFMeat's [pinned 28-square source](https://github.com/FFMeat/packing-28-unit-squares/tree/d0f86062a086592834b87d587424d96d3a505299) at commit `d0f86062a086592834b87d587424d96d3a505299`. The main proof is self-contained. For the optional comparison only, obtain [geometry.cpp](https://raw.githubusercontent.com/FFMeat/packing-28-unit-squares/d0f86062a086592834b87d587424d96d3a505299/proof/geometry.cpp) at that commit, retaining its original line endings, then run

```sh
python3 -IB crosscheck/replay48.py /path/to/geometry.cpp --jobs 2 --compare
```

The script verifies the source digest and makes five text substitutions in a temporary copy. These set the half-board and marker radius, and change four omissions to three. It checks the resulting digest as well. The original source is not redistributed. The 28-label reference record cannot match a 29-label assignment. Its capture and refinement logic stays inactive. Both programs use 48 intervals. They use different angle grids, integer scales and polygon implementations and share the same mathematical reduction.

The comparison requires 1,255 EMPTY results, no captures and coverage of all 4,960 triples. The recorded run visited 7,137 nodes, with a maximum depth of 11. Its ledger columns are the representative index in lexicographic order, status, nodes, maximum depth, captures, sweeps, calls, cuts and killed polygons.

## Sources and scope

- FFMeat, [issue 1357](https://github.com/jlevy/squares/issues/1357) and the [support and polygon method](https://github.com/FFMeat/packing-28-unit-squares/blob/d0f86062a086592834b87d587424d96d3a505299/PROOF.md). The new implementation uses the same mathematical ideas for nearest marks and angular intervals. The paper explains the required lemmas.
- David Ellsworth's [28-square packing](https://squaremath.org/cases/28.html) supplies the positive control. The original coordinates are replaced by a rational approximation with a small expansion of the centers.
- The [T-440 result](https://squaremath.org/cases/29.html) is credited to Joost de Winter after Hosono, Karakus and Park.
- GPT-6.3 Astra developed the two-arrangement reduction, optimized the rational coordinates and produced the proof and replay files in this investigation. External review and registration remain separate.

The PDF source is included. Two runs of `pdflatex S29-5849-Fast.tex` with a standard TeX Live installation rebuild it. Typesetting is optional for verification.
