# Grid checks for counts 101 through 324

All sides in the JSON records are exact terminating decimals. Here a strict lower endpoint means that even at that side there is no packing of the stated number of freely oriented unit squares with disjoint interiors. The feasible set is closed on bounded intervals of side length, by compactness of the tile poses. An exclusion at the endpoint therefore gives a strict bound.

The starting point is Joost de Winter's [issue 1246](https://github.com/jlevy/squares/issues/1246), [reviewed on 15 December 2026](https://github.com/jlevy/squares/blob/main/docs/project/reviews/review-2026-12-14-de-winter-1246-220-lower-bounds.md). The reference archive is [SquarePacking-LowerBounds.zip](https://github.com/JoostdeWinter/square-packing/blob/284c9ff0e939c6b0ef180048f1b8eb0e6d02d604/attachments/SquarePacking-LowerBounds.zip), SHA-256 `33bee8cb8d91aa5c032b39d0514a01fc3aa553f99817270ab8afe078d9291b00`. Its source, arithmetic notes and attributions apply to the underlying checker. The new Python scripts and density refinements were produced with OpenAI ChatGPT and Codex. These results have not undergone independent external review.

## Replay

Set `DW1246_ROOT` to the extracted directory containing `quick.cpp`, `replay.py` and `grids/`. The default is `upstream/` beside this script. Use Python 3.10 or later with assertions enabled and a C++17 compiler with signed 128-bit integer support. The following commands run inside this directory.

```sh
python3 verify_high.py --audit --source all
python3 verify_high.py --case 216 --workers 2 --whole
python3 verify_high.py --workers 2 --whole
```

The standard build uses the original `quick.cpp`. If an optimized source is bundled, set `DW1246_FAST_SOURCE` to its path to compile that checker instead. Use `--match` with that build to compare its traversal statistics against the standard build.

The audit checks identities, exact density integrals and receipt completeness. Only the geometry runs recompute coverage. An optional `--match` compares the original node and leaf counts and least accepted lower integer when the same domains are used. The `--sanitize` flag builds the checker with undefined-behaviour diagnostics. Use `--source strip` for the rapid boundary refinements alone, `--source grid` for replacement grids alone or `--source all` for both. The default chooses the replacement grid when present. Supplying `--case 112` invokes the certificate for 111, because deleting one square preserves a hypothetical packing at the same side.

## The common inequality

A nonnegative piecewise constant density of total mass less than the target count cannot give mass at least one to each tile of a packing. Interiors are disjoint, and the tile boundaries have zero area. For each file, `gridverify.load` checks the reflected mesh, expands the triangular table of orbit densities and computes the exact total using integer products. Reflection in either midline and transposition preserve the density, so the geometry only needs centres in the lower-left quadrant and orientations from zero to 45 degrees. The reference `quick.cpp` uses directed rounding, an inner octagon for each angle interval, and exact integer tests on a subdivision of centre and angle space. See the reference archive's `ARITHMETIC.md` for its proof. We require every relevant angle root to pass with least accepted integer at least 2^48.

## Existing grid on an expanded board

Files in `receipts/` use the corresponding #1246 grid unchanged. Keep both boards concentric. Write L for the old side and δ for the positive increase. For a fixed angle let h be the horizontal and vertical half-extent of a unit tile. The new allowed centre coordinates in the lower-left quadrant lie in [h − δ/2, L/2]. Poses with both coordinates at least h already belong to the old board. Every other admissible centre satisfies either x ≤ h or y ≤ h, so the union of two closed strips covers all additional poses. The strips are enclosed by rounding the lower and upper bounds on h outwards as in the reference `extension.domain`. For speed the script caches the angle-only integer products and computes the lower endpoint as a single floor after subtracting the shift in lattice units. During strip checks, it drops nonnegative terms more than 3/2 from the relevant old edge. The exact mass test still includes every term. Both strips are necessary after reducing the angle by symmetry.

A strip record stores [edge, root, u, depth, nodes, leaves, least]. The extension checked in that bin is u / 100000000 and is at least the claimed increment. Containment of the smaller domain in the larger one justifies this choice. The default strip check assumes the old complete coverage lemma for the identical grid. The `--whole` option discharges that premise by checking all centres, including the old region, in one complete traversal of the larger board. It needs no prior coverage result.

## Replacement grids

Each `newgrids/N.txt` is a new rational density in the original tensor-grid format. Each `newgrids/N.json` identifies the predecessor and the new witness by SHA-256. These proofs always traverse all 84 roots on the entire new board. Their records use “full” as the edge and zero for the unused strip increment.

The search first moved the periodic mesh cuts with the fractional part of the desired side while preserving reflection symmetry and keeping narrow intervals near the integer and reflected integer lines. The old masses of the symmetry orbits supplied a starting vector. A numerical optimizer repeatedly sought tile poses of small mass using the piecewise-linear boundary integrals of the field and the derivatives obtained by moving the tile edges. For the selected poses, tile masses depend linearly on orbit masses. We projected the original mass vector in a weighted Euclidean norm onto the approximate constraints, with fixed total mass, nonnegative entries and a margin above unit tile mass. The dual variables were updated by L-BFGS-B and new low-mass poses added in successive rounds.

For the proof the cuts were rounded symmetrically in units of 10^-9 and the densities rounded down in units of 10^-10 after normalization. The final integer witness is what is checked. No numerical optimization, random sampling, derivative bound or prior coverage assumption enters a replacement-grid proof.

For witnesses tagged `"method":"mesh"`, the search used the companion regularized linear-programming method from the 101–200 range. It widened selected narrow intervals, inserted an additional family of periodically repeated symmetric breakpoints and split the old masses among the new cells. A primal-dual interior-point solver minimized total mass with a quadratic penalty on departures from the seed masses. The active set of cells and tile positions changed through successive rounds of local minimization. A derivative estimate based on the constraint multipliers guided changes in side length. Tiny densities below the reference checker's representable range were dropped before the full replay.

For mesh modes beginning with `move_`, the search also varied the periodic breakpoints. Paired motions preserved reflection symmetry. The solver sampled changes of the Lagrangian in these directions and adjusted the positions within the available distance to adjacent cuts. This procedure follows the shape search in the 101–200 range. In some trials a failed geometric check supplied a neighbourhood of poses for a new round of optimization. Each changed witness required a fresh proof of all 84 roots.

## Cost information

The optional `costs.csv` lists individual successful traversals. The `strip` rows cover the two additional strips, conditional on the corresponding #1246 grid lemmas. Every `grid` row covers a complete board. CPU seconds combine user and system time of the verification driver and checker processes, without compilation, on this run. They are approximate scheduling information. Runtime varies by machine. The integer counts identify the traversal and are independent of these timings. Faster proofs with smaller gains may coexist with stronger endpoints in other parts of the handoff.
