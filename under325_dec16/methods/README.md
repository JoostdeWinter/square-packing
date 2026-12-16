# How the six improvements were found

The search drew on the earlier square-packing work for 332, 497 and 592, the public Kaggle coordinate compilation and the per-puzzle score snapshot. Three ideas were particularly useful. Rebuild only the patch where two structures meet. Let a small set of squares change which edges separate them. Refit the entire arrangement before converting it to a rational certificate.

| n | Useful move | Numerical reproduction |
|---:|---|---|
| 127 | Shift the tilted band and rebuild its right end. Give two neighboring squares the same angle temporarily, then release them. | [Band construction](127/README.md) · [Angle step](bridges/README.md) |
| 232 | Exploit the spare space beside a column by turning 43 squares together and lowering six upright squares. | [Turning the block](232/METHOD-232.md) |
| 271 | A 6 × 6 pinwheel core leaves two contacts where an upright square can tilt. Adjust both simultaneously. | [Pinwheel and second improvement](271/Construction.md) |
| 304 | Match the conflicts between a 303-square donor and a 304-square recipient. Exchange 17 for 17 and optimize locally, then globally. | [Exact patch and shorter sketch](304/README.md) |
| 306 | Change which edges separate two squares from their neighbors. The visible change is small, but it frees the limiting contacts. | [Two-angle test](306/Method.md) |
| 308 | Build a 7 × 7 pinwheel with uneven arms. Change the support choices at the end of two arms. | [Pinwheel profiles](308/Construction.md) |

The geometry scripts generate numerical candidates. Some have small residual overlaps. The [refinement replay](../replay/README.md) resumes from saved points on the winning paths. This keeps a reproducible copy of the successful trials even when the shorter geometric recipes settle at slightly different coordinates. The six rational files in [certificates](../certificates/) are authoritative.

## Where to search next

[targets.csv](targets.csv) lists 18 counts below 325 where the supplied 15 December snapshot reduced the prior side by more than 10⁻¹⁰. Its signed gaps are the side in the indicated certificate minus the published Kaggle side, with the initial gap measured from the old project witness. Positive values mean there is room to catch the snapshot. The search was heuristic. The shortlist covers these benchmark gaps only.

At 303 and 295 the snapshot suggests more than 0.005 of room. At 229 a column can slide but a neighbor blocks the motion. For further attempts, change a neighboring group together with that column. At 304 the 17-for-17 transfer succeeded where the unrelated 341-square crop stalled just outside the old bound. This makes equal-size substitutions from adjacent counts a useful move to test for 303 and 305.

## Precision and proof

The local solvers approximate the four separating axes of nearby pairs, then solve bounded quadratic problems that reduce the enclosing side. The identity of the best axis can change during the fit. Where helpful, nearly parallel tiles are temporarily aligned. The final refinement evaluates contact residuals in 360-bit MPFR arithmetic. The certificate conversion uses fractions and adjusts the common scale of the centers to prevent overlap after rounding.

Run the geometric recipes in writable copies of their directories. The tested environment used GNU C++ 14.2 on Linux, CPython 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Clarabel 0.11.1, gmpy2 2.3.2 and PyYAML 6.0.3. Numerical paths can vary across compilers and hardware. The exact offline checks use integer arithmetic and need no compiler.
