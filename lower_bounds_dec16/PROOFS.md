# Guide to the proofs

## A review path for the integer cases

The 21 additional optima are **94, 115, 138, 163, 219, 250, 283, 318, 355, 394, 435, 478, 523, 570, 619, 670, 723, 778, 835, 894 and 955**. The first eight lie below 325. For each of them \(n=k^2-6\) and \(s(n)=k\).

Suppose a packing exists at a side strictly below \(k\). Dilate just the centers to a board of side \(k\), leaving every tile the same size and orientation. Each center's distances to the walls scale up. Any two tiles had a separating normal along which their centers were separated by at least the sum of their positive half-widths. The separation now exceeds that sum. Thus the enlarged board contains pairwise disjoint **closed** tiles. This step permits line and point charges despite the original boundary-contact convention.

A successful charge scheme pays every tile at least \(T\) and spends less than \(nT\) across the board. No charge can be spent twice on those disjoint tiles. This contradicts the hypothetical packing. A grid with six empty positions shows equality is attainable.

| Proof | Counts | Ingredients |
|---|---|---|
| [exact10](analytical/ninetyfour/README.md) | 94 | Lines, supplementary points and 12-value directional selectors. Each selector fixes a scalar in every projection. Two disjoint closed tiles have a strictly separating projection and cannot both receive the same selector. |
| [exact11](eleven/README.md) | 115 | A line-only measure of total mass 114.999519768 with unit threshold. |
| [exact12-31](analytical/eighteen/README.md) | 138 through 955 on this family | A side-12 seam adjustment, side-13 transfer and a periodic construction checked on local side-15 domains. Includes known 190. |

The side-10 mass is 93.989256576 versus a budget of \(94\times0.99996=93.99624\). The strict surplus in that charge calculation proves exclusion **below** side 10. It does not exclude side 10.

The [line inequalities](analytical/eighteen/proof.md) describe the interpolation and directed rounding used for positive tilts. [Small-case review](audits/low.md) discusses selectors and integer bounds. [The alternative implementations](secondary/README.md) and [the alternate selector proof](analytical/ten/README.md) share inputs and geometric arguments. The second runs therefore test implementation errors within this project.

## How to read an endpoint

The rows in the three top-level ledgers are sorted by count. The expression is \(s(n)\) followed by `relation` and `side`. The latter is an exact decimal. The `gain` field uses full precision. The fields `source` and `border` encode implications, while `proof` selects the witness and checker. The fields `k,d,A` have meaning only for `period/` proofs. They specify the integer part of the source side, signed displacement in witness units, and a join-method code. The verifier decodes these fields and recomputes the exact mass. For other proof families all three fields are zero.

For a target \(n\) put \(j=\lfloor\sqrt n\rfloor\), and let \(t\) be the number of added borders. One extra layer adds \(j+1\) axis-aligned squares along the top and \(j\) along the right, increasing the side by one. Repeating yields \((j+t)^2-j^2\) extra squares. Delete any excess. If the source count \(m\) satisfies
\[
 m\le n+(j+t)^2-j^2,
\]
then a source exclusion at \(L+t\) proves the corresponding exclusion at \(L\). The same construction handles strict and weak bounds by using the corresponding counterhypothesis. Equality claims have a matching grid upper bound. In the strongest ledger 794 rows use their own count, 17 use a positive border and six more use deletion alone. They represent 817 improvements, with shared arguments.

## Matching proof identifiers with the files

* **Area grids.** A nonnegative density of total mass below \(n\) contradicts a packing if every permitted tile has mass at least one. Boundaries have zero area. Compactness of the centers and orientations makes the feasible set closed, so exclusion at a tested endpoint gives a strict bound. Read [the original proof](ref/PROOF.md), [arithmetic](ref/ARITHMETIC.md), and [cache changes](smallgrid/speed/SPEED.md). The geometry programs cover the entire continuum by certified subdivision. Successful numerical samples alone would be insufficient.
* **tiny, tinystrip and gold28.** The [small-board method](smallalt/deliver/METHOD.md) uses witnesses and JSON records under `smallalt/deliver`. The [Gold14526 extension](gold/README.md) checks two additional strips. The suffix `-new` distinguishes a later proof from a pinned, independently timed version of the same count.
* **grid and strip.** The [larger grids](smallhigh/METHOD.md) use `smallhigh/newgrids` or the original de Winter density with a larger board. A conditional strip run checks only the added domain. A whole run tests the entire domain.
* **mid and micro.** The [mesh method](smallgrid/SEARCH.md) uses matching names under `grids` and `receipts` in `smallgrid` or `micro`. For larger boards see [the four-window proof](micro/FULLGRID.md). Some sides exceed the side encoded by the grid filename. An [extra strip](smallhigh/EXTRA.md) keyed to the grid SHA-256 supplies the difference.
* **period.** The inputs are stored once under `large/fields`, `large_end/fields` or `frontier/fam/fields`. Read [periodic construction](large/PERIODIC.md), [overlapping joins](large_end/JOIN.md), [wall cuts](large_end/PADCUT.md), [signed strips](frontier/wedge/SIGNED.md), [phase-dependent joins](frontier/wedge/PHASE_PERIOD.md), [multiple cuts](frontier/wedge/MULTI.md), [full crossings](frontier/polish/NET.md) and [tilt-dependent windows](frontier/strict/ASYMMETRIC.md). The [supplemental audit](audits/period.md) independently checks the geometry of joins and patch choices.
* **half, polish and strict.** These are successive half-integer methods based on [Karakuş's mesh](frontier/periodic/README.md), [modified corners](frontier/polish/README.md) and [the full-crossing proof](frontier/strict/README.md). Only `half` takes preceding coverage as an assumption in the fast route.
* **projection and chord.** See [one-dimensional profiles](single/PROJECTION.md) and [the vertical chord inequality](diced/SLICES.md). Projection and chord weights are checked by their own C++ programs.
* **shifted/75.** The [shortened-board charge proof](analytical/shifted/README.md) gives \(s(75)\ge8.987\). The strongest result at 114 instead uses a strict full-grid check. The shifted proof there supplies a weaker alternative.
* **core.** For the stronger shortened-board proof, read [fractional shifts](analytical/eighteen/fractional.md), [the refitted corner](analytical/eighteen/refit.md) and [reduced central density](audits/kminus.md). A tile reaching the smaller interior square remains wholly inside the original patch by the diameter bound. The density there can be reduced to the charge threshold. This improves 29 strongest entries while reusing the existing geometry. The driver queues all three prerequisite checks.

## Consequences that can be checked as families

The following finite comparisons use \(n\le1000\). Write \(n=k^2+m\), where \(k=\lfloor\sqrt n\rfloor\).

| Assumptions | Conclusion |
|---|---|
| \(6\le k\le31,\ m=1\) | \(s(n)>k+2/k\) |
| \(6\le k\le31,\ m=2\) | \(s(n)>k+3/k\) |
| \(k\ge6,\ 1\le m\le2k-4\) | \(s(n)>k+(m+3)/(2k)\) |
| \(k\ge6,\ 1\le m\le2k-3\) | \(s(n)^2>n+3\) |
| \(k\ge6,\ 7\le m\le2k-5\) | \(s(n)^2>n+4\) |
| \(k\ge9,\ k-8\le m\le2k-5\) | \(s(n)^2>n+9/2\) |

To extend the linear and three-unit area bounds past \(m=2k-5\), use deletion. The exact side-14 check supplies the missing 190. Run `python3 -B series.py` and `python3 -B audits/kminus.py --family` after the strongest replay. The latter checks a further inequality at 765 counts near the next integer side. The optional `python3 -B audits/envelope/check.py --include-small --replay --jobs 4` checks the linear statement alone with a selected subset.

There is also a formula with an analytic extension beyond the finite table. For integer \(k\ge7\) and integer \(-5\le r\le k/5\), the [strip argument](frontier/strict/README.md) gives
\[
 s(k^2+k+r)>k+\frac12+\frac{3r+17}{6k+154}.
\]
At \(r=-5\) the last term is \(1/(3k+77)\). The proof uses the checked local geometry and a mass inequality for all sufficiently large \(k\), with 133 finite comparisons. The file `frontier/strict/band.py` checks the arithmetic. Its `--replay` option also runs the required geometry. The main result counts and gain statistics stop at 1,000.
