# Proof review for the integer sides 10 and 11

The two certificates support **\(s(94)=10\)** and **\(s(115)=11\)**. This is a source-level review within the same research session. It includes an additional exact check of every axis-parallel position and a review of both tilted implementations and their recorded outputs. External review remains desirable.

## Reproduce the claims

Run these commands from the archive root with assertions enabled and a C++17 compiler supporting signed 128-bit integers.

```sh
python3 -B verify.py --replay best --case 94 115 --verbose
python3 -B audits/axes.py
```

The first command rebuilds both primary proofs in full. The second independently checks the axis-parallel poses using Python integer arithmetic alone. All three result tables use the same two direct certificates. Neither integer result needs a previous geometric exclusion, a border transfer or an assumption about a numerical optimizer. Running the main driver without `--replay` omits the positive-tilt proof.

| Count | Prior threshold | Total charge | Required per tile | Unspent margin \(nT-C\) |
|---:|---:|---:|---:|---:|
| 94 | 9.97325 | 93.989256576 | 0.99996 | 0.006983424 |
| 115 | 10.978227 | 114.999519768 | 1 | 0.000480232 |

The primary proof files are [94 squares](../analytical/ninetyfour/README.md), [115 squares](../eleven/README.md) and the [shared line inequalities](../analytical/eighteen/proof.md).

## Conditions that matter for validity

- **Boundary contact.** Lines, points and directional charges can be counted twice at a shared boundary. Starting from any hypothetical packing at side \(L<k\), dilate the centers by \(k/L\) about one corner while retaining the original tile sizes and orientations. Distances from each center to all four walls increase. For every tile pair the distance between projections of centers on a separating normal increases strictly, while the projected half-widths stay fixed. The resulting closed tiles have disjoint projected intervals on that normal. This justifies spending each charge at most once. The regular \(k\times k\) grid with six cells removed provides the matching upper bound.
- **Directional charges at 94.** The 1,116 selector seeds need no common projected point. Each supplies one fixed scalar per direction. Two strictly separated tiles cannot both contain the scalar for their separating normal. The direction lists and their negatives cover both sectors including the two diagonals. All eight images of each seed enter the cost, even if images coincide. Signed axis permutations map knots to knots and linear interpolation commutes with the affine action on the scalars.
- **All directions.** For a fixed tilt \(t\), both support functions are piecewise linear in the direction parameter \(z\), with the only possible internal break at \(z=t\). At a fixed knot the half-width as a function of tilt has the form \((A+Bt)/(2\sqrt{1+t^2})\) on each smooth piece with \(A\ge0\). The derivative has the sign of \(B-At\). Its minimum width therefore occurs at an endpoint or at the break. In `cover.cpp`, `Quick` checks the knots over the enclosing center rectangle. `Rail` uses the common smaller half-width \(\sqrt{1+a^2}/2\), rounded down for the tilt interval \([a,b]\). At the two tilt endpoints and every intervening knot this common width suffices. Linear interpolation then covers the moving direction \(z=t\). The candidate filters only discard possible fees. Inherited fees cannot reappear on the pending list.
- **Line bounds.** Both primary programs reconstruct the tenth-segment masses from nonnegative intervals. Their horizontal and vertical chord estimates use the same index order for the eight corners of each pose box. The sign reversal on interchanging axes is necessary and present. The term with a negative reciprocal coefficient takes a secant at positive tilt and is omitted on boxes touching zero tilt. The other reciprocal terms use supporting tangents. The signed contributions selected by the greedy loop use one common subset at all eight corners. Omitting any other segment is safe because its true contribution is nonnegative.
- **Arithmetic and coverage.** The programs correct square-root estimates by integer comparisons. Position and mass scales are \(10^9\), and the primary tilt denominator is \(2^{24}\). At 94 the largest absolute interpolated selector numerator is bounded by \(22\cdot10^9\cdot13\cdot2^{24}<2^{63}\). Products for the knot radius and signed line costs use 128-bit intermediates. Both halves of each subdivision share the same cut. The small-tilt wall clipping follows the decreasing bound on \((R(t)-1/2)/t\) in the shared proof. An unresolved root makes the driver fail.

## Direct axis check

[axes.py](axes.py) divides the lower-left center domain into tenth-cells. Each family of ten lines guaranteed to cross the square throughout a cell has total charge affine in its tangential center coordinate. A boundary line present only at a cell edge can be omitted. For a selector at zero tilt the support inequalities need only the knots, since zero is itself a knot. For each normal \((a,b)\), a center \((x,y)\) qualifies when

\[
 |ax+by-q(a,b)|\le (|a|+|b|)/2 .
\]

The script applies the eight isometries to the center inequalities directly. Point charges require just the two coordinate inequalities. A fee is credited only when all its inequalities hold throughout a closed rectangle. The script bisects if the guaranteed sum is too small. Its run took about 0.7 CPU seconds.

| Count | Initial cells | Rectangles visited | Greatest depth | Smallest certified charge |
|---:|---:|---:|---:|---:|
| 94 | 2,025 | 3,567 | 13 | 0.999961689375 |
| 115 | 2,500 | 2,500 | 0 | 1.000444416 |

## Tilted replay comparisons

| Count | Primary roots | Primary nodes | Alternative roots | Alternative nodes |
|---:|---:|---:|---:|---:|
| 94 | 10,125 | 3,417,408 | 12,150 | 4,291,502 |
| 115 | 12,500 | 1,381,791 | 15,000 | 1,841,222 |

The [alternative at 94](../analytical/ten/README.md) uses a common piecewise linear lower envelope for the directional widths. The [alternative at 115](../secondary/README.md) is part of the multi-board check. Both use six slope bins, a tilt denominator of ten million, a stack decomposition of line weights and different shallow chord estimates. These computations cross-check a shared mathematical argument and common inputs. The primary scripts also support `--sanitize` when invoked directly. The axis script on its own makes no claim about tilted tiles.
