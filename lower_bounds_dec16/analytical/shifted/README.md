# Lower bounds by directional selectors on shortened boards

These are computer-assisted lower bounds for freely rotated unit squares. They use a shortened central mesh together with the directional selector argument of the [94-square proof](../ninetyfour/README.md). The proofs below establish **non-strict** lower bounds. Any slightly smaller number gives a strict lower bound.

## Reproduction

Run in this directory using Python 3.10 or later and a C++17 compiler supporting signed 128-bit integers.

```sh
python3 -B verify.py
```

Appending a square count selects just that case. The optional flag `--sanitize` adds the undefined-behavior sanitizer. The optional flag `--quick` checks the costs, the symmetries and the input conventions only. A full replay is necessary to verify pose coverage. Verification uses no solver, network or third-party Python module.

| Count | Reference side | Verified lower bound | Line cost bound | Selector cost | Point cost | Threshold per tile | Strict margin |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 75 | 9 | 8.987 | 72,359,181,396 | 2,613,518,688 | 13,044,832 | 999,830,000 | 1,505,084 |
| 114 | 11 | 10.9501 | 110,564,098,124 | 3,396,302,128 | 22,086,808 | 999,900,000 | 6,112,940 |

The last five columns are integers in units of \(10^{-9}\). The margin is the count times the required charge per tile minus the combined cost bound.

## Argument

Write \(k\) for the reference side and let the shortened board have side \(L=k-\delta\). If \(n\) tiles with disjoint interiors fit a smaller board, scale their centers about a corner to the new side \(L\), leaving sizes and orientations unchanged. The tiles still fit. Their closed sets are now pairwise disjoint, since the projected centers separate strictly along every original pairwise separating normal. As in the [94-square proof](../ninetyfour/README.md), each charge can be collected at most once by disjoint closed tiles. If each closed tile collects at least \(T\) and the combined cost bound is less than \(nT\), the hypothesized smaller board is impossible.

### Geometry of the charges

Let \(G=10^9\). The two central intervals of an otherwise regular mesh share the shortening equally. In each coordinate use the knots
\[
 X_i=\frac{i}{10}-\begin{cases}
 0&i<5k,\\
 \delta/2&i=5k,\\
 \delta&i>5k
 \end{cases}
 \qquad (0\le i\le 10k).
\]
In particular \(X_0=0\), \(X_{10k}=L\) and \(X_i+X_{10k-i}=L\).

The input files for each count are in the directory named by its count. All symmetries below are symmetries of the shortened board.

* For each entry \(w_{ij}\) of `lines.txt`, starting at row and column zero, put **linear density** \(10w_{ij}/G\) on \([X_j,X_{j+1}]\times\{X_i\}\). Add the transposed measure. The line cost bound in the table is \(2\sum_{i,j}\lceil 10w_{ij}(X_{j+1}-X_j)\rceil\). We use the exact densities in the coverage test. The ceiling gives an upper bound on the total cost in units of \(1/G\).
* Each row after the count in `selectors.txt` gives a weight followed by twelve scalar entries, all with denominator \(G\). Interpolate them and assign charges exactly as in [the selector definition](../ninetyfour/README.md). Each selector seed is counted with all eight symmetry images. An isometry \(p\mapsto Ap+b\) sends \(q(v)\) to \(q(A^{\mathsf T}v)+b\cdot v\), with the translations computed using \(L\). Two disjoint closed tiles cannot both qualify for the same copy of a selector, since the projected intervals in a strictly separating direction are disjoint.
* The first row of `points.txt` gives the number of seeds and the integer tile threshold. Each subsequent row \(i,j,w\) places a charge of \(w/G\) at \((i/G,j/G)\), with all eight symmetry images counted. Point coordinates here have denominator \(G\). A point charge is credited throughout a center cell if all four corners are within distance \(1/2\) of the point. The full center cell is then within this distance by convexity. Every tile contains its own inscribed disk. The squared-distance check uses signed 128-bit arithmetic.

### Coverage

Use the [line calculation](../eighteen/proof.md) and [selector tests](../ninetyfour/README.md) on the shortened mesh. By the same symmetry argument the center coordinates range from \(1/2\) to \(L/2\), and the slope \(t\) ranges from zero to one. The program partitions the center coordinates at both endpoints and at each \(X_i\pm 1/2\) in the range. Remove duplicates and sort. If \(r\) intervals result in each coordinate, there are \(7r^2\) roots, with tilt endpoints
\[
 0,\ t_0,\ 1/32,\ 1/16,\ 1/8,\ 1/4,\ 1/2,\ 1.
\]

Here \(t_0=1/128\) when \(\delta\ge 1/64\), and \(t_0=1/256\) otherwise. For each coordinate separately, let \([x,y]\) be its center cell and \([a,b]\) the slope interval. Whenever \(b\le 1/16\) and \(b\le y-x\), divide at the moving rails \(x+t/2\) and \(y-t/2\). These stay in the indicated order. The checker verifies that every cell admits this division in the first slope interval. In any other case a single static band suffices. The subdivision, wall clipping and eight interpolation coefficients work as in the line proof. In particular no positivity is inferred at a singular lower slope endpoint. The bounds from an interval beginning at zero are valid for every positive tilt in that interval.

The chord estimates use the actual heights \(X_i\), and the constant-segment decomposition is validated against every elementary interval. Line charges, selector fees and the point correction at a leaf are all certified lower bounds. At zero tilt, approach a tile by positive tilts and move its center inward if necessary. The mass of the limiting closed tile for each finite measure is at least the limsup of the masses of the approximants. The selector conditions are closed as well. This proves the same threshold at zero.

All geometric comparisons use the integer rules and bounds of the two linked proofs. In particular, positions, scalar entries and charges use scale \(G\) and slopes use scale \(2^{24}\). The position range lies in \([0,11]\), the center coordinates in \([0,5.5]\), and transformed selector values have absolute value at most 22, as checked by both programs. Translation terms are bounded by 22. The fixed-knot and interpolated selector bounds of the 94-square proof apply. The line cost ceilings and point-distance products use signed 128-bit intermediates. Python repeats the final accounting with unbounded integers.

## Discovery

The numerical search started from the corresponding integer meshes, ultimately based on Poojan Vachharajani's side-14 data as documented in [the source note](../eighteen/README.md) with the [Apache 2.0 license](../eighteen/Apache-2.0.txt). We reoptimized the line densities and directional fees on the shortened grids, then used residual center cells in an exact check to choose small point supplements. Only the integer weights and the verifier are needed for reproduction. Calculations and new code were prepared with OpenAI ChatGPT and Codex.

## Implementation details

The checker clips the center bands and tests the corresponding chords with a single set of slope parameters. In a child it can subtract selector charges established in ancestors before seeking a line bound. A successful line test then needs no further selectors. Otherwise the program checks additional selector candidates and adds the inherited charge exactly once. The temporary buffer of line coefficients is cleared between boxes and reused only after the current box check has returned. Recursive calls carry selector state separately by depth.

The two log files collect per-count replays with the same C++ source and data as in this directory. Each count is verified independently.
