# Finite square and half-integer rectangle certificates

[Results](../../../results/square-packing.md) · [Paper](../../../papers/how-little-can-half-a-unit-cost.pdf) · [Lean reduction](../../../SquarePacking/Finite/) · [Sources and licences](PROVENANCE.md)

These checks allow independent rotations of all the unit squares. They test a **single tile** against a nonnegative density. If every legal tile has mass at least one, an interior-disjoint packing has at most the total mass in tiles. The density is absolutely continuous, so contact along edges costs no mass. [Measure.lean](../../../SquarePacking/Finite/Measure.lean) proves this counting argument and converts exclusion at a fixed side into a strict lower bound on the minimum side.

## Run the checks

From the repository root use Bash, Python 3.10+ with assertions enabled and a C++17 compiler supporting signed `__int128` and the undefined-behaviour sanitizer. Set `CXX` to select a compiler. The [runner](verify.sh) uses temporary files and needs no network, solver, Lean installation or additional Python packages.

```sh
dir=verification/external/square-packing
bash "$dir/verify.sh" --workers 4
```

The default is two workers. Allow several minutes for the full traversal. To run a subset, use one of the following commands.

| Command | What is checked |
| --- | --- |
| `bash "$dir/verify.sh" finite` | All 15 finite measures, including the six small half-integer boards |
| `bash "$dir/verify.sh" finite --n 37` | Just the exclusion of 37 squares at side 6.5 |
| `bash "$dir/verify.sh" finite --n 37 51 67 85 105 127` | The six cases with $6\le k\le11$ |
| `bash "$dir/verify.sh" half` | The periodic construction for both sides at least 12.5 |
| `bash "$dir/verify.sh" rectangles` | The stronger periodic construction for both sides at least 16.5 and the bound for enlarging a square |

Every run checks the input arithmetic. A failed assertion, unfinished subdivision, nonzero exit or sanitizer error stops the run. For a geometric `PASS`, the minimum printed under `least` must be at least $2^{48}=281474976710656$. Counts of nodes and leaves can vary with the floating-point proposals. Acceptance depends on exact inequalities at every leaf.

## Local and cited inputs

[inputs.txt](inputs.txt) lists `n scaled flag` in order of $n$. The tested or cited side is $L=\mathrm{scaled}/10^8$.

- **1** identifies one of the 15 local measures. [finite.py](finite.py) checks its total mass is below $n$ and the traversal verifies coverage at side $L$, supplying a `BoardCertificate n L`.
- **0** identifies one of the 32 [cited bounds](data/survey.csv) $s(n)\ge L$. The arithmetic uses these bounds as hypotheses. Their original proofs are outside this replay. They are used only in the deduction about beating the grid on $6\le x<10$.

For each $6\le k\le9$, the grid argument on $[k,k+1)$ uses the rows from $k^2+1$ through $(k+1)^2-5$. The last row has $L=k+1$. All earlier rows satisfy $L^2-n>5$, with the smallest value $5.000029026404$ at $n=65$. The six half-integer boards and both periodic constructions are independent of all cited inequalities.

To compare [the Lean table](../../../SquarePacking/Finite/Endpoints.lean) with the Python inputs, run

```sh
set -o pipefail
dir=verification/external/square-packing
python3 "$dir/verify.py" inputs | diff -u "$dir/inputs.txt" -
lake build SquarePacking.Finite.Endpoints
lake env lean --run "$dir/Export.lean" | diff -u "$dir/inputs.txt" -
```

This comparison checks the counts, sides and flags. The geometric traversal and the interpretation of the rational arrays as densities are external to Lean.

## How the traversal works

Each file in [data/finite](data/finite/) begins with `n S total_mass`. A line `x y X Y m` puts uniform mass $m/8$ on each of the eight symmetry images of $[x,X]\times[y,Y]$ in the frame $[0,S]^2$, retaining multiplicities. The side-$L$ board is concentric with this frame. Count the full mass even where the frame extends beyond the board.

1. **Pose domain.** Symmetry puts the tile center in the lower-left quadrant. Transposition and the tile's quarter-turn symmetry give $t=\tan(\theta/2)\in[0,\sqrt{2}-1]$. For a bin with lower endpoint $u$ clipped at zero, both center coordinates lie between $(S-L)/2+h(u)$ and $S/2$, where $h(u)=(1+2u-u^2)/(2+2u^2)$ is the increasing projection half-width.
2. **Angular subdivision.** [geometry.py](geometry.py) starts with 84 closed bins centered at $j/200$ with radius $1/400$. A bin at $a/b$ with radius $1/(2b)$ can be trisected. The change from its nominal angle is at most $1/b$. In nominal tile coordinates $(u,v)$, the octagon given by $|u|+\varepsilon |v|\le1/2$ and its transpose lies in every tile in the bin, where $\varepsilon=\lceil10^7/b\rceil/10^7$.
3. **Mass on a box.** [coverage.cpp](coverage.cpp) credits an entire source rectangle if it is inside this octagon for every center in the box. Such mass stays valid in child bins, and that rectangle leaves the active list. Otherwise, at the four possible center vertices, the checker computes lower bounds from integer convex hulls inside the clipped rectangles.
4. **Mass inside a triangle.** For one source rectangle, take the rounded-down square roots $v_i$ of its masses at the three vertices. Ignore the rectangle if any value is zero. Brunn–Minkowski bounds its contribution at barycentric coordinates $\lambda$ below by $(v^\top\lambda)^2$. The sum over rectangles has matrix $A=\sum vv^\top$. At any trial vector $z$, the affine support gives the lower bound $2\min_i(Az)_i-z^\top Az$. Both triangles for one diagonal must pass. An unresolved box must be split in position or angle.

Coordinates use units of $2^{-30}$, rounded outward for full enclosure and inward for clipping. Densities and masses round down in units of $2^{-32}$ and $2^{-48}$. All credited hull vertices pass integer half-plane tests. Floating point guides pruning, clipping proposals, trial supports and splits. Rejecting extra rectangles only discards nonnegative mass. The integer square root is corrected by exact comparisons. The area times density product, including the factor of two for doubled area, is below $2^{126}$. Matrix entries are bounded by the total mass in lattice units, at most $400\cdot2^{48}$. Supports with denominator $2^{16}$ use signed 128-bit intermediates.

## Periodic constructions

[periodic.py](periodic.py) reads an $N\times N$ corner array followed by $N$ rows of one period of a wall, all in density units of $10^{-10}$. Both arrays are symmetric, the corner by transposition and each wall row by reflection. The central rectangle has unit density. A wall period has mass exactly $T$. Add a supplement of density $b$ to each corner patch of side $R=T+3/2$, counting overlaps additively. If the base corner mass is $C$, the saving against unit density is $4(T^2-C-bR^2)$.

| Field | $N$ | $T$ | $b$ | Exact saving |
| --- | ---: | ---: | ---: | ---: |
| [Mesh 1/8](data/field8.txt) | 42 | 21/4 | 0.0007 | 5.2518716919 |
| [Mesh 1/16](data/field16.txt) | 116 | 29/4 | 0.00056 | 5.7503345627171875 |

[Periodic.lean](../../../SquarePacking/Finite/Periodic.lean) splits tiles into central, corner and one-wall cases. The corner check uses all 84 bins on the final field, keeping only that corner's supplement. A tile in the wall case can be translated by whole periods to have tangential center in $[1,2]$. If its minimum normal coordinate is at least $41/8$ or $113/16$, respectively, density is already at least one. For smaller depths the ordinary checker uses bins 2 through 83, starting at $t=0.0075$.

[wall.cpp](wall.cpp) covers $0\le t\le0.01$ by the horizontal-section argument in the paper. It verifies upright masses at every row boundary. For positive tilt it computes the two cap corrections from exact first moments and bounds the intervening sections by whole periods plus row minima. It bisects boxes in phase, normalized displacement and half-angle tangent with lattice unit $2^{-24}$. The two angular ranges overlap.

The finer field also supplies the envelope for the side increment $1/(84L)$. Maximize over the first 23 normal cells and allow two supplements. An interval of length $\sqrt{2}$ fits in one of length $23/16$. The integral over the latter is affine between mesh crossings, so 23-cell sums suffice. Such a run cannot meet two corners, and three periods realize all interior phases. The exact upper bound is $649050539567/32000000000<20.3$.
