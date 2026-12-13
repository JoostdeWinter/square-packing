# Checking the base cover and 28 single-point displacements

The input geometry is the side-five board. The tile is a closed unit
square with positive clearance from the walls. The proof needs the
original red layout and the 28 red variants used by moved.hpp. A
quarter-turn gives every corresponding blue result.

The positions were chosen from the pinned submission's
[moves.txt](https://github.com/JoostdeWinter/square-packing/blob/97eaa74bf7f18730136682ca3f39b1ca7aecb27d/s20_proof/data/moves.txt).
This implementation uses a moving-frame polynomial test related to the
small-angle argument in the submitted marks_endpoint.py. It subtracts
rectangles on the entire angle range and does not use a fixed-frame
fallback, precomputed angle intervals or external data.

Run `python3 -IB covers.py`. The output gives the number of accepted
intervals and maximum bisection depth for each layout. The release
also checks the displacement constants against the C++ source and
tests that a slab with one deleted mark fails the sufficient test.

## One interval

In this section the tile side is U = 10000 and H = U/2. For t = tan(θ/2)
it suffices to cover [0,1] by quarter-turn invariance of a square.
On [a/d,b/d] write t = (a+bw)/(d+dw) for nonnegative w. Define

    C = d²(1+w)² − (a+bw)²
    S = 2d(1+w)(a+bw)
    D = d²(1+w)² + (a+bw)².

Then C/D and S/D are cosine and sine. Each weak comparison between
polynomial numerators is checked coefficient by coefficient. A successful
comparison is valid on the entire interval, including the upper endpoint
by continuity after division by the common denominator. Failure to
certify a comparison never establishes its reverse.

Use moving coordinates u=(Cx+Sy)/D and v=(Cy−Sx)/D. A mark covers a
rectangle of centre coordinates with half-width H along both axes.
Store each rectangle endpoint by its numerator over D. The initial
rectangle [−8U,8U]² contains the whole board in this frame.

For each mark remove its rectangle from the surviving cells. For a cell
[l,r] × [g,h] and a mark rectangle [L,R] × [B,T], keep the cell as is if
separation is certified. Otherwise retain the pieces to the left of L,
to the right of R and, in the intermediate strip, below B or above T.
When endpoint order is uncertain these pieces can extend beyond the
cell. Each true point outside the mark rectangle is still accounted for.
In particular the intermediate strip always contains the intersection
of the two horizontal intervals. Cell boundaries are treated by weak
comparisons.

The board-compatible centre domain has x and y between
H(C+S)/D and 5U−H(C+S)/D. Discard a cell of nonpositive width or height,
or one separated from the interior of this domain along x, y, u or v.
The inverse transform uses x=(Cu−Sv)/D and y=(Su+Cv)/D. Each projection
bound has denominator D². In particular S and C are nonnegative here.

To justify ignoring zero-area boundaries, fix a tilt and suppose a
permitted centre misses every mark. It has a neighbourhood of such
centres because the tile misses finitely many closed constraints and
has positive wall clearance. Choose a centre there off the finitely
many cell and mark edges. The cuts cannot discard that centre. Thus
an empty final collection proves coverage. If any cells remain, bisect
the parameter interval and start both children from the original board.
Depth and cell-count limits can force a failed test, never a pass.

## Consequence for one assignment

A tile with assigned mark p cannot contain a different selected mark of
its colour, by positive separation. There are exactly two unselected
marks of that colour. Either the tile contains one of these, or it must
contain every displaced version of p. Indeed in each verified cover
only p changes and every other mark is unavailable to this tile.
This disjunction holds independently for both colours.

For each bin the checker clips two copies of the centre polygon to
the two possible unselected marks and a third copy to all the displaced
points together. Take an outer hull of the surviving copies. If neither
unselected-mark alternative survives in any bin, all of the displaced
points are compulsory. Exclude each from every other tile by the same
signed-face cuts as in PROOF.md. A missing distant-point test only
weakens the result. The original chosen marks and closest-mark premise
are retained throughout.
