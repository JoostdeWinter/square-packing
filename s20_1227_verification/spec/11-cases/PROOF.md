# A proof language for excluding one labelled packing

## Statement and boundary of the claim

An assignment fixes two points in each of 20 closed unit squares. The claim
on a certified row is impossibility in the side-five board with positive
clearance. Start with a hypothetical packing in side S < 5. Dilating by
5/S and shrinking each tile concentrically to unit size produces such
clearance. The original cover and enumeration argument must separately
associate that packing with an assignment. This version uses the closest-mark convention in
[Geometry.md §3](https://github.com/JoostdeWinter/square-packing/blob/97eaa74bf7f18730136682ca3f39b1ca7aecb27d/s20_proof/Geometry.md).
For each colour a tile contains the assigned mark and that mark minimizes
distance to its centre in the infinity norm in the tile frame. Ties are
allowed. A point cover for that colour suffices to make the choice possible.
Positive clearance makes the choices injective.

The red marks occur at y = 0.9, 1.7, 2.5, 3.3, 4.1. The first, third and
fifth rows have x = 1, 2, 3, 4. The others have x = 0.5, 1.5, 2.5, 3.5, 4.5.
Order by x then y, starting at index zero. Blue mark i is the image of
red i under (x,y) ↦ (5−y,x). The two masks select 20 marks each. List
the selected red indices in increasing order and pair them with the 20
blue indices in the row, in their given order. This numbers the tiles 0–19.

## Replay language for the 11 assignments

Each input line gives two decimal masks separated by an underscore,
20 blue indices and the original comparison label 0. The label says
the assignment survived both screening stages. It cannot affect any
geometric deduction. Lines in proofs.txt correspond in order to the
11 inputs. A proof starts with the grid size,
then the following commands. Vertex and tile indices start at zero.

* `R n` runs up to n deterministic sweeps as defined below. If a
  contradiction occurs it is preserved as an empty tile. An empty
  state cannot be used to infer a path or branch.
* `M i axis cut n` makes two copies of the state. For axis 0 or 1
  intersect each centre polygon of tile i with x or y ≤ cut on one
  side and ≥ cut on the other. The cut is in 10⁻⁷ units. For axis 2
  split the angular bins of i into indices below cut and the rest.
  Apply up to n sweeps on each side. Discard a side only on a proved
  contradiction. If both survive, take the hull of the two polygons
  for every tile and bin. If neither survives, mark tile 0 empty.
  A genuine packing lies in at least one child, hence in the union
  and in the merged outer approximation.
* `A i lo hi n` copies the state, restricting only tile i to bins
  lo through hi−1. Apply up to n sweeps to the copy. Replace just
  those bins of tile i by the resulting polygons. Empty them all
  if this conditional state is impossible. A realization outside
  the interval retains its original bins. No conclusion about a
  different tile is transferred from the restricted copy.
* `F` doubles the grid. Give each child bin the parent polygon,
  then reapply the child wall and assigned-mark bounds. The endpoint
  map is identical on parent and child grids, so the two child
  intervals cover the parent. Continue with the new grid.
* `B 256` changes the 120-bin nonuniform grid to a uniform 256-bin
  grid. In each new bin take the convex hull of all old polygons
  whose angular intervals overlap it in positive length. Apply the
  new wall and assigned-mark bounds. For each old closed interval
  the new closed intervals with positive overlap cover it entirely,
  including its two endpoints. Hence even a feasible angle lying on
  a grid boundary would retain a representative. The two cross
  products of the bounding rays implement the strict overlap test.
* `T i n c₁ … cₙ₋₁` gives n separate angle branches for tile i.
  Require strictly increasing interior integer cuts, append the
  grid size and prepend zero. For each consecutive pair a,b keep
  bins a through b−1 in a fresh copy. Each child needs a proof,
  including children which start with an empty domain. The bins
  themselves contain their angular endpoints.
* `Q` exports the current grid size, tile count, scale and one
  record per tile and bin. Empty bins have just the count 0.
  Nonempty bins give the vertex count followed by min x, −max x,
  min y, −max y. This step alone proves nothing. The driver
  requires exactly one such leaf for a grid or corner case and
  checks it with the specified Python terminal. The parser rejects
  trailing records. See [grid/Proof.md](grid/Proof.md) and
  [grid/Corner.md](grid/Corner.md). All other leaves of the same
  tree must close in the C++ checker.
* `S i axis cut` separately proves both closed coordinate halves.
  Execute the lower proof, restore the parent and execute the upper
  proof. Unlike M, each child requires its own terminal contradiction.
* `G axis i j k l m` selects five distinct tiles. Recompute the
  ordered gaps as specified below. Require one child proof per
  possible ordered gap, each starting from a fresh copy of the
  parent with the appropriate gap bounds imposed.
* `P count` is a terminal contradiction with one or two explicit
  paths of nine integers each. See [PATHS.md](PATHS.md).
* `E` ends a branch only if a tile has no possible orientation.
  A contradiction in a global chord count is represented by
  emptying tile 0. Trailing input is rejected.

A sweep first applies the unit-chord test and on even sweeps also
the variable chord test. Visit source tiles j in increasing order.
Against each source apply the separating-axis contraction to every
other tile i in increasing order when both pairs of same-colour
assigned marks are at most two units apart. Omitting more distant
constraints weakens the test. On sweeps 1, 4, 7 and so forth, also
apply the displacement rule in [COVERS.md](COVERS.md). The sweep
counter restarts for each call. Stop at an empty tile or, from sweep
4 on, after a sweep with no changes. Returning early with a nonempty
state proves nothing about feasibility. The checker verifies the
certified commands without reading any saved enclosure or search log.

## Invariant and arithmetic

Every surviving tile has an outer convex polygon of possible centres per
angular bin. An empty polygon is a proved exclusion. Use units of 10⁻⁷,
so U = 10⁷ gives the tile side, H = U/2 and L = 5U. Directions at
t = tan(θ/2) = k/g use the numerator (g²−k²,2gk) and denominator g²+k².
They have unit length after division. The intervals [k/g,(k+1)/g]
cover all orientations modulo a quarter turn, including endpoints.
The middle ray uses parameter (2k+1)/(2g). It need not bisect the angle.
For the 120-bin, 240-bin and 480-bin grids, first transform all those parameter values
by the same continuous increasing piecewise linear map f. It has f(0)=0
and slopes 1/4, 2/4, 9/4 on the first three sixths, then extends by
f(t)=1−f(1−t). Thus f(1/2)=1/2 and f(1)=1. Every breakpoint is a
bin endpoint. This allocates tighter bins near the axial orientations.
The same transformation is used for initialization subintervals.

For a disjunction of closed half-planes, keep every allowed polygon
vertex. On an edge whose ends both survive, their convex hull suffices.
If neither survives, each linear inequality fails on the entire edge.
If just one survives, measure from the rejected end. For a cut with
deficit f there and surplus t at the other end the crossing parameter
is f/(f+t). Retain the earliest crossing, using exact cross multiplication.
A zero surplus needs only the already retained endpoint. Include the
corners of the floor/ceiling box of the crossing and take a convex hull.
This includes the vertices of each single half-plane clip, including
degenerate segments or points. Integer boxes stay inside the old
axis-aligned bounding box even if the polygon expands slightly.

Initial choices are 64, 120, 128, 240 and 256. Doubling a 240 or
256 grid also permits 480 or 512, respectively. The 480 and 512 grids
only arise by refinement. Accounting for the piecewise map, a main
endpoint denominator is at most 2·1920². Every midpoint denominator,
including initialization subintervals, is at most 2·3840². Coordinates stay
in [0,5·10⁷]. Cross products of differences are bounded by 5·10¹⁵.
Linear cuts including their offsets stay below 10¹⁶ in magnitude.
Unscaled dot products between rays stay below 10¹⁵. All these fit
signed 64-bit arithmetic. Support products with H, the chord numerator
U times the product of two direction numerators, radial and radius
numerators, crossing comparisons, interpolation and the largest path
comparisons use signed 128-bit intermediates. Products of two cut
differences stay below 10³³. Rounding by truncation applies to
nonnegative quantities.

## Starting polygons

Use six closed subintervals per bin on grids up to 64 and two on the
larger grids. Hull the resulting polygons. Write u for a unit axis, u⊥ for its quarter turn and

    h(u,n) = H ( |u·n| + |u⊥·n| ).

This is the support of a centred tile in direction n, which need not have
unit length. For a fixed axis n this function of θ is a positive sinusoid
between changes of sign. The minimum board margin H(cos θ + sin θ)
occurs at an endpoint. Round down. For the middle axis and its rotations,
the largest support occurs at an endpoint because angular differences
are smaller than π/4 and cos d + sin d increases for 0 ≤ d ≤ π/4.
Round up. Requiring both assigned marks to be in this enclosing square
gives four cuts per mark. Any selected mark q of another tile must be
outside. Only nearby marks are tested. The point exclusion below applies
to each such q. Omitting other tests is a relaxation.

For an unassigned mark q and the assigned mark p of its colour, some
signed face v maximizes v·(q−x). For all four signed faces w we need

    (w−v)·x ≥ w·p − v·q.

With x fixed, the inequality is homogeneous linear in the direction
vector since every signed face is a rotation of that vector. A direction
inside the interval is a positive combination of the endpoint directions,
allowing zero coefficients. At least one endpoint must therefore satisfy
each inequality. With v fixed, clip by the union of the two endpoint
half-planes for each w. For w=v just test the sign at the endpoints.
Hull the possibilities for v. Independent endpoint choices enlarge
the set and are safe. Only nearby competitors are needed for these cuts.
The cache key includes the grid, both assigned indices and nearby selected
marks. The other nearby marks are then determined by complementation.

## Why endpoint cuts implement separation

Let m be the unit middle ray of the owning bin, rotated to the desired
signed face. Its true unit normal u is a nonnegative linear combination
of the two corresponding endpoint rays. Let x be the target centre and y
the source centre. Strict separation of the two squares implies that
some signed face normal of either square satisfies

    u·(x−y) > H + h(v,u),

where v is an axis of the other square. This follows by the separating
axis theorem for rectangles, or by observing that the edges of the
Minkowski difference come from the two sets of edges. All four signs and
quarter turns are tested for both choices of owner.

If the two bins differ, then for fixed v the two scalar products defining
h(v,u) each have constant sign on the owning bin. A zero at an endpoint
does not matter. Thus h(v,u) is linear in u over this cone. Replace H by
the lower bound H m·u. By linearity, at least one endpoint n satisfies

    n·(x−y) > H m·n + h(v,n).

Here n may be multiplied by its positive denominator. For that endpoint,
h(v,n) is bounded below by the smaller of the two values at the endpoints
of the other bin. Indeed there is no interior sign change, so the positive
sinusoid is concave. For coincident bins use h(v,u) ≥ H instead. Replace
2H by 2H m·u before taking endpoints. The implementation floors each
positive term separately and relaxes strict inequalities to weak ones.

For exclusion of a point q outside the target, take y=q and drop the
other support entirely. There is a face normal with u·(x−q)>H.

For every allowed source bin, replace n·y by its minimum over that bin's
current outer polygon. This yields a necessary half-plane on x. Take the
union of alternatives, including all source bins. Equal normals can be
combined by taking the smallest right side. The C++ implementation
precomputes source projections. Clipping keeps an outer hull. No independence of tile motions
or of their angles needs to be assumed.

## Chord sweep

For c = cos θ and s = sin θ in the first quadrant put

    r = H(c+s) − Ucs.

A vertical line within distance r of the centre cuts length at least U.
Indeed for distance d the two pairs of face constraints give chord
length max(0,min(U/max(c,s), (H(c+s)−d)/(cs))) when cs>0.
At axial orientations use the closed square directly. The same holds for
horizontal lines. Writing z=c+s gives r/H=z−z²+1, decreasing for z≥1.
Use the smaller endpoint radius unless the interval straddles π/4, where
the minimum is U(√2−1)/2. The integer 2071067 is a lower bound, as
(10000000+2·2071067)² ≤ 2·10000000².

For each tile take the intersection of its guaranteed line intervals over
all possible centres and bins. Compute lower endpoints as the maximum
of x−r and upper endpoints as the minimum of x+r over polygon vertices,
with r rounded down per bin. Clip to the board. At each nonempty left
endpoint, count how many intervals contain it. Five force a contradiction
because five chords of length at least one with positive gaps cannot fit.
With exactly four, find their common interval [a,b] to the right of that
endpoint. In a bin with radius bound r, every other tile must satisfy
x ≤ a−r or x ≥ b+r. Retaining equality is conservative. Old intervals
remain guarantees as further necessary conditions are imposed.

## Variable chord sweep

The variable chord sweep tests lines in both directions at tenths of a unit and at
endpoints of guaranteed unit-chord intervals. At distance d the chord
is at least ℓ > 0 if both

    ℓ ≤ U/max(c,s),      d ≤ H(c+s) − ℓcs.

The first right side is minimized at a bin endpoint. The second is
concave in z=c+s because cs=(z²−1)/2. Test the two endpoints and also
the diagonal when crossed. At each test angle round H(c+s) down and
Ucs up. At the diagonal the integers are 7071067 and 5000000.
For a given d below the rounded half-width, divide the remaining
half-width by the rounded-up product cs and round down, also imposing
the first bound. A zero product contributes no second restriction
inside the half-width. At or beyond it, returning zero is conservative.

Use the farthest possible centre distance in each bin and minimize the
length over bins for each tile. A total of at least L contradicts strict
clearance. Otherwise a specific tile has strictly less room than L minus
the guaranteed contributions of all others. For each of its bins use
that room as ℓ. Provided the plateau bound holds, remove the open
interval of distances below the second bound, rounded down and minimized
as above. Larger rooms can be skipped. All prior lower bounds remain
valid for any realization, even when later outer approximations expand.

## Exhaustive gap split

For the five indices in the command use the axis coordinate x, swapping
coordinates for axis 1. In a realization tile i has a guaranteed unit
chord interval [xᵢ−rᵢ,xᵢ+rᵢ]. The five intervals have empty common
intersection by positive clearance. Consequently some ordered pair
of distinct tiles has xᵢ−rᵢ > xⱼ+rⱼ. For each tile bound the largest
possible left endpoint by Aᵢ and the smallest possible right endpoint
below by Bᵢ. These are the endpoints of Tile::interval, computed with
the rounded lower radii. They may occur in reverse order. Clipping to
the board is valid since the chord intervals lie within it.

Loop over i in the five indices in input order and, inside that loop,
j in the same order. Skip i=j and Aᵢ ≤ Bⱼ. Otherwise make a fresh copy
of the parent state. In each bin of i impose xᵢ ≥ Bⱼ+ρᵢ and in each
bin of j impose xⱼ ≤ Aᵢ−ρⱼ, with ρ the bin lower radius. These weak
restrictions include every realization of this ordered gap. Require
a complete child proof for each such pair even when the restrictions
alone empty a domain. A list with no possible pair proves contradiction
immediately. The search heuristic that chose the five tiles is irrelevant.

## Soundness

Take any hypothetical strict realization. Its true centres and angles
survive initialization. Each operation preserves their inclusion by the
arguments above, regardless of how the producer chose the commands. A
terminal contradiction is therefore impossible for a realizable row.
Stopping without one establishes nothing about feasibility. Nothing here
establishes that the supplied list contains every possible assignment.
