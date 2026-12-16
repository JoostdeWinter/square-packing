# Density search for 101 to 200 squares

This search starts from grids published with [Joost de Winter’s submission #1246](https://github.com/jlevy/squares/issues/1246), including the work of Hiroaki Hosono and Hakan Karakuş. Grid cells are constant-density rectangles. Reflection in either board midline and exchange of coordinates give at most eight rectangles per orbit. Every resulting proof can be replayed as a standalone grid, without using the earlier coverage result.

## Changing a grid

The seed has board side k + r for integer k and 0 < r < 1. Its cut pattern repeats at unit intervals and includes cuts at each integer and integer plus r. To test a larger side k + r′, translate the latter set to integer plus r′. Between these two sets, the initial deformation is piecewise linear. Narrow intervals at either set can instead keep their own independently scaled widths. In particular, increasing the narrow widths around r near 0.75 often gives a larger lower bound. After enforcing reflection symmetry and rounding to a grid of spacing 10⁻⁹, initialize each orbit with the old total mass spread over the new area.

## Optimizing the density

For a tile placement Q, an orbit j contributes the fraction A(Q,j) of its combined area lying in Q, times its total orbit mass x(j). Minimize the sum of nonnegative x(j) subject to the constraints A(Q) x ≥ 1 for finitely many placements. The search alternates between approximately solving this linear program and adding placements with insufficient captured mass. A primal-dual interior point solver works with a sparse matrix of overlap coefficients, admitting more columns from reduced costs and discarding inactive rows to control the cost. The search may fail to attain an optimum and may miss constraints.

For the floating-point separation step, write a placement as the lower-coordinate pair of its bounding box and its rotation angle. Integrate along the tile’s four edges, splitting at every grid crossing. In a grid column use the vertical antiderivative of the piecewise constant density, so each piece of the boundary integral is a trapezoid. Translation derivatives use the signed edge normal times the density. The rotation derivative uses the same normal dotted with the instantaneous velocity of each point. A projected quasi-Newton iteration seeks local minima from a mixture of random poses, old low-coverage placements, and currently active rows. The seed grids and sampled poses guide the numerical search only.

## Refining the side and mesh

Some searches add a quadratic penalty for straying from the initial orbit masses. Each squared deviation is divided by the corresponding initial mass plus a small positive constant. This regularization limits large changes while the initial sample of placements is still sparse. The same interior point iteration works with the diagonal Hessian of this penalty. This procedure was particularly useful for counts 110–114, where the 111-square grid from #1246 supplied a common starting pattern.

A second pass inserts additional breakpoints in the repeating pattern, with all their reflected copies. Splitting a rectangle and assigning its initial density to both pieces preserves the measure. Optimizing their masses separately gives more freedom. To estimate how the optimum moves with the side, perturb the periodic mesh in both directions and recompute captured masses at the current placements, carrying aligned placements along with the moving breakpoints. Weight the resulting finite differences by the dual prices of the sampled placement constraints. This gives an approximate derivative for proposing a new trial side. Each new trial undergoes fresh density optimization and a separate exact check.

## Exact check

Rescale the mass to just below the desired integer n and truncate the nonnegative densities to multiples of 10⁻¹⁰. Recompute the mass over the full board exactly. A candidate is retained only after the integer lower-bound verifier proves coverage on the entire admissible space. The 84 starting angular intervals, each with a complete spatial subdivision, are replayed from the saved coordinates and densities. This final step needs no linear-programming software or random choices. The saved witness alone, together with the geometric proof and verifier, suffices.

A strict lower bound excludes the stated side. Attainability of larger sides is a separate question. The comparison here uses the exact decimal endpoints of #1246. The exact case n = 190 is outside this search. The earlier n = 112 row used a deletion from n = 111, so that comparison uses 10.815511 even though a weaker direct witness also existed.
