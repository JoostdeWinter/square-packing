# Integer acceleration of the polygon tests

The ordinary checker includes two local changes. Neither changes a cut, tree heuristic or work budget. Define SCALAR to select the original code paths, including the original hull.

## Small polygons

For at most 32 points, the new routine inserts the unsigned packed keys into a local sorted array. The top 32 bits give the horizontal coordinate, the bottom 32 the vertical one. Thus this order is lexicographic on the board. The lower and upper monotone chains then use the same signed determinant test as the original routine. Each pass includes consecutive coincident points. A repeated point pops its predecessor because the determinant is zero, except at the beginning of a pass when only one point is in the new chain. In that case the first subsequent point pops the repetition. For a set containing just one distinct point the final comparison leaves a singleton. The upper return pass omits its repeated initial endpoint and the final wraparound point is removed. With at most 32+31 insertions, 65 slots suffice. For larger sets the original routine is used.

## Four exact classifications together

On little-endian AVX2 hosts with 32-bit int and adjacent x and y fields, each 64-bit lane receives one vertex. The low 32 bits hold x. A logical shift places y in the low 32 bits of a copy. Signed 32-by-32 multiplication with widening and signed 64-bit addition give each half-plane projection exactly. The sign bit of the result after subtracting the threshold is set precisely for strict satisfaction. Equality therefore survives. Bitwise AND over all relevant half-planes has its sign bit set precisely when all their open inequalities hold at this vertex. The final mask ignores any unused lanes. The existing arithmetic bounds cover the subtractions. All crossings, rational comparisons and enclosures are unchanged.

The vector path handles one to twelve vertices and at least five planes. Other inputs use the original vertex classifier. Code selecting different instructions never decides the order of the search. The additional fast_test.cc compares the resulting hulls with a separate scalar classification, exact rational crossings and a gift-wrapping hull. It also checks the projections and envelope masks. The controls in driver.cc share the same underlying polygon implementation.
