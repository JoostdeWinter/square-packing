# Interval check of the seven text trees

The handoff supplies 34 nonnegative multiplier certificates. The verifier derives the boxes afresh from polygon propagation. Each centre coordinate is bounded by the current polygon extrema in units of 1/4,000,000. For the orientation, use all occupied bins. When a bin span exceeds half the grid, move the bins of the second half down by one quarter turn and take the extrema of these new indices. Square orientations are unchanged modulo a quarter turn. Box radii are rounded upward after centring.

Use ordinary IEEE binary64, gradual underflow, correctly rounded square root, round to nearest and the supplied compiler flags. Addition, subtraction, multiplication and reciprocal widen the lower and upper results by nextafter. The division routine rejects denominators containing zero. The two-endpoint constructor rejects out-of-order or excessively large intervals. Trigonometric evaluations use interval polynomials. For magnitude at most 7 the degree 64 cosine and degree 65 sine Taylor polynomials have remainders bounded by 7^65/65! and 7^66/66!, both below 10^-25. For the grid parameter u, x = u/(1+√(1+u²)) is at most 0.415 and atan(u) = 2 atan(x). Because u is an integer divided by 4096, u² and 1+u² are exactly representable. The omitted arctangent tail after degree 39 is at most x^41/41, below 10^-16. The true quarter turn is enclosed by the two binary64 numbers 1.5707963267948965 and 1.5707963267948968.

For a type 0 wall row, expand the displacement of the chosen point in the rotation angle. The sign of the coordinate determines whether the cosine error can increase the right side. The magnitude of the sine remainder is bounded by the angle radius cubed divided by six.

For a point fixed in square b, let w be its offset at the box centre, n an outward face normal of a at the box centre, J a positive quarter turn, and d the nominal vector from a to b. Let z be the change in this vector, α and β the angle changes, and δ = β−α. Its signed gap on this face is

    n·(d+z) cos α + Jn·(d+z) sin α + n·w cos δ + n·Jw sin δ − 1/2.

At least one face gap must be nonnegative because the chosen point cannot be in the interior of a. A type −1 certificate directly proves all four upper bounds negative. Otherwise a separation row is valid only after the other three face upper bounds are strictly negative. Write A for the bound on |α| and D for the sum of angle radii. Let N and T bound |n·z| and |Jn·z|. When terms through total degree two are kept, the discarded terms are bounded above by

    A²N/2 + A³(|Jn·d|+T)/6 + A⁴|n·d|/24
       + D³|n·Jw|/6 + D⁴|n·w|/24.

Here 1−cos α ≤ α²/2 bounds the entire cosine correction on z. For a type 1 row or a failed-face test, add AT and the positive parts of −A² n·d/2 and −D² n·w/2. For a type 2 row move all quadratic terms to the left. Types 3 and 4 are the elementary square tangent, square upper and product inequalities on symmetric coordinate intervals.

Sum with the supplied nonnegative weights. Sort the index pair of each product and combine its coefficients before bounding it. The negative of a linear term is at most the coefficient magnitude times the variable radius. For a mixed product use the product of both radii. For a square use only the positive part of the negated coefficient. A strictly negative upper endpoint of the sum of these bounds and the combined right side rules out the entire box. An unproved leaf fails the replay.
