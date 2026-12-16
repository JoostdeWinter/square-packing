# Revised corner for the shortened boards

This revision improves the [first refitted corner](stronger.md) on the same shifted-wall geometry. The new inputs replace the corner used there. A complete replay from this directory uses the following commands.

```sh
python3 -B verify.py
python3 -B fractional.py
python3 -B refit.py
```

The integer and shifted-wall proofs are in [README.md](README.md), [proof.md](proof.md) and [fractional.md](fractional.md). The extra patch inequality in [stronger.md](stronger.md) is used here too. The proof uses the base threshold \(T=0.99997\), the central area patch of density one and no original corner supplements or point masses. Use the line data decoded by the integer proof, replacing the lower-left 68 by 68 subarray of horizontal weights by [refit.txt](refit.txt) and replacing its three reflected copies. Then add the vertical transpose as usual.

Every replacement entry for which either index is at least 60 is greater than or equal to the old entry. Consequently a **decrease** is possible only within distance 6 of each of two adjacent walls. The code checks this property separately for every side considered. A new side-15 check covers the full lower-left center square from 0.5 to 6.8 in each coordinate, with 19,845 positive-tilt roots plus the axis check. In that region every tile lies below 7.55 on both axes, giving exactly the same local weights and patch at all the larger integer sides. The distant reflected replacements start no earlier than 8.2. For every remaining center in the lower-left quarter some coordinate exceeds 6.8, so the entire projection in that direction is above 6 and below the corresponding far-wall band. The unmodified periodic wall estimate from the integer proof applies and all changes visible there are nonnegative. Symmetry handles the other quarters.

The shortening still uses the exact construction of [fractional.md](fractional.md). Both cuts are at least 7.91 from each end. Their deleted strips leave the replacement support untouched. A tile not crossing a cut maps back to the newly verified integer board. For a tile crossing a cut, the entire projection along that coordinate remains more than 6 from the perpendicular walls. The original local shifted-wall model is a lower bound, since it ignores only nonnegative changes there. This proves the same tile charge after either shortening. As before, strictness follows from a positive margin and a shift strictly above 0.016.

Including both directions, the new line mass is
\[
 207.174271716 + 23.200002328(k-15).
\]
The first-order and quadratic terms in the shift are unchanged. The total is \(M(k,\delta)-0.231578336\) relative to the original formula in [fractional.md](fractional.md). This saves 0.032137488 against the first refit. The checker reconstructs the boards and recomputes [refit.csv](refit.csv) with integer arithmetic. The last column uses units of one quintillionth. The source line weights are credited to Poojan Vachharajani in [README.md](README.md). The new integer weights came from a nonnegative quadratic optimization with a linear mass penalty, followed by local increases on segments near the cells with the smallest charge. The search and diagnostic code are unnecessary for replay. New calculations by OpenAI ChatGPT and Codex.
