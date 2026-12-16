# Using the wall phase in the strip argument

This optional refinement of the [central strip lemma](README.md) gives, for integers k ≥ 17,

$$
 s(k^2+k-5)> k+\tfrac12+\frac{1}{3.884k+115}
 > k+\tfrac12+\frac{1}{4k+114}.
$$

The inputs are the same Karakuş mesh-16 and de Winter G70 checks. Use `python3 -B phase.py` in this directory to check `phase.csv`. The table records the insertion position and cap, with cap in units of 1/1024. The geometry command remains `python3 -B ../periodic/local.py`.

## Position of the strip

Use the notation of the central strip proof with L = k+1/2, T = 116/16. For each width cap test every phase s on the 16-cell mesh. For both joins put the left edge of the strip at the closest point c to L/2 in the congruence class T+s/16 modulo one. In a tie use the larger point.

The nearer end is at distance at least L/2−1/2 ≥ 8.25 from c. The original demonstration applies with the comparison branch cut X = c+d/2. More explicitly, on the left branch the furthest x coordinate is at most c+d/2+√2/2 < c+4/5 < L. The right branch follows by reflecting the old and new boards, now using L−c as the strip origin. The central slab needed has radius only 4/5 and remains clear of the end profiles, which have inward extent less than 7.4. The argument preserving corner distances still applies, since any translated center on the right branch has x > c−d/2 > T+√2/2, and conversely for the other branch. All endpoint and center masses have the same formula.

The original mesh-16 coverage proof requires the two opposite wall bands to be too far apart for a tile to touch both. At k=17 their separation is 17.5−2T = 3 > √2, so the same local tests still suffice. The region between the end profiles has width greater than 17.5−2·7.4 = 2.7. This exceeds the checked upper bound 2.5 on the total width used by each interval test and its two neighbors.

The tangential wall row is periodic with mesh 16. The first cell in the positive direction from c has index s in that period, and the first in the opposite direction has index s−1, both modulo 16. This remains true beyond the board midline because L−2T is integral and the wall rows are symmetric in phase. We bound both directions separately. Reflecting the tested phase interchanges the two lists since W is symmetric, so the code needs only s=0,…,8. It compares all nine choices exactly for each cap.

## One-sided variation

Use the slice notation [l,u] of the strip lemma, in board coordinates. On a potentially losing slice with l>c, u>c+d, write e = min(d,l−c). The new charge cancels all but a difference of two short intervals and a strip contribution. Precisely, the loss equals

$$
 \int_0^d f(u-v,y)\,dv - \int_0^e f(l-v,y)\,dv
 -(d-e)(M(y)+g(y)).
$$

The part from e to d of the first integral is paid for by the final term. The remaining integrand is a difference of densities at ordered positions c ≤ l−v ≤ u−v. Hence the loss is at most d times the greatest **rise** of the row in the direction away from the seam, only as far as the largest possible u. A reflection handles the other comparison branch.

In the centered coordinates and notation of the strip lemma put r=b/a and q₀=t−z. A potentially losing slice requires q₀>0 and y>p. Its height above p is at most

$$
 h-p=r q_0\le \frac12\left(\frac{r(1-r)}{\sqrt{1+r^2}}+dr\right).
$$

The upper bound for the right endpoint from the descending edge is t+r(h−y). Subtracting z puts the bound in strip-relative coordinates and gives

$$
 u-c\le(1+r^2)q_0
 \le \frac12\left((1-r)\sqrt{1+r^2}+d(1+r^2)\right).
$$

The function (1−r)√(1+r²) decreases on [0,1] since its derivative has numerator −1+r−2r². Use the same grid r ∈ [i/R,(i+1)/R] with R=2048, width cap d ≤ C/P and P=1024. The code checks an upper height J/P by the earlier integer inequality. An upper reach Z/16 follows from

$$
 v=2P R^2 Z-16C(R^2+(i+1)^2)\ge0,\qquad
 v^2\ge(16P(R-i))^2(R^2+i^2).
$$

Thus every potentially losing slice lies in the adjoining height J/P and its loss is bounded by the largest rise among the first Z cells in the direction tested. Cells are constant and their endpoints do not affect the integral. The same wall estimates apply in the second join since the first insertion has density one in the relevant central strip.

## Extra profile and verification

For each retained pair (Z,J) and each direction, take the variation of a wall row to be the greatest rise among those Z entries, including zero as a choice. On the central portion use zero variation. Pairs dominated in both coordinates by another pair can be dropped, since both loss estimates are monotone in these bounds. Every original pair is checked for domination. The extra profile g must pass the neighboring-interval inequalities from the strip lemma with each of these variations and its own J/P. The length A of the full crossing used to pay the loss is the same for all pairs at one cap. The code takes the maximum demand over all cases, constructs g, and checks its cumulative sums against all demands. The affine interpolation argument applies to each case. The profile is then used in both dimensions.

For C=6 the retained pairs are (9,4), (8,62), (7,102), (6,117). The coefficient of d in the total mass is 2k + 151602847123233/2560000000000. With β=0.00056 the earlier uniform argument now applies with t=3.884k+115, using 70 as a conservative bound on the G70 mass. Both inequalities at k=17 and the slope comparison are checked exactly. For the finite table, direct bisection uses the actual G70 mass and the strongest of the caps tested.

## Smaller corner supplement

The optional stronger version uses exactly the same corner and wall arrays but a new corner coverage check at β = 0.00028, half the earlier value. Run `python3 -B phase.py --strong` here for `phase-strong.csv` and `python3 -B ../strong/local.py` for the geometry, including the wall and G70 checks. With both tables present the option `--both` checks both sets of arithmetic in one invocation.

The corner test uses the same center boxes, same angular tree, and same density scale as before. On each cell in the unfolded local corner, the addition in units of 10⁻¹⁰ is now 2800000. The corner verifier therefore establishes unit charge on the local poses with this smaller addition. Every square meeting two adjacent bands is among those poses. Its unsupplemented charge is at least 1−β. The scaled G70 copy in its corner restores at least β after the two insertions, by the distance argument above. Increasing the uniform addition in the local test preserves coverage, so this stronger replay also suffices for the original β = 0.00056 proof.

For C=7, phase 4, the coefficient of d is 2k + 7584120028797/128000000000. With the new β the uniform inequalities hold at k=17 for t=3.371k+100, and the same slope argument applies. Thus for every integer k ≥ 17,

$$
 s(k^2+k-5)> k+\tfrac12+\frac{1}{3.371k+100}.
$$

Finite examples are s(301) > 17.506363411288 and s(337) > 18.506229815332. All numbers used for the proof are exact rationals.
