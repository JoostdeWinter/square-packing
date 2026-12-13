# Five-tile terminals and the split on row 5063

The analytic argument is from the submission's [Paths.md](https://github.com/JoostdeWinter/square-packing/blob/97eaa74bf7f18730136682ca3f39b1ca7aecb27d/s20_proof/Paths.md).
This note sets out the argument and how path.hpp checks its hypotheses.
Only geometry reconstructed in the current branch is available to it.

## The review example

For row 5063, assignment 8d6a522e3b20c3a1, the common commands leave
a nonempty domain for each tile. Split on the x-coordinate of tile 13.
Both branches include equality.

* At x ≤ 2.504, the branch commands empty tile 19.
* At x ≥ 2.504, use a horizontal path (1, 5, 10, 12, 17) and a vertical
  path (11, 14, 12, 10, 13). Both have level 3 and a switch after the
  third tile. Both switches concern tiles 10 and 12. Every other step
  is forced along its respective path. Any strict separating face at
  the switch is longitudinal for one of the two paths. Either choice
  leads to the contradiction below.

For instance the maximum absolute slope bound on tile 13 in the second
branch is 0.1176. The split gives x−2.5 ≥ 0.004, exceeding
0.1176²/4 = 0.00345744. This supplies the lower offset test directly.
Tile 10 on the vertical path uses a perpendicular arm for that test.
The exact numbers are in receipts/5063.txt. Its coordinates use units
of 10⁻⁷ and its slopes units of 10⁻⁴. Edge 2 means forced, edge 1
means forward if longitudinal. Code 212 is 20·10+12.

## Format and orientation

Each record after the path count gives axis, level M, sign, split r
and five distinct zero-based tile indices. Exchange coordinates for
axis 1. In this frame centres are (x,y) in unit lengths. A straight
path uses M = sign = r = 0. Otherwise 1 ≤ M,r ≤ 4. With sign +1 take
Y = 1/2 + (y−M) up to r and Y = 1/2 − (y−M) thereafter. Sign −1 reflects
the transverse axis about M. The tests enforce both upper and lower
bounds symmetrically. Read the second arm in reverse after a half-turn.

Round each bin's absolute slope relative to the nearer coordinate axis
up to a multiple of 1/10000. Take the larger endpoint bound or 1 for
a diagonal crossing. On a step let a bound both tile slopes, [l,h]
bound the longitudinal difference and w bound the absolute transverse
difference. Require l > aw to fix the forward direction. If in addition
h ≥ a and (w+ah)² ≤ 1+a², no transverse normal separates. Indeed
w+th−√(1+t²) is nondecreasing on [0,a] and the inscribed disks require
strictly positive excess. A forced step therefore admits a forward
longitudinal separating normal (1,t). A single path must force every
step. For two paths the checker requires perpendicular axes and exactly
the same unordered unresolved switch pair.

## Why the path is impossible

For a tile of signed slope z set c = 1/√(1+z²), F(z) = 1/c−1.
Its width on (1,t) is h(z,t) = c(1+zt+|z−t|) when |z|,|t| < 1.
For each arm let e bound all its absolute tile and normal slopes.
Include the opposite switch tile in the slope bound only.
Require the transverse range of the arm to be at most

    G(e) = (1−3e/2−e²/2)/(1+e²)² > 0.

Also require F(z)/2 ≤ Y ≤ 1−F(z)/2. Sum the four strict step
inequalities and two wall inequalities. Subtract the five nominal
unit widths. With incoming and outgoing slopes p,q in the reading
order of each arm the resulting sum of the following terms is negative.

    L = (h(z,p)+h(z,q)−2)/2 + (p−q)(1/2−Y)

Here the first wall slope is zero and the last slope b is shared by
both arms. The switch's two transverse contributions sum to the
required difference because the offsets use opposite signs.

For each arm interleave the wall slope, tile slopes and normal slopes.
After changing all signs if necessary to make b nonnegative, replace
each entry by the larger of zero and its suffix minimum. Restore signs.
This makes the sequence monotone, fixes the two endpoints and weakly
decreases absolute values. Any surviving nonzero step lies within the
old step in the same direction. If the absolute change of residual
(old minus new) is d on an edge, the angular difference shortens by
at least d/(1+e²).

Write A = arctan e and φ(u) = cos u + sin u − 1. The old angular
difference is at most 2A and the new one at most A. By concavity,
the secant slope is at least (φ(2A)−φ(A))/A. The bound
√(1+e²) ≤ 1+e²/2 gives

    φ(2A)−φ(A) ≥ e(1−3e/2−e²/2)/(1+e²).

Since A ≤ e and the prefactor √(1+t²) in the width formula weakly
decreases, the width saves at least G(e)d. Zero slopes are immediate.
The normal residuals vanish at the endpoints. Subtract the midpoint
of the range of 1/2−Y from those coefficients in the residual sum.
The transverse loss is at most half the range times total residual
variation, using the triangle inequality to skip the tile slopes.
The half-width savings cover that loss.

It remains to consider monotone slopes. Negate them and replace Y by
1−Y for negative b. Now 0 ≤ p ≤ z ≤ q and the offset conditions
still hold because F decreased. Put u=1−c, s=zc, H'=(s+u)/2,
f=(s−u)/2. Direct expansion gives

    L = F(z) + (Y−H')(z−p) + (Y+f)(q−z).

If Y ≥ H' this is nonnegative. Otherwise it is at least
u(F(z)−z)/2 + Yz ≥ 0 since u ≤ F(z) and Y ≥ F(z)/2.
This contradicts negativity. The straight case clips between two
zero wall normals, leaving all slopes zero without any offset test.

## Checking offsets

It suffices to bound the distance to each transverse wall below by
d+1/2+F(z)/2, with d=M−1 for the lower wall and d=4−M for the upper.
Use the following sufficient tests separately on each side.

1. The coordinate bound in each bin suffices if its excess is at least
   the squared slope bound divided by four, since F(z)/2 ≤ z²/4.
2. In a bin where that fails, count other tiles guaranteeing a chord
   of length at least one on every transverse line through a possible
   centre in this bin. Their centres must be at least 0.208 closer to
   the wall. Their chord midpoints differ from their centre coordinates
   along the line by at most 1/√2−1/2 < 0.208, by the circumdisk.
   Hence disjointness puts these chords before the centred chord,
   whose half-length is √(1+z²)/2. A count of d suffices.
3. Alternatively find a perpendicular chain of d forced steps to this
   tile from the wall side. Each step strictly advances. Require the
   same range bound, e ≤ 0.44, and transverse distance from the final
   centre to every earlier one at most D = 1/2−a_max²/4, using the
   final tile's absolute slope bound a_max.

For the third test, clip from zero to the final tile slope, reflected
to a ≥ 0. Residual variation is bounded as above, ending with zero
residual at that tile. Let p be the preceding clipped normal, zero
at a wall. The clipped angle increments sum to arctan a. Concavity
and φ(0)=0 make their total φ at least φ(arctan a). The last interior
normal contributes its prefactor twice and summation by parts bounds
the transverse loss by Dp. Thus the excess is at least

    ((1+a)c−1)/2 + F(p) − Dp,     c = 1/√(1+a²).

Both a and D are at most c/2. Use F(a)−F(p) ≤ a(a−p) and
((1+a)c−1)/2 + F(a)/2 ≥ ac/2 to obtain at least F(a)/2.
