# Packing 327 squares using two ends of the 580-square packing

The starting coordinates came from goodpjw2008's public v339 submission for the Kaggle Squares in Squares competition, case 580. The benchmark for 327 is credited to Tyler Vigen on the v114 per-puzzle leaderboard. Its fractional part agrees at 50 decimal places with Nevska's benchmark for 580. This suggested trying to keep the same contacts at a corner.

The search oriented the 580-square packing so the strip of tilted squares runs from the lower left to the upper right. Its first six diagonal layers have widths 3, 3, 4, 3, 3, 3. The new packing uses this end twice. The first copy lies at the lower left. For the upper right, the construction removes one row of upright squares from the end, shifts the remaining coordinates down by one unit and rotates the result through 180 degrees. A source center $(x,y)$ then maps to $(H-x,H+1-y)$ for target side $H$.

The search connected the ends with nine layers of three tilted squares each. A dynamic program searched over the angle, center, lateral displacement and width of each layer. It counted the tilted squares and subtracted the number of upright grid positions blocked by at least one layer. It also penalized overlap between neighboring layers. Nonlinear overlap minimization and successive linearized contact solves adjusted the initial positions and angles. The finished layout has 65 strongly tilted squares in 21 layers, with four squares in layers 3 and 19 and three in each other layer. The other 262 squares are upright or nearly upright.

## A scalar equation for the contact angle

The following calculation uses the contacts at one end to identify the side. The [algebraic certificate](Proof.md) verifies that all 327 squares fit exactly at this side, independently of the contact derivation. The project’s Witness/v2 file uses a slightly larger rational side.

Put $H=18+f$, $c=\cos\theta$, $s=\sin\theta$, $r=(c+s)/2$, $e=(c,s)$ and $h=(-s,c)$. Number the squares from 1 after the header of `certificates/n327.pin`. The two endpoints of layer 3 are square 201 at $A=(u,2+r)$ and square 203 at $F=(2+r,5+f-r)$. The first square of layer 6 is square 211 at $D=(7+f-r,d)$. Their positions follow from contacts with upright squares 125, 126, 305 and 157.

The three tilted squares in layer 4, numbered 205 through 207, span two center spacings along $h$. At the ends they touch upright squares 306 and 308 at $(5.5+f,2.5)$ and $(3.5,5.5+f)$. Each upright-to-tilted center spacing projected on $h$ is $1/2+r$. Thus
$$
s(2+f)+c(3+f)=3+2r,\qquad
f=\frac{3-s-2c}{s+c}.
$$

Within layer 3, $h\cdot(F-A)=3$. Within layer 6, square 213 contacts upright square 313 at $P=(4.5,6.5+f)$, so $h\cdot(P-D)=2.5+r$. These give
$$
u=\frac{3+s(2+r)-c(3+f-2r)}s,\qquad
d=6.5+f-\frac{2.5+r-s(2.5+f-r)}c.
$$

The row of contacts 201, 205, 208, 211 has $e\cdot(D-A)=3$. Substitution gives one scalar equation in $\theta$,
$$
c(7+f-r-u)+s(d-2-r)=3.
$$

The root near $0.68225$ radians gives $\theta\approx0.6822535443921015043714033971$ and
$$
f\approx0.58089876587406785213095529811261889992291069775522324618582922.
$$

The script `angle327.py` (requires mpmath) reproduces this calculation. The limiting value lies about $3.246\times10^{-51}$ above the published decimal. The verified rational side in `certificates/n327.pin` lies about $3.261\times10^{-51}$ above it. Both round to the same 50 decimal places as the benchmark. This is a match at published precision. It gives no proof of optimality or strict improvement over the benchmark.

## Polynomial check

Writing $z=\tan(\theta/2)$ gives $f=(5z^2-2z+1)/(1+2z-z^2)$. Clearing denominators from the scalar equation yields

$$
z^7-9z^6+3z^5-z^4-z^3+z^2-3z+1=0.
$$

The resultant with respect to $z$ of this polynomial and $(5+f)z^2-2(1+f)z+1-f$ equals $-64$ times the following polynomial. Thus the fractional part satisfies

$$
41f^7+523f^6+2024f^5+2302f^4+468f^3+1220f^2+965f-1481=0.
$$

The polynomial increases strictly on the positive real axis, starts below zero and tends to positive infinity. The two exact integer evaluations in `angle327.py` bracket its unique positive root between consecutive multiples of $10^{-95}$. This check concerns the specified contacts. It gives no lower bound for arbitrary packings.
