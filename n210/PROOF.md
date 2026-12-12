# Proof of the upper bound

The 210-square case has rational and algebraic certificates. The rational file describes closed unit squares with positive clearance. The algebraic file describes a slightly smaller packing in which touching is allowed. All inequality decisions in the main checks use exact rational or integer arithmetic.

## Rational packing

In rational/n210.cert the first non-comment line gives the count and side. Each subsequent row gives the centre coordinates and a half-angle parameter \((x,y,t)\). Define

\[
 c=(1-t^2)/(1+t^2),\quad s=2t/(1+t^2),\quad u=(c,s),\quad v=(-s,c).
\]

The two basis vectors are orthonormal. The vertices are \((x,y)+(\pm u\pm v)/2\) with independent signs. Each centre coordinate must lie between \((|c|+|s|)/2\) and the side minus that quantity.

For a pair of centres with displacement \(d\), the normal of any face is parallel to one of \(u_i,v_i,u_j,v_j\). The sum of the two projection half-widths on any of these axes is

\[
 h_{ij}=(1+|u_i\cdot u_j|+|v_i\cdot u_j|)/2.
\]

A separating axis exists when the largest absolute projection of \(d\) onto these four vectors is at least \(h_{ij}\). The rational verifier demands strict separation and strict containment. The independent polygon test checks vertices, segments and containment. Both may discard pairs whose circumscribed discs are disjoint.

## Algebraic coordinates and contacts

Each JSON file in algebraic gives a finite system over the rationals. A root is identified by its isolating box. Coordinates are recovered as follows.

1. In the vector of variables \(z\), the side is \(z_0\). A frame index of zero denotes \(t=0\), and any other index \(k\) denotes \(t=z_k\). The frame axes are as above.
2. Each square has two consecutive entries in terms. In the ordinary model an entry \([k,b]\) represents \(z_k+b/2\), using zero in place of \(z_{-1}\). In the centred model an entry \([k,b,g,l]\) represents \(g z_k+(b+l z_0)/2\), with the same convention. Call the two resulting coordinates \(a_i,b_i\).
3. The centre is \(a_i u_i+b_i v_i\) in the ordinary model. In the centred model add \(((z_0+p)/2,(z_0+p)/2)\). The integer \(p\) is the pivot field, with default zero. Shared coordinates encode many wall and parallel-face contacts as identities.
4. A wall row specifies a tile, an axis, the low or high wall, and a sign for the sine. A pair row \([i,j,k,w,A,B]\) sets the signed projection of the centre displacement from tile \(i\) to \(j\) along axis \(k\) of tile \(i\), multiplied by \(w\), equal to \(h_{ij}\). The signs \(A,B\) resolve the absolute values of the relative cosine and sine. The checker verifies the signs throughout the box.
5. Multiplying by twice the positive half-angle denominators gives the integer polynomials in system261.py. Exact row reduction in the monomial basis removes only linear consequences. Active coordinate indices appear in ascending order. Other coordinates are rational constants given by other divided by scale.
6. Where stationary is true, the system includes \(J_P^T\lambda=e_0\) for the independent contact polynomials \(P\). Multipliers follow the active coordinates. This selects a particular solution along the allowed motions. No second-order sufficiency or optimality result is needed.

## Existence of an exact root

Let \(F\) be the resulting square polynomial system. Its proposed root \(x\) is the integer vector root divided by scale. Take \(r=10^{-78}\) in the infinity norm. A floating inverse of \(J_F(x)\) only suggests a rational matrix \(B\). The following tests use the exact rational matrix after rounding.

Put \(M=2+\lfloor\|x\|_\infty\rfloor\). For a component with monomials \(c_m x^m\), the sum of absolute second partial derivatives throughout the box is bounded by the sum of \(|c_m|d(d-1)M^{d-2}\) over monomials of degree \(d\ge 2\). Take the maximum \(H\) over the components. The checker establishes

\[
 \|BF(x)\|_\infty<r/2,\qquad
 q=\|I-BJ_F(x)\|_\infty+\|B\|_\infty H r<1/2.
\]

Matrix norms are maximum absolute row sums. The map \(y\mapsto y-BF(y)\) sends the closed box into itself and is a contraction. It has a unique fixed point there. The bound on \(I-BJ_F(x)\) makes \(BJ_F(x)\) invertible, hence \(B\) is invertible. The fixed point therefore solves \(F=0\). The Jacobian remains nonsingular in the box. An isolated nonsingular solution of a rational polynomial system has algebraic coordinates. This specifies the exact side without requiring a univariate minimal polynomial.

## Geometric validation at the root

The main checker verifies every wall and every unordered pair. For a contact it checks the relevant signs, or identifies an exact shared-coordinate identity. For every other inequality it tests the slack at the centre of the isolating box. Both derivatives of the rational sine and cosine with respect to the half-angle parameter have absolute value at most 2. A local coordinate varies by at most \(1.5r\). Its midpoint has absolute value below 40. These bounds give a change below \(200r\) in each world centre coordinate. A pair with a displacement component above 2 at the midpoint stays separated by the disc test. On the remaining pairs the absolute change of any projection slack is below \(2000r\), including the change in the two half-widths. The checker demands a margin above \(10000r\) for direct inequalities. The independent verifier reconstructs the polynomials from world coordinates and tests the geometry with outward-rounded interval arithmetic instead.

## Comparison with a published packing

For each public pair let \(p_{ij}\) be the largest absolute centre projection from the rational test above. If all centres are multiplied by a common positive number \(f\) and the unit squares keep their original orientations, all pairs remain separated exactly when

\[
 f\ge \max_{i<j} h_{ij}/p_{ij}.
\]

The right side is the first-contact factor. Pairs with a displacement component above 2 cannot determine any factor above 0.9. The program checks that the actual maximum exceeds 0.9. It then fits the smallest translated axis-parallel box to the contracted arrangement using the extreme vertex coordinates in both directions. The rational side is strictly smaller than the result of this contraction, and the algebraic upper endpoint is smaller still. This comparison concerns one way to tighten a packing. It makes no claim that all other changes have been exhausted.
