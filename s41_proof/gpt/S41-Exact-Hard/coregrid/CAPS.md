# Eliminating the upright neighbours in the united region

Assume a packing inside a centred square of half-side at most \(H\), where \(3.46\le H\le 3.46335\). Assume the labelled centres and orientations belong to the supplied enclosure in `united/E.remain`. We can use \(H\) itself for every wall. Generation of this enclosure belongs to the preceding stage.

Use the zero-based labels in the united files. Write \(P_i\) for a centre, \(n_i=(c_i,s_i)\) for the unit normal specified below, and \(J(x,y)=(-y,x)\). For a specified target \(T\), define A by

\[
 n_i\cdot(P_i-T)+1/2\le0.
\]

The following table gives the results in the original board coordinates. Here \(e_i=(\cos\theta_i,\sin\theta_i)\) at the positive tilted angle.

| Pair | Normal | Target | Necessary condition |
|---|---|---|---|
| 26, 14 | \(e_{26}\) | \((H-1,H-5)\) | A |
| 26, 8 | \(-Je_{26}\) | \((H-1,1-H)\) | A |
| 30, 22 | \(e_{30}\) | \((H-3,H-4)\) | A |
| 36, 25 | \(e_{36}\) | \((H-5,H-1)\) | A |
| 38, 24 | \(e_{38}\) | \((H-4,H-2)\) | A or B |

Here B says the rightmost vertex of 38 has x coordinate at most \(H-4\). If A fails, that vertex must also lie strictly above \(H-2\). For \(H\le6.92669309446881/2\), B requires one of the zero-based angle bins **86 to 91** inclusive. The lower-left vertex of 31 in its own axes has y coordinate at least \(1-H\). The upper-right vertex of 27 in its own axes has y coordinate at most \(H-4\).

The function `checkcaps` in `check.py` invokes the exact interval tests in `caps.py`. Printed decimals are diagnostic approximations.

## Coordinates and chord counts

For the second row of the table reflect the entire picture in the horizontal axis. For the third row interchange the two coordinates. In each resulting picture the target lies at \((H-m,H-n)\) and the normal has positive components \((A_x,A_y)\). Here \(m\) and \(n\) are the lengths of the row and column in the following table, including their first square.

| First square | Row to right | Column to top |
|---|---|---|
| 8 | 8 | 8 |
| 14 | 14 | 14,13,12,11,10 |
| 22 | 22,21,20,19 | 22,18,13 |
| 24 | 24,20,16,11 | 24,23 |
| 25 | 25,23,19,15,10 | 25 |

An upright square can rotate independently. For the upright labels used here the checker verifies that each bin index is below 48 or at least 144. In the latter range subtract a quarter turn from the angle. This changes neither the square nor its centre. On each resulting bin cosine and sine are monotone, with rational endpoints from the half-angle formula. The checker uses intervals enclosing both coordinates and both components of the first unit normal, with signs and coordinate order adjusted for any reflection. Denote its actual centre by \((x,y)\), its angle by \(\phi\), and write \(c=\cos\phi, s=\sin\phi, p=\tan\phi, h_p=\sec\phi-1\). A horizontal line at signed height \(d\) above its centre has a chord of length \(\sec\phi\) centred at \(x-pd\) whenever \(|d|<(c-|s|)/2\). A vertical chord at signed horizontal offset \(d\) is centred at \(y+pd\). These formulas follow from the face equations.

For each row and column above, take both lines offset by ±0.20 from the first square's centre. The checker verifies the full chord criterion for every member. The chords occur in the listed order since the orientations have \(|p|\le0.30\), their midpoints shift by less than 0.15 and successive centres differ by more than 0.30 along the chain. The open chords are disjoint. Counting the first half-chord, then at least a unit per remaining member to the wall, gives

\[
 x\le T_x+1/2-.20|p|-h_p/2,\qquad
 y\le T_y+1/2-.20|p|-h_p/2.
\]

The lower-left corner \(C=(x-(c-s)/2,y-(c+s)/2)\) therefore satisfies \(n_i\cdot(C-T)\le0\). Indeed \(h_p\ge1-c\), \(|s|\le|p|\) and the checker verifies \(|A_x-A_y|\le.40(A_x+A_y)\).

For 26 against 14 or 8, and for 36 against 25, the checker verifies

\[
 |Jn_i\cdot(C-P_i)|<1/2,\qquad n_i\cdot(C-P_i)>0.
\]

The corner cannot be interior to i. Hence \(n_i\cdot(C-P_i)\ge1/2\), giving A.

## A row bound all the way to its nominal lower edge

For rows starting at 22 and 24 we need one additional estimate. For **every** member of each row take the column from that square to the top, listed in row order below.

* For 22 use (22,18,13), (21,17,12), (20,16,11), (19,15,10).
* For 24 use (24,23), (20,19), (16,15), (11,10).

The checker verifies full vertical chords through the first centre of each column. All these columns contain the same number of squares in a given row. With the common baseline \(Y_0=T_y+1/2\) and \(Y=y-Y_0\), counting to the wall and using the supplied centre and angle bounds gives

\[
 -1/4\le Y\le-h_p/2,\qquad |p|\le1/4.
\]

Put \(p_+=\max(p,0)\) and define

\[
 F=x+pY+p_+/2-h_p/2.
\]

**Claim.** For successive members j and k, \(F_k-F_j\ge1\). For the last member, \(F\le H-1/2\). Thus the first satisfies \(F_j\le T_x+1/2\).

For the last member use \(x\le H-(c+|s|)/2\). Twice the remaining slack is at least

\[
 c+|s|-1+h_p-p_+-2pY .
\]

For \(p\ge0\) this is at least \((1+p)(c+1/c-2)\). For \(p<0\) it equals \(c+1/c-2+|p|(c+2Y)\). Both bounds are nonnegative.

For a pair write \(p=p_j,q=p_k,d=q-p\), and use \(c_p=1/\sqrt{1+p^2}\) and similarly for q. The separating-axis theorem for convex polygons says the separating normal can be an edge normal of one square. In this application it follows also from the edges of the Minkowski difference of the two squares. A unit square has half-width at least 1/2 in any unit direction. The checker verifies that the two perpendicular projections of the centre difference have absolute value below 1 and both forward projections are positive. Thus only the two rightward normals are candidates. Let a denote the slope of the separating square and b the other slope, taking \(Y_b\) from the corresponding other square even in a tie.

Set \(\delta=|\phi_k-\phi_j|\) and \(\lambda=\tan(\delta/2)\). Then

\[
 \lambda=\frac{|d|}{\sqrt{(1+p^2)(1+q^2)}+1+pq}\le |d|/2,
\]

since the square root is at least \(1-pq\). Dividing the required separation \((1+\cos\delta+\sin\delta)/2\) by \(c_a\) gives

\[
 x_k-x_j+a(y_k-y_j)\ge1+h_a+c_b(1-\lambda)|d|/2.
\]

Therefore twice \(F_k-F_j-1\) is at least

\[
 2h_a+h_p-h_q+c_b(1-\lambda)|d|+2Y_b d+q_+-p_+ . \tag{1}
\]

Here \(c_b(1-\lambda)>0.72\). For \(d\ge0\), the function \(p_+-h_p\) is increasing, and \(2Y_b\ge-1/2\), so (1) is nonnegative. For \(d<0,p\le0\), use \(h_q-h_p\le |d|/4\) by the derivative bound on this slope range, and \(2Y_b d\ge0\).

It remains to consider \(d<0,p>0\). Let \(r=(-q)_+\). Because \(c_b-2Y_b\ge c_b+h_b\ge1\) and \(q_+-p_+=-|d|+r\), (1) is bounded below by

\[
 2h_a+h_p-h_q+r-c_b d^2/2 . \tag{2}
\]

Use \(c_p p^2/2\le h_p=p^2/(\sqrt{1+p^2}+1)\le p^2/2\). When \(q\ge0\), \(|d|\le p\). If a is p, then \(3h_p-h_q\ge2h_p\ge p^2/2\). If a is q, then \(h_q+h_p\ge c_p p^2/2\), with \(b=p\). Thus (2) is nonnegative. When \(q<0\), \(d^2\le p^2+3r/4\) and \(h_q\le r/8\). For a equal to p, use \(3h_p\ge p^2/2\), and for a equal to q use \(h_p\ge c_p p^2/2\). The spare term r pays both \(r/8\) and \(3r/8\). This proves the claim.

## The two potentially ambiguous contacts

The same projection tests leave only the forward tilted normal or the first upright square j's right normal. A tilted separator gives \(n_i\cdot(C-P_i)\ge1/2\) and hence A directly.

For the other separator let W be the rightmost vertex of i in the transformed coordinates. It lies on the face with normal \(n_i\). The checker verifies \(W_y\le Y_0\) and \(A_y/A_x>1/4\). Separation requires

\[
 W_x\le x_j+p(y_j-W_y)-(1+h_p)/2
 \le T_x+p(Y_0-W_y)-p_+/2 .
\]

If \(W_y\ge T_y\), this implies B. If \(W_y\le T_y\), it implies \(n_i\cdot(W-T)\le0\), which is A. In the 30,22 case the checker gives \(W_y<T_y\) on the supplied enclosure, so A always holds. For 38 it gives the remaining B bins by adding the minimum centre x coordinate to half the minimum of cosine plus sine. The latter minimum occurs at a bin endpoint by concavity.

## The two horizontal caps

For 27, take the vertical line through its upper-right corner. This crosses 18,17,16,15 in full chords in order and the corner lies below the midpoint of the first chord. All these premises are checked. Counting the four chords towards the wall gives the cap \(y\le H-4\).

For 31, write W for its lower-left vertex and \(\tau=\tan\theta_{31}\). Write \((x,y),c,s\) for square 5. Using each of its bins separately, the checker verifies \(0<W_x-x\le c/2\). The only possible separating face normals from 5 to 31 are the upward normal of 5 and the right normal of 31, again by the projection test.

The first gives \(W_y\ge y+1/(2c)+(s/c)(W_x-x)\). Since \(y\ge-H+(c+|s|)/2\), this is at least \(-H+(c+1/c)/2\ge1-H\).

For the other axis, compare W to the upper-right corner \(Q\) of 5. Separation implies

\[
 W_y\ge Q_y+(Q_x-W_x)/\tau
 \ge -H+c+\max(s,0)-s/(2\tau).
\]

The checker gives \(.58\le\tau\le1.06\). If \(s\ge0\), use \(1-c=s^2/(1+c)\le.026s\) and \(1-1/(2\tau)>.026\). If \(s<0\), use \(1-c\le.104|s|\) and \(1/(2\tau)>.104\). This proves \(W_y\ge1-H\) also in this case.
