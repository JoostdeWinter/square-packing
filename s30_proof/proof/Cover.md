# The 33-mark covering lemma

**Claim.** Every closed unit square in $[0,6]^2$ contains at least one of the following marks of Bentz. On row $r=0,\ldots,5$ the height is $7/8+17r/20$. Even rows have abscissae $1,\ldots,5$ and odd rows have abscissae $1/2,3/2,\ldots,11/2$.

This also applies to any concentric container of side at most six. For a packing of pairwise disjoint **closed** tiles, choosing a mark in each tile gives distinct marks. If only disjoint interiors are assumed, this last inference needs a separate argument, such as enlarging a packing from a strictly smaller container and taking concentric unit tiles.

Run the standalone checker from this directory with Python 3. It reads no input files and uses only integer arithmetic.

    python3 cover.py
    PASS marks=33 intervals=73 max_depth=9

## Coordinates

Quarter turns of a tile's frame and reflection of the whole configuration in $x=3$ reduce the orientation to $0\le\theta\le\pi/4$. The reflection preserves the mark set. At $\theta=0$ the centre is in $[1/2,11/2]^2$. The nearest row is at distance at most $17/40$ and a mark in that row is within $1/2$ horizontally. For $\theta>0$ the checker covers $0<t\le 5/12$ for $t=\tan(\theta/2)$, since $\tan(\pi/8)=\sqrt2-1<5/12$.

Translate the origin to $(3,3)$ and multiply both coordinates by $40$. The container is $[-120,120]^2$, the tile has half-side $20$, and the mark heights are $34r-85$. For positive $m$, put

$$
c=m^2(1-t^2),\qquad s=2m^2t,\qquad d=m^2(1+t^2),\qquad w=c+s.
$$

Thus $c/d=\cos\theta$, $s/d=\sin\theta$, and $c^2+s^2=d^2$. Use the coordinates

$$
X=cx+sy,\qquad Y=-sx+cy.
$$

A tile contains mark $i$ precisely when its centre in these coordinates belongs to the closed rectangle of half-width and half-height $20d$ about the transformed mark. Denote the rectangle by $[\ell_i,h_i]\times[b_i,e_i]$.

Write $A=120d-20w$, $C=Ad$, $B=Aw$. The original centre coordinates satisfy $|x|,|y|\le A/d$ because the tile extends $20w/d$ in each coordinate. Hence the transformed centre satisfies

$$
|cX-sY|\le C,\quad |sX+cY|\le C,\quad |X|,|Y|\le B/d.
$$

The first two inequalities describe the allowed region exactly, by inversion. The last two follow by projection.

## Verifying a parameter interval

For $t\in[a/m,b/m]$, write $t=(au+bv)/m$ with $u,v\ge0$ and $u+v=1$. The checker stores homogeneous polynomial coefficients in descending powers of $u$. For example, $c=m^2(u+v)^2-(au+bv)^2$ has the coefficients $(m^2-a^2,2m^2-2ab,m^2-b^2)$. The function *product* multiplies quadratics by convolution. The test *ge* compares corresponding coefficients. When it passes, the inequality holds everywhere on the interval because each monomial is nonnegative.

The checker proposes a sequence of vertical lines. On the interval starting at zero it uses the moving edges $\ell_i,h_i$. Elsewhere it replaces each quadratic $(f,g,h)$ by the constant $\max(f,g/2,h)$ for left edges and $\min(f,g/2,h)$ for right edges. Each middle coefficient is even. A constant $k$ is represented by $(k,2k,k)$. The lines are sorted at the midpoint.

The proof needs no assumption that this order persists. The first and last lines are checked to enclose $[-B/d,B/d]$. Fix $t>0$ and an interior centre with $X$ off all the lines. Take the first line $R$ to its right. The preceding line $L$ must satisfy $L<X<R$. This step cannot have been skipped by any of the three tests $L\ge R$, $dL\ge B$ or $dR\le-B$.

For each such step, take only marks verified to have $\ell_i\le L$ and $R\le h_i$. These are the active marks. The two wall inequalities imply

$$
cL-C\le sY\le cR+C,\qquad -sR-C\le cY\le -sL+C.
$$

Start a graph search at all active marks whose bottom endpoint $b_i$ is certified at or below every possible $Y$ by at least one of

$$
db_i\le -B,\qquad sb_i\le cL-C,\qquad cb_i\le -sR-C.
$$

Join active marks when $e_i\ge b_j$ and $e_j\ge b_i$ are both certified. Accept the step only when the search reaches a mark with at least one of

$$
de_i\ge B,\qquad se_i\ge cR+C,\qquad ce_i\ge -sL+C.
$$

All three multipliers $d,s,c$ are positive for the parameters in question. The intervals along the resulting path have a connected union reaching from at or below $Y$ to at or above $Y$. Some active rectangle therefore contains the centre.

The tested interior centres are dense in the allowed region for each fixed $t>0$. The finite union of closed rectangles also covers the omitted lines and boundary. If a parameter interval fails any check, *sweep* bisects it and requires success on both closed halves. Exhausting the depth limit raises an error. The successful run covers the whole root interval $[0,5/12]$, with the axial case justified separately above.

## Provenance and checks

The mark pattern and the idea of sweeping in the tile frame with a rational half-angle parameter are described in [de Winter's account of the covering check attributed there to wlo2](https://github.com/JoostdeWinter/square-packing/blob/main/s31_chords_dec20/PROOF.md). This implementation uses its own moving and fixed sweep lines, wall inequalities and overlap graph. It needs no external certificate.

As a diagnostic, deleting each of the 33 marks in turn made the checker reject all 33 modified inputs. These tests are separate from the proof.
