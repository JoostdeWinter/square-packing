# A smaller corner supplement and the gain on full crossings

For every integer \(k\ge17\) the construction gives
\[
 s(k^2+k-5)> k+\tfrac12+\frac{1}{3.06k+88}.
\]
Here \(s(n)\) is the least side of a square that can hold \(n\) unit squares with arbitrary rotations and disjoint interiors. Examples of the stronger finite calculations are \(s(301)>17.507149149662\), \(s(337)>18.506996157413\) and \(s(987)>31.505473420174\).

The geometric inputs are the Karakuş mesh-16 field and de Winter's G70 field, described with credits and integrity checks in [the base proof](../periodic/README.md). Four corner cells change, so this proof includes a fresh local geometric replay. The enlargement uses the [strip lemma](../wedge/README.md), its [one-sided variation estimate](../wedge/PHASE.md), and [parallel strips](../wedge/MULTI.md). We narrow the range of the two slice endpoints jointly, then use part of the gain on full crossings to pay for the loss.

## Reproduction

Run these commands from this directory with Python 3.10+ and assertions enabled.

- `python3 -B inequalities.py` recomputes the profiles, checks the uniform theorem and compares the 135 exact finite claims to `endpoints.csv`. The option `--plain` uses ordinary scalar sums for the profiles.
- `python3 -B checked.py` verifies the corrected corner, the unchanged low-angle and general wall cases, and G70. The Unix replay requires a C++17 compiler with signed 128-bit integers and undefined-behavior sanitizer support. Use `--stock` to substitute de Winter's original integer checker. The option `--corner-only` is a partial check that requires the other three results separately.

The table covers \(n=k^2+k-5+j\), \(17\le k\le31\), \(0\le j\le8\). It records strict endpoints, some of which other methods may improve on. Each row gives the number and first location of seams, the per-seam width cap numerator over 1024, the constant part of the linear mass coefficient, total mass and slack below \(n\).

## Modified field

Use side \(L=k+1/2\), depth \(T=116/16\) and scale \(D=10^{10}\). In the Karakuş corner array \(C\) add 460800000 to entries (33,23) and (23,33), and 128000000 to entries (36,43) and (43,36), with zero-based indices. These numbers are in units of \(1/D\) of density over cells of side \(1/16\). The added mass per corner is 0.00046. In what follows \(C\) includes these additions. The periodic wall array \(W\) stays unchanged, and the central density is one.

Let \(\beta=0.00004\). In local coordinates measured inward from a corner let \(P_0\) be the uniform measure of total mass \(1/800\) on \([123/16,125/16]^2\). Its density there is 0.08. The local corner test adds \(\beta\) everywhere plus \(P_0\) to the modified field. The contributions are additive, including where rectangles overlap. The test establishes unit charge for every tile inside the two walls with center coordinates at most \(T+3/4\). The local array extends to \(T+3/2\). Symmetry under coordinate interchange allows reduction to angles from zero to \(\pi/4\). The 84 root intervals and subdivision rules are the ones in the base proof.

Opposite wall bands are separated by at least three. A tile meeting at most one wall band has unit charge or more by the original wall proof and the unit center. If the tile meets two bands, these are adjacent and its center is within \(T+\sqrt2/2\) of both corresponding walls. All points of the tile are then within \(T+\sqrt2<8.68363\) of them. The local test shows that its charge in the modified field alone is at least one minus \(\beta\) and minus the portion of \(P_0\) inside the tile.

## Seam placement and corner recovery

Start the enlargement with only the modified field. Choose total increase \(0<d\le1/8\) and use \(N=k-16\) strips of equal width \(\delta=d/N\) in each direction. The old-board seam locations are
\[
 35/4,\quad 35/4+1,\quad\ldots,\quad 35/4+N-1.
\]
Apply them in decreasing order to enlarge the width, then in decreasing order to enlarge the height. Both wall distances at every insertion are at least \(35/4\). All seams have phase 8 on the 16-cell period starting at \(T\). A previous insertion in the same direction leaves unchanged the slab of radius \(4/5\) used for the next comparison. The extra profiles below extend to depth strictly less than \(T+1/5\), so the second direction still sees unit central density throughout its comparison slabs and the same periodic wall profiles at their ends.

At a seam \(c\), a tile with center \(X\le c+\delta/2\) compares to the untranslated tile. Otherwise it compares to the tile translated by \(-\delta\). These comparisons preserve inward distance to either wall whenever the old center is within \(T+\sqrt2/2\) of that wall. Indeed the right branch has old center greater than \(c-\delta/2\ge35/4-1/16>T+\sqrt2/2\), and the reflected argument handles the left branch. Applying this reasoning successively carries a two-band tile's inward coordinates from the original board all the way to the enlarged one.

Finally put \(P_0\) and \(\beta\) times the G70 measure in each corner of the enlarged board using inward coordinates. Every tile whose comparison reaches two bands receives its same portion of \(P_0\). It also lies inside the G70 board and gains at least \(\beta\). This proves full coverage once the seam comparisons hold.

## Accounting for full crossings

For a vertical insertion, let \(f\) denote the old density. At transverse depth less than \(T\) let \(M(y)\) be the wall-row maximum. Elsewhere set \(M=1\). In the inserted strip use density \(M(y)+g(y)\), with \(g\ge0\) chosen below. Translate the field to the right by \(\delta\) beyond the strip. The reflected branch uses the same comparison with the old row traversed in the opposite direction.

We recall the geometry of the strip lemma. Reflecting the vertical coordinate if needed, the centered tile has vertices
\[
 (-h,t),\quad(-t,-h),\quad(h,-t),\quad(t,h),
 \qquad h=(a+b)/2,\quad t=(a-b)/2,
\]
with \(a\ge b\ge0\), \(a^2+b^2=1\). Let \(r=b/a\), \(z=c-X\ge-\delta/2\), \(q_0=t-z\) and \(p=t+r(h+z)\). Write \([l,u]\) for a horizontal slice in board coordinates. A loss can occur only if \(l>c\) and \(u>c+\delta\). If such slices exist, then \(r,q_0>0\), all lie above centered height \(p\), and the interval immediately below \(p\) of length \(\sqrt{1-\delta^2}\) consists of full crossings \(l\le c\), \(u\ge c+\delta\). The losing region has height at most \(h-p=rq_0\).

On a full crossing the exact gain is
\[
 \delta(M(y)+g(y))-\int_0^\delta f(u-v,y)\,dv .
\]
On a potentially losing slice the loss is at most
\[
 \int_0^{\min(\delta,l-c)}
       \big(f(u-v,y)-f(l-v,y)\big)\,dv
\]
by the one-sided variation estimate. Thus after dividing by \(\delta\), we may bound the loss by the largest nonnegative rise between possible ordered positions, and credit the gain by \(g\) plus \(M\) minus the largest possible right-hand density.

We use the extra gain only in the last half unit of the full crossing interval. Let \(J/P\) be the bound on \(rq_0\) below. Since \(p+t=a-rq_0\ge1/\sqrt2-J/P>1/2\), the right endpoint follows the same descending edge throughout this half unit and the potentially losing region. At height \(p-w\), for \(0\le w\le1/2\), it satisfies
\[
 u-c=(1+r^2)q_0+rw .
\]
At height \(p+w\) with \(0\le w\le rq_0\), the endpoints satisfy
\[
 l-c=w/r,\qquad u-c=(1+r^2)q_0-rw .
\]

## Checking all windows with integers

Use \(P=128\) and per-strip cap \(\delta\le\Delta=C_0/1024\), where \(C_0\) is 8, 16, 32, 64 or 96. Take \(A=\lfloor P\sqrt{1-\Delta^2}\rfloor\). The angular height certificate in [the phase proof](../wedge/PHASE.md) with 2048 bins bounds \(rq_0\) in units of 1/1024. Round its largest bound upward to \(J/P\). The checker verifies \(J/P<1/5\) and the half-unit condition above.

Partition \(r\) into 24 bins \([r_0,r_1]\), and \(q_0\) into bins \([x,y]\) of width 1/64 in \([0,1]\). Clip the latter upper bound at \((1-r_0)U/2+\Delta/2\), where \(U\ge1/\sqrt{1+r_0^2}\) is an upper rational approximation checked by squaring. This covers all \(q_0=t-z>0\). Write \(D_0=(1+r_0^2)x\), \(D_1=(1+r_1^2)y\).

On each band \(w\in[w_0,w_1]=[i/P,(i+1)/P]\) below \(p\), the distance \(u-v-c\) lies in
\[
 [\max(0,D_0+r_0w_0-\Delta),\ D_1+r_1w_1].
\]
Above \(p\), only bands with \(w_0<r_1y\) need to be considered. There the paired distances \(l-v-c\) and \(u-v-c\) belong respectively to
\[
 [\max(0,w_0/r_1-\Delta),\ \min(y,w_1/r_0)],\qquad
 [\max(0,D_0-r_1w_1-\Delta),\ D_1-r_0w_0].
\]
Omit \(w_1/r_0\) when \(r_0=0\). For any such range \([u_0,u_1]\), inspect successive cells from index \(\lfloor16u_0\rfloor\) through \(\lceil16u_1\rceil-1\) measured away from the seam. Endpoints have zero measure in the integrations. A strictly positive rise requires the second cell to follow the first. Outside wall bands the extra gain and loss are both zero.

Use a window of length \(A/P\) ending at \(p\), or starting there after vertical reflection. For each pair of bins, both seam directions and both vertical orientations, sum the upper loss bounds over the neighboring bands and subtract the lower extra gains inside the window. The required integral of \(g\) over the window is the maximum of zero and all these net demands. Every window in the board is tested. The window and both adjacent regions together span less than \(5/2\), so the two wall bands cannot both affect the demand. One end profile and its reflection suffice.

The checker constructs a nonnegative profile on steps of \(1/P\), supported to depth \(T+J/P\). It visits successive windows starting at each mesh point, filling any deficit as far right in the window as the support allows. It then verifies the inequalities again by prefix sums. Beyond this support no positive demand can occur from that end. All row boundaries, window lengths and band offsets are mesh-aligned. For each fixed comparison, the integrals vary affinely between successive mesh positions of the window, so the checks cover every real position.

The default code packs one signed sum per window into 48-bit lanes with bias \(2^{47}\). There are fewer than \(P\) terms per sum and \(2P\max W<2^{47}\) in integer density units. No carry or borrow crosses lanes. The `--plain` option evaluates the same sums without packing.

## Mass and strictness

Let \(\mu<70\) denote the G70 mass and let \(E\) be the integral of \(M\) over one wall band plus the integral of the associated end profile \(g\), including its extension. The unchanged wall period integrates to \(T\). The width increase costs \(d(L-2T+2E)\) and the height increase costs \(d(L+d-2T+2E)\). Thus the final mass is
\[
 k^2+k-5-S+d(2k+v+d),\qquad
 S=4\left(T^2-\frac{\sum C}{16^2D}-\frac1{800}\right)-\frac{21}4-4\beta\mu,
 \qquad v=1-4T+4E .
\]

Replacing \(\mu\) by 70 gives the lower bound \(S_0=418428520139/640000000000\) for \(S\). With cap numerator 8, the integral of \(g\) at one end is \(245284831369/128000000000\) and \(v=9190964144689/160000000000\). Put \(t=3.06k+88\). At \(k=17\), \(1/t\le8/1024\) and \(S_0t>2k+v+1/t\). Since \(3.06S_0>2\), both inequalities persist for larger \(k\). Taking \(d=1/t\) proves the desired mass inequality for all \(k\ge17\).

For the finite table the arithmetic uses the actual G70 mass. Exact bisection finds the largest multiple of \(10^{-12}\) meeting each cap and strict mass test, with an explicit one-tick negative check, then keeps the strongest of these choices. A total mass below \(n\) excludes a packing since the tile boundaries have zero area and every tile requires unit charge. Compactness of the bounded pose space and closedness of containment and disjoint-interior constraints give the strict lower endpoints.
