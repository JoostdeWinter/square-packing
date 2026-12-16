# Joining by inserting a central strip

For every integer k ≥ 18, the original mesh-16 and G70 checks from [the companion proof](../periodic/README.md) give the strict bound

$$
s(k^2+k-5)> k+\tfrac12+\frac{1}{3.884k+132.5}
> k+\tfrac12+\frac{1}{4k+131}.
$$

For instance, s(337) > 18.504941693988. The strip argument below changes the joining step. It reuses the same two prior geometric inputs. No new optimization or geometric replay is needed after verifying them.

Run `python3 -B audit.py` in this directory to check the arithmetic and `python3 -B ../periodic/local.py` to recheck the inputs. The checker uses only the Python 3.10+ standard library. The geometric replay also requires C++17 with signed 128-bit integers. Each row of `endpoints.csv` is a strict lower endpoint. It specifies k and the offset j in n = k²+k−5+j, the transition parameters in units of 1/1024, the constant term of the linear coefficient, the exact mass and the margin below n. The table contains alternatives to other methods. Check each against the public comparison separately.

## The strip lemma

Consider a board [0,L] × [0,H] with a nonnegative integrable density f. Let c = L/2 and assume that L ≥ 4. In the central band |x−c| ≤ 1 suppose the density lies between m(y) and M(y). Write V(y) = M(y)−m(y) and take V to be zero outside the board. Choose a width 0 < d ≤ 1/8 and positive parameters A, B such that

$$
 A\le\sqrt{1-d^2},\qquad
 2B\ge \frac{r(1-r)}{\sqrt{1+r^2}}+dr \quad(0\le r\le1).
$$

Take a nonnegative extra density g(y). Require, for every interval I of length A in [0,H],

$$
\int_I g\ge\max\left(\int_{I_-}V,\ \int_{I_+}V\right),
$$

where I₋ and I₊ are the immediately adjacent intervals of length B just below and above I.

Insert a vertical strip of width d at c. To its left retain f(x,y), to its right use f(x−d,y), and inside use M(y)+g(y). We claim that every contained unit square has charge at least its charge in the old board after a translation determined by its center. For center X ≤ c+d/2 use translation zero. For X > c+d/2 translate by −d in x. Both choices fit their old boards since the projection half-width is at most √2/2. Reflecting x reduces the second case to the first, with the original field reflected too.

### Charge of a horizontal slice

In the first case let [l,u] be the horizontal slice of the square at height y. Its right endpoint is at most c+d/2+√2/2 < c+1. All comparisons of possibly different densities below use old positions in [c−d,c+1].

* If u ≤ c+d, any replaced part is covered by M(y), so no charge is lost.
* If l ≤ c and u ≥ c+d, the new charge is the old integral from l to u−d plus d(M(y)+g(y)). This gains at least d g(y). Call such a slice a full crossing.
* Only slices with l > c and u > c+d can lose charge. The loss is at most d V(y). Indeed, one may cancel the common integral on [l,u−d] when this interval is nonempty. The uncancelled parts have the same length at most d, the old one with density at most M and the new one with density at least m.

### Geometry of the slices

We show that all potentially losing slices lie in one interval of height at most B next to a full crossing interval of height at least A. If there are no such slices we are done. The axis-parallel case has none because l = X−1/2 ≤ c.

Put the origin at the square center and write z = c−X ≥ −d/2. If necessary reflect the vertical coordinate, which interchanges the two adjacent interval tests. For suitable a ≥ b > 0 with a²+b² = 1, put h = (a+b)/2 and t = (a−b)/2. The vertices in these coordinates are

$$
 (-h,t),\quad(-t,-h),\quad(h,-t),\quad(t,h).
$$

These four points cover all orientations up to the stated reflection. The translated endpoints on −h ≤ y ≤ h are

$$
 l(y)=\max\left(-h+\frac ab(y-t),\ -t-\frac ba(y+h)\right),\qquad
 u(y)=\min\left(h+\frac ab(y+t),\ t+\frac ba(h-y)\right).
$$

The strip now runs from z to z+d. Define

$$
 p=t+\frac ba(h+z),\qquad q=-t+\frac ba(z+d-h).
$$

The condition u(y)>z+d implies y>q, and q+h = (b/a)(t+z+d) ≥ 0. For y ≥ q the decreasing term of l is at most

$$
 -t-\frac{b^2}{a^2}(t+z+d)\le z.
$$

Indeed the latter inequality is equivalent to t+z+b²d ≥ 0, whose left side is at least t(1−(a+b)d) ≥ 0. A potentially losing slice therefore needs y>p as well. If one exists, p<h and the decreasing term of u exceeds z+d throughout [q,p]. The increasing term of u is at least z+d there, and both terms of l are at most z. Thus [q,p] consists of full crossings. Its length is

$$
 p-q=\frac{1-bd}{a}\ge\sqrt{1-d^2}\ge A
$$

by the Cauchy–Schwarz inequality applied to (a,b) and (√(1−d²),d). Taking r=b/a, the potentially losing interval above has length

$$
 h-p=r(t-z)\le\frac12\left(\frac{r(1-r)}{\sqrt{1+r^2}}+dr\right)\le B.
$$

The last A of the full crossing interval pays for the loss in this adjacent interval. The payment is at least d times the integral of V on the potentially losing part by the choice of g. This proves the strip lemma.

## Applying the lemma twice

Use L = k+1/2, T = 116/16, and the unsupplemented Karakuş mesh-16 board from [the companion proof](../periodic/README.md). In a wall band of depth T the central tangential portion repeats with period one according to the wall matrix W. When both inward distances are at least T the density is one. On the central band |x−L/2| ≤ 1 the bounds M,m are therefore the row maximum and minimum of W, or both one beyond the wall bands. Divide the matrix entries by 10¹⁰.

Use the same end profile for g at the two ends of the transverse span, supported at distances at most T+B < 8. In the center the inserted strip has unit density. For the second insertion, this time horizontal, the same M,m,g work as functions of the distances from the left and right ends of the enlarged board. Indeed at |y−L/2| ≤ 1 the inserted vertical strip has density one since L/2−1 > 8. Outside that strip the distance to the nearer end is unchanged by the translation to the old board. The two profiles near the opposite ends are sufficiently separated that the neighboring intervals can meet at most one end profile. The arithmetic checker verifies L−16 > A+2B.

The two comparisons compose. A square on the enlarged board has charge at least that of a single translated square on the original unsupplemented board. The original geometric lemmas in the companion proof imply that this is at least one unless the translated square meets two adjacent wall bands. In that case its charge is at least 1−β with β = 0.00056. Every point then lies within T+√2 of each of the two relevant walls. The translations preserve those two inward distances. For example, a translated square meeting the left band has center at x ≤ T+√2/2, which excludes having come from the right branch whose translated center exceeds L/2−d/2. The other three walls work the same way.

Add a copy of β times the G70 measure to each corner of the enlarged board, reflecting as necessary. Its side 8.68363 exceeds T+√2. The geometric G70 proof therefore gives the requisite extra β to every affected square. This argument uses the actual covering measure with unit charge on every square it contains. The resulting density covers all unit squares on the enlarged board.

## Computing the profiles

Set P = 1024. In each trial choose an integer cap C for d ≤ C/P, and take A = a₀/P, B = j₀/P. The code checks a₀²+C² ≤ P². To verify the condition on B, partition r at i/R, R = 2048. On each bin maximize r(1−r) at the endpoint p/R nearer 1/2, bound the square root in the denominator below at i/R, and bound dr above at (i+1)/R. It suffices that

$$
 v=2j_0 R-C(i+1)\ge0,\qquad v^2(R^2+i^2)\ge P^2p^2(R-p)^2.
$$

For one end let the profile V be constant on the cells of width 1/P and zero outside that wall. The code constructs g on the same cells by visiting each length-a₀ window in increasing order and adding any deficit as far to the right as its allowed support permits. The choice of algorithm is immaterial. The final cumulative sums independently check the required inequalities for every window starting at a mesh point inside the support. Beyond that support the adjacent windows see only zero V. All three interval integrals vary affinely between successive mesh points because their lengths are multiples of 1/P. This proves the inequalities at arbitrary real positions. The other end uses the reflected profile.

## Mass and the uniform bound

Let μ be the G70 mass (less than 70), and write D = 10¹⁰ for the density scale. Let E be the integral of M on the single end band [0,T] plus the integral of g on the same end including its extension to T+B. The original wall period integrates to T. Hence, after both strip insertions and corner supplements, the total mass is

$$
 k^2+k-5-S+(2k+v)d+d^2,
 \quad v=1-4T+4E,
 \quad S=\frac{429974120139}{640000000000}-4\beta\mu.
$$

In fact the first insertion has cost d(L−2T+2E), and the second costs d(L+d−2T+2E). The initial mass follows by subtracting the four corner savings from L². The arithmetic checker sums the original corner matrix directly. Each tile must receive unit charge, and tile boundaries have area zero, so a mass strictly below n excludes a packing of n tiles. Compactness of bounded centers and orientations with closed containment and disjoint-interior constraints establishes the strict lower endpoint.

For C = 6 the computed values are a₀ = 1023, j₀ = 117 and v = 21829544919079/320000000000. Replace μ by 70 conservatively, giving a lower bound S₀ for S. Set t = 3.884k+132.5. At k = 18, 1/t ≤ 6/P and S₀t > 2k+v+1/t. The left side grows faster in k since 3.884S₀ > 2. Thus d = 1/t suffices for all k ≥ 18. The further bound by 1/(4k+131) follows by comparing denominators. For the finite table, for each stated cap the code chooses the largest permitted multiple of 10⁻¹² by exact bisection and checks that one more tick would fail. Then it takes the largest such endpoint over all the listed caps. No claim is made of optimality over arbitrary profiles.
