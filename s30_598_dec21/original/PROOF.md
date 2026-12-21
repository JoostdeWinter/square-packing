# Excluding smaller containers for 30 unit squares

Write $s(30)$ for the least side of a square containing 30 arbitrarily oriented closed unit squares with disjoint interiors. A six by six grid gives $s(30)\le 6$. Here we describe the lower-bound calculation, including the interpretation of a nonzero margin. This text adapts the argument in [the 31-square chord check](https://github.com/JoostdeWinter/square-packing/tree/a51d037df0225d20bf66aacc366a699c66cc72d4/s31_chords_dec20). See SOURCES.md for dependencies, authors and changes.

## 1. The finite problem

Use $D=10^6$ coordinate units per unit length and $U=6D$. Let $g$ be the **largest** value in the gap column of a complete successful schedule and let $L=6-2g/D$. Suppose there were a packing at some side $s<L$. Scale it by $L/s$ and place the enlarged board centrally in the six by six square. Inside each enlarged tile take the closed concentric unit square with the same orientation. The new closed squares are at positive distance from one another and strictly inside the open central square of side $L$. In particular they satisfy every smaller wall margin used in the schedule. This is the only step that needs slack in $s$. In the notes below, a distance is in ordinary unit lengths unless a factor of $D$ or integer coordinate units is indicated.

Take the 33 marks of Bentz, in rows indexed by r from 0 to 5. Their heights are 7/8 + 17r/20. On even rows x runs from 1 through 5 in unit steps. On odd rows x runs from 1/2 through 11/2 in unit steps.

The exact rational check by wlo2, data/cover6.py, proves that every closed unit square in the container contains a mark. In the square's own frame this asks whether the axis-aligned squares of half-width 1/2 around projected marks cover the allowed centres. Reflection reduces the angles to [0,π/4]. For t = tan(θ/2) near zero, order comparisons in a sweep are polynomial signs checked by Bernstein bounds. The endpoint t = 0 follows by continuity and closedness. On the other subintervals a fixed inner square in the middle frame is used over a whole interval and the allowed centre box is enlarged. The successful sweep and strip pieces cover [0,5/12], which includes [0,√2−1]. The checker uses rational arithmetic.

Assign each square a nearest mark in the maximum norm of its own frame, breaking ties arbitrarily. Its distance is at most 1/2, so the assigned marks are distinct. A tile below means the square assigned a given mark. There are **three** vacancies. For mark $i$ let $u=\lfloor i/3\rfloor$ and $j=i\bmod 3$. Its coordinates are $((u+1)/2,7/8+(17/20)(2j+1-(u\bmod 2)))$. Reflection across $x=3$ sends $i$ to $3(10-u)+j$. It preserves nearest-mark assignments, with any ties carried along.

There are $\binom{33}{3}=5456$ vacancy sets. Of these, $15\cdot3+1=46$ are fixed under reflection. One has all three vacancies on the axis. The other 45 contain one of the 15 reflected pairs and a vacancy on the axis. This gives $(5456+46)/2=2751$ orbits. Both programs independently enumerate them in increasing order of the smaller **occupied** mask in each orbit, with the low bit denoting mark 0. For the 45 fixed masks having an occupied axial mark, choose the first occupied mark among 16, 15, 17. Reflect if needed so that its owner's centre satisfies $x\le 3$. No other class receives this cut.

The mark condition is imposed after this scaling and assignment. One cannot infer that the same assignment works again after a second dilation or after changing the marks.

## 2. Certified start and changes of angular mesh

Represent an angle up to a quarter turn by $t=\tan(\theta/2)\in[0,1]$ and frame

$$
u(t)=\frac{(1-t^2,2t)}{1+t^2},\qquad v(t)=(-u_y,u_x).
$$

For tile $i$ in angular interval $k$, $P(i,k)$ is a convex outer enclosure of its possible centres. Real coordinates and angles vary continuously. The integers on polygon vertices only set the rounding precision. A tile that loses all its angular intervals is impossible.

The supplied initial-64 table is checked against cert-64 using start.py. Only the marks and the outer centre polygons enter the new geometry program. The original core and axis records are skipped. The verifier checks the header, marks, integer range, convex polygon orientations and inclusions, and exhausts both files. The following justify the checks.

* A valid initial row a·p ≤ c holds on the centre box allowed by the walls, or on every rotated square of possible centres about the owned mark M. For the box, take the largest value of a·p on the box with margin D(u_x+u_y)/2. For the mark, substitute the four corners M + D(±u ±v)/2. Clearing the positive denominator gives quadratics. Check both endpoints and any interior minimum.
* A nearest-mark split chooses a competitor Z and one signed frame normal a. Check a·(Z−M) > 0 at both endpoints. If (b−a)·p < b·Z−a·M for all three other signed normals b at both endpoints, then b·(p−Z) < a·(p−M) for all four normals throughout the bin. Indeed, the frame at an intermediate angle is a nonnegative linear combination of the endpoint frames with the same coefficients for every turn. This would make Z strictly nearer. Hence the six weak reverse inequalities, taken as alternatives, cover every legitimate centre, including ties. These are exactly the six children in start.py.
* For every edge of the rational intermediate polygon, each terminal certificate gives a nonnegative linear combination of two rows implying its inequality, or a nonnegative combination of three rows giving 0 ≤ a negative number. Cramer's rule with signed determinants checks the multipliers by integer cross multiplication. All edges together imply containment in that polygon. It lies inside the supplied outer polygon by a vertex check. For each polygon all of its vertices lie on the inner side of every listed edge, and successive turns are strict, so the listed edges describe its convex hull.

The initial table has 64 uniform intervals in $t$. The new outer mesh supports 48, 56 or 64 **nonuniform** intervals with breakpoints from 0 to 256 divided by 256. The program checks strict ordering and both ends. For each new interval take the hull of all old polygons whose open parameter intervals intersect its interior. Their closed parameter intervals cover the entire new interval, including endpoints. An old interval merely touching a new endpoint from outside is unnecessary. The same argument includes the two ends of the chart. Clip to the walls using the active margin in the row plus a lower bound for half the tile width. The width is proportional to $u_x+u_y$ and has a minimum at an endpoint.

## 3. Exclusion by other squares and marks

The pair argument is rule R4 of wlo2's ENGINE_SPEC §5.4, originating in the 18-square kernel by Mira Cult. For bin $k$ write $E(k)$ for the two endpoint normals and their quarter turns. There are $4B$ different rays on a mesh of $B$ bins. At a knot $j/G$ with $G=256$ use the integer representative $(G^2-j^2,2Gj)$ and its turns. At 1, use the quarter turn of the representative for 0. Scaling the inequality by a positive constant does not affect its direction. Floor operations below always use the chosen representative.

For a centred square with frame u,v put

    H(n) = (D/2)(|n·u| + |n·v|).

For each ray n, λ(k,n) is the floor of the smaller endpoint value of H over bin k. This lower-bounds the support throughout the bin. The absolute-value signs do not switch in its interior, since n itself is an endpoint direction modulo a quarter turn. Between endpoints the support is a positive sine-cosine sum with second derivative equal to its negative, hence concave. For n in E(k), also set w(k,n) = floor((D/2)n·μ), where μ is the unit normal for the midpoint in t turned like n. This μ is common to the two endpoints of a turned bin.

Fix source tile j and target tile i in bin k. For every live source bin l put m(l,n) = min over p in P(j,l) of n·p. Construct a forbidden **open** region for the target centre x by intersecting the inequalities below for every live l.

| Directions | Required strict inequality inside the forbidden region |
| --- | --- |
| n in E(l) | n·x < m(l,n) + w(l,n) + λ(k,n) |
| n in E(k) | n·x < m(l,n) + λ(l,n) + w(k,n) |
| l = k and n in E(k) | n·x < m(k,n) + 2w(k,n) |

Arcs::start groups the minima in the first two rows as T and A, respectively. C supplies the last row. Arcs::make uses the smallest applicable offset.

To see why a true centre x is outside, take the actual source bin l and centre y. Two disjoint closed squares are strictly separated along a side normal e of one square, oriented from source to target. Indeed the difference polygon of two centred squares has only edge directions from those squares, and x−y lies outside that polygon. Let the square owning the normal have bin b, and let G be the support of the other square. Then

    e·(x−y) > D/2 + G(e).

Write e as a nonnegative combination of the two integer endpoint normals of its turned bin. When l differs from k, G is linear on this wedge because its changes of sign are outside the open wedge. The corresponding first or second row above implies at both endpoints n that n·(x−y) < (D/2)n·μ + G(n). Combining gives e·(x−y) < (D/2)e·μ + G(e) ≤ D/2 + G(e), a contradiction. When l = k, combine the third row instead to get e·(x−y) < D e·μ ≤ D. Every square has support at least D/2 in a unit direction. Both cases contradict separation.

## 4. Enclosure and acceleration

**Removal.** Keep every vertex of the target polygon outside or on the boundary of the forbidden region. On each edge with one strictly inside endpoint, retain the first exit towards the outside endpoint. The convex hull of these points contains the entire allowed remainder. For each closed complementary half-plane, the clipped polygon has old surviving vertices and intersections on old edges. If both endpoints survive, their entire segment is in the hull. If one survives, the segment from its first exit to that endpoint is included. Two interior endpoints cannot yield such a clipped point. This also handles a point or a segment. Enclose each rational crossing by the corners of its coordinate-wise floor/ceiling box before taking the integer convex hull. Boundary-only intersections survive. A simple coordinate cut uses the same outward rounding.

**Redundant planes.** The default Arcs::coarse filter considers three ordered rays a,b,c spanning less than a quarter turn. Write n_b = α n_a + β n_c with α,β > 0. A direction b may be omitted when

    T_b − 1 ≥ α T_a + β T_c.

Restore it if the target bin lies in the angular sector from a to c modulo quarter turns. Always retain all target endpoint directions. For any other bin, each of its two endpoint supports is linear throughout that sector. Their minimum is positively homogeneous and concave there. Thus λ(k,n_b) ≥ αλ(k,n_a)+βλ(k,n_c)−1 after flooring. Adding the two estimates shows that the strict constraints in a,c imply the one in b, including any tighter constraints in a,c. Induction in reverse deletion order covers subsequent omissions. The determinant test uses integer cross products. The option --plain instead tests every finite plane and bypasses this filter.

**Scheduling.** Distance filters, early skips, queued sources, thresholds and round limits only omit potential reductions. Omitting an entire update preserves an outer enclosure. A child copies its parent's tile before changing it. The ordering scores and other floating-point choices select lines or splits only. A timeout, missing direction for a needed split, node limit or exhausted depth cannot certify a class.

**Foreign marks.** If mark $M$ is assigned to another tile, the target cannot contain $M$, even on its boundary. Thus we can remove the region defined by all strict inequalities $n\cdot(x-M)<w(k,n)$ for $n\in E(k)$. A separating side normal for the point is a nonnegative combination of two endpoint normals. The same combination of these inequalities would contradict that separation. Omitting remote marks is safe.

**Local refinement.** On some nodes the checker subdivides the surviving bins of a selection of tiles into one, two or four equal parts. Their endpoints lie on the mesh of denominator 1024. The number of parts depends only on the parent interval and the mesh in use. Every selected tile therefore uses the same subdivision for the same parent. The subintervals have disjoint interiors or are identical, as required in the proof of R4. Initialize each part with its parent's polygon, clipped again at the walls. Apply R4 among selected tiles. Ignoring pairs with unselected tiles weakens the deduction. Take the convex hull of the surviving polygons within each parent before returning to the outer mesh. The fine support table is indexed by the endpoint of the source ray and the other subinterval. Rotating that ray by a quarter turn leaves the square support unchanged. The plain mode recomputes these cached values.

**Arithmetic.** Every centre coordinate is in $[0,6000000]$. The largest representative normal has components of absolute value at most $2\cdot1024^2=2^{21}$, and the doubled-denominator midpoint frame has numerator components bounded by $2^{23}$. Centre determinants are at most $7.2\cdot10^{13}$ in absolute value. Centre projections have magnitude at most $2.52\cdot10^{13}$ and finite offsets are below $3\cdot10^{13}$ in magnitude. The unused-direction sentinel is $2^{56}$. The coarse chord-depth numerator is bounded in absolute value by $5\cdot(2\cdot256^2)^2D$. Every large product for fine support numerators, fine midpoints, crossing comparisons, interpolation and plane implication uses signed 128-bit arithmetic. Integer projection and determinant evaluations use signed 64-bit arithmetic. The chain tests use slopes in thousandths with 128-bit multiplication for squared bounds, normalized costs and the range comparison. In the fine update a score has at most 128 contributions each at most 12 million, inside the signed 32-bit range. The optimized vector test discards a plane from the forbidden intersection only when the maximum of its left side on the entire current bounding box is strictly below the right side. The scalar mode bypasses that prefilter. Polygon size excess in the removal routine raises an exception. The cover and starting certificates use Python integers and rational arithmetic.

## 5. Escape from six unit chords

The chord condition comes from wlo2's band guard. Branching on the first exception follows issue 1355.

For an angle θ put c = cos θ, s = sin θ, w = c+s. For a horizontal or vertical line at distance d from the centre of a unit square, the chord length inside the square, when positive, is

    min(1/max(c,s), (w/2−d)/(sc)).

Intersect the two intervals cut out on the line by the frame inequalities to obtain this formula. For an axial square use length 1 when d < 1/2. Hence length at least 1 is guaranteed for

    d < H(θ) = w/2 − sc = (1+w−w²)/2.

Since H decreases as w increases from 1 to √2, take h(k) = floor(D min H) at the larger-w endpoint of each bin, or 207106 for the bin containing π/4. The latter is floor(D(√2−1)/2). This is a sufficient half-width. Six disjoint closed chords of length at least one cannot fit on a line of length six, since there must be positive gaps.

For the projected coordinate of a tile, let [L(k),R(k)] be its polygon projection in each live bin. Its guaranteed interval of line positions is

    ( max_k (R(k)−h(k)), min_k (L(k)+h(k)) ).

The sweep in cap5 closes a state on a six-fold overlap. End events precede start events at a tie. If five intervals cover an open interval (a,b), the centre coordinate of a sixth tile in bin k must avoid (a−h(k), b+h(k)). Where only one side can survive, clip to that side. When both sides can survive the checker can safely keep both in one convex enclosure.

**The main branching rule** locates the first exception to a six-tile chord condition. Select a line v and six distinct occupied tiles. In each bin of each tile cover the whole coordinate axis by three closed alternatives, with p in integer coordinate units but allowed to be real.

| Alternative | Constraint |
| --- | --- |
| Low | p ≤ v−h(k)+1 |
| Central | v−h(k)+1 ≤ p ≤ v+h(k)−1 |
| High | p ≥ v+h(k)−1 |

The central strip guarantees the strict chord condition. The one-unit inset and shared endpoints leave no gap. Try both side alternatives for the first tile, then keep it central for all remaining trials. Repeat for the next tile. A tile already forced at v needs no exception. If all six stay central, check distinctness, occupancy and strict containment explicitly, then close by the chord argument. If a cut empties a tile it closes immediately. When this choice is ineffective, an ordinary coordinate split p ≤ v or p ≥ v covers all possibilities. Every recursive branch either closes or makes the run fail.

## 6. How forced chords constrain a wall distance

For each 64-bin class, take one possible target bin and measure longitudinal position $x$ from the left wall of the outer board. The other coordinate is $y$. Interchange or reverse axes to treat the remaining walls. Write $g_i$ for the current row's gap in integer units. Use a second tile as a predecessor when both tests below hold.

1. Its closed guaranteed interval of horizontal line heights contains the whole possible range of target $y$ in this bin.
2. Its maximum possible centre abscissa is at most the target's minimum possible abscissa plus $0.290$.

Only intervals of positive length enter this test. Their endpoints are valid by closedness. For angles off the axes the chord formula includes equality at the depth limit. At an axial boundary the square's closed edge itself has length one.

On any of these lines the predecessor's chord has length at least 1 and lies within distance $1/\sqrt{2}$ of its centre. Its left endpoint is therefore at most $x_j+1/\sqrt{2}-1 < x_j-0.292$, where $x_j$ denotes its centre abscissa. This lies strictly to the left of the target abscissa. At any transverse shift at most $1/2$ from the target centre the target chord contains this centre's abscissa, by the inscribed disk. The predecessor must lie before that chord. The reversed test gives successors. If a tile is both a predecessor and a successor the state is already impossible. Otherwise five or more of them in total exclude the bin by using the line through the target centre, where its own chord has length at least 1.

Suppose $l$ predecessors were found. Let $T$ be the minimum spare distance between the target's possible height range and either endpoint of any of these predecessor intervals, capped at $1/2$. Measure $T$ in ordinary unit lengths here. For the target's actual angle let $c\ge s\ge0$ denote the larger and smaller absolute components of its side direction. Shift from the target centre towards the height of its leftmost vertex by $\min(T,(c-s)/2)$. The accessible leftward reach on that line is

$$
R=\min\left(\frac{c+s}2,\frac1{2c}+\frac{s}{c}T\right).
$$

Indeed the side ending at that vertex has leftward reach $1/(2c)+(s/c)d$ at shift $d$ up to the vertex. At the axial orientation use the vertical edge. All $l$ predecessor chords still precede the target, so its abscissa in integer units is at least $g_i+lD+\lfloor DR\rfloor$. Both terms in the minimum are nondecreasing as the acute tilt to the nearest axis increases up to $\pi/4$. The bin endpoint with smaller $c+s$ therefore gives a valid lower bound, even for an interval crossing the diagonal. The right wall is treated separately and can use a different shift.

## 7. A rectangle excluded by several chords

Some classes use an additional rule, enabled by mode bit 8192. Work in integer units, with the longitudinal coordinate measured from any one outer wall. Fix a closed transverse interval $J$ in the common guaranteed chord range of a group of $k$ distinct tiles. At each line of height $v\in J$ write $[a_j,b_j]$ for the chord of tile $j$. For any live angular bin, let $X_-$ and $X_+$ be its longitudinal centre bounds and $r$ an upper bound for the projected half-width. Compute $r$ by rounding up the larger endpoint half-width, or by using 707107 if the bin crosses the diagonal. Then

$$
X_{-}-r\le a_j\le X_{+}+r-D,
$$

since each chord has length at least $D$. Take the minimum on the left over the bins, increased to at least the wall margin, and the maximum on the right. Call these bounds $\ell_j$ and $u_j$. Sort the lower bounds in nondecreasing order. Put

$$
A=\max_j u_j,\qquad
C=\max_{1\le h\le k}\{\ell_{(h)}+(k-h+1)D\}.
$$

At least $k-h+1$ disjoint unit chords lie to the right of or start at $\ell_{(h)}$. Thus some chord ends at or beyond $C$. If $C$ reaches the opposite inner wall, this is a contradiction because the packing is strictly inside. If $A<C$, **no tile outside the group can meet the rectangle $[A,C]\times J$**. On a given line the chord going farthest right starts at or before $A$ and reaches $C$. The identity of that chord may change with the height. The group is fixed throughout $J$.

The implementation sorts by $u_j$ and forms groups at selected start events of transverse intervals. All that matters for soundness is that every group member covers the full recorded $J$, including a possible singleton. Using only some groups may miss opportunities to prune. The rectangle stays forbidden if later cuts shrink the members' enclosures.

For an outside tile, test the axis directions and the two endpoint normals with quarter turns. At an axis direction the forbidden inequality has right side equal to the rectangle support plus $\lambda(k,n)$, with $k$ now denoting the target angle bin. At each endpoint use the rectangle support plus $w(k,n)$. A genuinely disjoint tile is strictly separated on one of the two objects' side normals. In a wedge between endpoint normals the rectangle support is linear because coordinate signs stay fixed. Thus the same nonnegative combination argument as in section 3 excludes only impossible centres. A segment or point also satisfies this argument by the difference-polygon criterion.

## 8. A chain test using the signs of the tilts

This optional test uses mode bit 16384. The idea of adding inequalities along paths is related to [the five-tile path argument](https://github.com/JoostdeWinter/square-packing/blob/main/s20_proof/Paths.md). Here a cut at each slope level retains information about the signs available on intermediate tiles.

Take six distinct tiles with increasing longitudinal coordinate $x$. Interchange the axes if desired. Call the transverse coordinate $y$. Work in unit lengths in this section. Write $(1,z_i)$ for the nearly longitudinal side normal of tile $i$, and suppose every consecutive pair admits strict forward separation on a longitudinal side normal $(1,t_i)$ of one of those two tiles. Set $t_0=t_6=0$ at the walls. Only slopes of absolute value at most 0.620 are used. In the direction $(1,t)$ the full projected width of a tile with slope $z$ is

$$
h(z,t)=\frac{1+zt+|z-t|}{\sqrt{1+z^2}} .
$$

Indeed $1+zt$ is positive. Each strict separation inequality says that the longitudinal advance plus $t_i$ times the transverse advance exceeds half the sum of the two widths. Sum the five inequalities and the two wall supports. The total available distance is at most six. Subtracting the six nominal unit widths gives

$$
0>\sum_{i=1}^{6}
\left[\frac{h(z_i,t_{i-1})+h(z_i,t_i)-2}{2}
 +(t_i-t_{i-1})y_i\right].
$$

For tile $i$ let $e_i$ bound the absolute slopes of that tile and its immediate neighbours. It bounds both adjacent separating slopes too. Set $K(e)=(1-e)/(1+e^2)^2$. Whenever $|t|,|z|\le e\le 0.620$,

$$
h(z,t)-1\ge K(e)|z-t|.
$$

To see this, put $\delta=|\arctan z-\arctan t|$ and $A=\arctan e$. The width equals $\sqrt{1+t^2}(\cos\delta+\sin\delta)$. The function $\phi(u)=\cos u+\sin u-1$ is concave on $[0,2A]$, with $\phi(2A)=2e(1-e)/(1+e^2)$. Its chord from 0 gives the claim since $A\le e$ and $\delta\ge |z-t|/(1+e^2)$. At $e=0$ use equality.

Consider the ordered list $0,z_1,t_1,z_2,t_2,\ldots,t_5,z_6,0$. Both increments belonging to tile $i$ have a combined lower bound obtained by adding, for each increment $\Delta$,

$$
\frac12 K(e_i)|\Delta|+y_i\Delta.
$$

Integrate these terms over slope levels. At a positive level $u$ consider every contiguous run of entries above $u$. Its entrance at tile $i$ and exit at tile $j$ together contribute $(K(e_i)+K(e_j))/2+y_i-y_j$ per unit of level. A run strictly below $-u$ reverses the signs of both transverse terms. This identity follows by integrating the indicator of each crossed level on each increment. Levels equal to list entries can be ignored. A run beginning and ending on the same tile gives a nonnegative amount.

Hence it suffices to check these conditions for every $i<j$.

- If every strictly intermediate tile could have positive slope, require $y_j-y_i\le(K(e_i)+K(e_j))/2$.
- If every strictly intermediate tile could have negative slope, require $y_i-y_j\le(K(e_i)+K(e_j))/2$.

Indeed every actual run contains the slope of each strictly intermediate tile. The two tests force the sum to be nonnegative, contradicting strict separation. The checker uses worst-case box bounds, rounds slope magnitudes up to thousandths and $K$ down to millionths, and allows all signs appearing in any live angular interval. The tangent in the first half of the quarter turn is positive for the horizontal choice and negative for the vertical one. The second half reverses both signs. A bin crossing the diagonal is discarded from this test by the slope bound.

**Checking the separation premise.** Let $x_-,x_+$ bound the longitudinal difference and $Y$ the absolute transverse difference of consecutive centres. Let $e$ bound both absolute tile slopes. Require $x_->eY$, fixing the sign of a longitudinal separating normal. When $x_+\ge e$ and $(Y+ex_+)^2\le 1+e^2$, no transverse side normal can separate the two inscribed unit-diameter disks strictly. This follows by maximizing $Y+tx_+-\sqrt{1+t^2}$ on $[0,e]$, where its derivative is nonnegative. Then longitudinal separation is forced. The checker can alternatively leave one edge conditional. A contradiction for such a path rules out longitudinal separation of that unordered pair. Two paths, in perpendicular directions, which both exclude the same pair's respective direction, rule out every separating side normal for that pair. The search cap merely omits potential chains.


## 9. Two parts of a chain

This optional test uses bit 32768 together with bit 16384. It adapts the [path lemma for five tiles](https://github.com/JoostdeWinter/square-packing/blob/main/s20_proof/Paths.md). Here a shared reference height may vary, and the length of the chain is six.

Assume the same separation premise as in section 8 and that all six tilts have magnitude at most 0.44. Split the chain after any of its first five members. Read the left part starting at the left wall. Rotate the right part through a half turn and read it backwards, starting at the right wall. The two parts end at the same separating slope $b$ since reversing both axes preserves slopes. Put

$$
F(z)=\sqrt{1+z^2}-1,\qquad
G(e)=\frac{1-3e/2-e^2/2}{(1+e^2)^2}.
$$

For each part let $e$ bound the absolute tile and separating slopes there, including $b$. It suffices to show that on that part the range of $y$ is at most $G(e)$ and, for one common $M$ for the entire chain,

$$
 M-\tfrac12+F(z_i)/2\ \le y_i\le\ M+\tfrac12-F(z_i)/2.
$$

Write $W=y-M+1/2$ on the left part and $W=M-y+1/2$ on the right, using the original heights. On either part $F(z)/2\le W\le 1-F(z)/2$. For the incoming and outgoing slopes $p,q$ at a tile in reading order, its contribution to the sum in section 8 is now

$$
L=\frac{h(z,p)+h(z,q)-2}{2}+(p-q)(1/2-W).
$$

Indeed the two constant terms involving $M$ cancel across the entire chain. At the right wall the order of the normals is reversed. We prove that the sum of these contributions is nonnegative.

**Removing changes of direction.** In each part interleave the successive slopes, starting with 0 and ending at $b$. For $b\ge 0$, replace each entry by the larger of zero and the minimum over its suffix, including itself. For $b<0$, apply this operation to the negatives, then change signs back. This preserves the two endpoints, decreases absolute values weakly and gives a monotone list. Each new nonzero increment is contained in the old one with the same orientation. For $b\ge0$ a strict increase requires the old first entry to supply the earlier suffix minimum, or to be nonpositive. Negating treats the other sign. Thus on each edge the decrease in absolute increment equals $r$, the absolute change of the residual list (original minus new).

Write $A=\arctan e$ and $\phi(u)=\cos u+\sin u-1$ as before. On that edge the old and new angle differences are at most $2A$ and $A$ respectively, and the shortening is at least $r/(1+e^2)$. Concavity bounds the secant slope below by the slope from $A$ to $2A$. Using $\sqrt{1+e^2}\le1+e^2/2$ gives

$$
\phi(2A)-\phi(A)=
\frac{1+2e-e^2-(1+e)\sqrt{1+e^2}}{1+e^2}
\ge \frac{e(1-3e/2-e^2/2)}{1+e^2}.
$$

Because $A\le e$ and the factor $\sqrt{1+t^2}$ in $h$ weakly decreases, the width drops by at least $G(e)r$. For $e=0$ there is nothing to remove. On each part the residual list starts and ends at zero. Subtract the midpoint of the range of $1/2-W$ from those transverse coefficients in the residual sum. The change in the transverse sum is bounded by half that range times the total variation of the residuals, by the triangle inequality. The width savings cover this change.

**Monotone case.** If the common endpoint is negative, negate the new slopes and replace $W$ by $1-W$. This preserves the expression and the hypotheses, since $F$ weakly decreased. Thus $0\le p\le z\le q$. Put $c=1/\sqrt{1+z^2}$, $s=zc$, $u=1-c$, $H=(s+u)/2$, $f=(s-u)/2$. Expanding gives

$$
L=F(z)+(W-H)(z-p)+(W+f)(q-z).
$$

Here $f\ge0$. If $W\ge H$ all terms are nonnegative. Otherwise

$$
L\ge F(z)-Hz+Wz=u(F(z)-z)/2+Wz\ge0
$$

because $u\le F(z)$ and $W\ge F(z)/2$. This contradicts the strict sum from section 8.

**Finding a common height.** The checker obtains a lower bound $Y_i$ on $y_i-F(z_i)/2$ and an upper bound $Z_i$ on $y_i+F(z_i)/2$. First use the centre box and $F(z)/2\le z^2/4$, rounded outwards. For another bound, use the line at longitudinal coordinate $x_i$ through the centre. The selected tile has a centred transverse chord of half-length $(1+F(z_i))/2$. Count $u$ other tiles whose guaranteed unit chord intervals contain the entire possible range of $x_i$ and whose centre heights are strictly below the selected tile's. Such a chord must be below the selected one. Its lower endpoint is at most its centre height plus $1/\sqrt2-1$, and the disjoint chord cannot lie above. Likewise count $v$ above. Thus we may raise $Y_i$ to the lower wall plus $u+1/2$, and lower $Z_i$ to the upper wall minus $v+1/2$. If $Y_i>Z_i$, the state is impossible. Otherwise $\max Z_i-\min Y_i\le1$ suffices for the existence of $M$. The bounds for $G$ are checked by integer cross multiplication.


## 10. Completeness and audit

Let $S$ count tested nonempty side children, $E$ immediately empty ones, and $B'$ ordinary binary splits. A line branch has one central continuation and its side children. Thus a closed tree has $1+S+E+B'$ terminal states. The code checks this identity and a separate sum by terminal reason. The Python launcher repeats both checks, verifies the masks and all search parameters, and rejects any open state. These tests complement the geometric argument. The launcher regenerates the trees from the schedule. It does not read the recorded counts to decide a case.

A full pass proves $s(30)\ge 6-2g/D$ subject to the correctness of the programs and proof above. A run with any subset of the masks covers only that subset. In particular, closing some masks with zero margin leaves the equality problem open until **every** mask is excluded at zero margin or a separate argument covers the remainder.
