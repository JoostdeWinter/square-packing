#set document(title: "Excluding square packings by rational densities", author: "OpenAI ChatGPT and Codex")
#let ink = rgb("152c3b")
#let sea = rgb("006961")
#let pale = rgb("edf6f3")
#let grey = rgb("4f6470")
#let hair = rgb("c6d7d9")
#let sans = "IBM Plex Sans"
#let meta = json("stats.json")
#let results = csv("review.csv")
#let small(contents) = text(font:sans, size:8.8pt, fill:grey, contents)
#let cap(contents) = text(font:sans, size:8.4pt, fill:sea, weight:"bold", tracking:.75pt,contents)
#let title(contents) = block(above:0pt,below:15pt)[#text(font:sans,weight:"bold",size:22pt,fill:ink,contents)]
#let sec(contents) = block(above:15pt,below:7pt,breakable:false)[#text(font:sans,weight:"bold",size:12.4pt,fill:sea,contents)]
#let panel(contents) = block(width:100%,inset:10pt,above:9pt,below:9pt,fill:pale,stroke:(left:2.2pt+sea),contents)
#let url(href,title) = text(fill:sea,link(href,title))
#set page(paper:"a4", margin:(left:21mm,right:21mm,top:22mm,bottom:20mm),
 header: context [#cap[UNIT SQUARES] #h(6pt) #small[Lower bounds for independent rotations] #h(1fr) #small[14 December 2026]
 #v(-5pt)#line(length:100%,stroke:.6pt+hair)],
 footer: context [#line(length:100%,stroke:.6pt+hair)#v(-2pt)
 #small[Computer-assisted results for review] #h(1fr) #small[#counter(page).display() / #counter(page).final().first()]])
#set text(font:"Libertinus Serif",size:11.7pt,fill:ink,lang:"en")
#set par(justify:false,leading:0.57em,spacing:7pt)
#show raw: set text(size:9pt)
#set math.equation(numbering:none)
#show math.equation.where(block:true): set block(above:6pt,below:6pt)
#let tbl(widths,heads,body,alig: right, rowsize:9.45pt, vert:4pt) = {
 set text(font:sans,size:rowsize, number-type:"lining", number-width:"tabular")
 table(columns:widths,align:alig,stroke:none,
 fill:(x,y)=>if y==0 {ink} else if calc.odd(y) {pale} else {white},
 inset:(x:5pt,y:vert),
 table.header(..heads.map(x=>text(fill:white,weight:"bold",x))),..body)
}
#text(size:28pt,weight:"bold",font:sans,fill:ink)[Excluding square packings \ by rational densities]
#v(7pt)
#text(fill:sea,size:13.5pt)[Strict lower bounds for #meta.wins values of $n < 325$]
#v(8pt)
Write $s(n)$ for the minimum side of a square that can contain $n$ unit squares with disjoint interiors. Each tile may rotate freely. The table beginning on page 7 gives the strongest endpoint found here for each improved count. Every new endpoint is an exact terminating decimal.

#v(6pt)
#grid(columns:(1fr, 43mm), column-gutter:16pt,
 [#sec[How to read a result]
 For example, $s(130)>11.615$ excludes every arrangement of 130 tiles inside a square of side 11.615. The density at right has total mass
 $ 10399999991681647 / 80000000000000 < 130, $
 yet each possible tile captures mass at least one. Page 2 gives the contradiction.

 #small[The figure shows the exact mesh for this example. Darker cells carry greater densities, shown on a logarithmic scale. Blank cells have zero density.]],
 image("grid130.svg",width:43mm))
#sec[Selected results]
#tbl((.55fr,1.22fr,1.25fr,.93fr,.9fr),("Count", "Prior ≈","Strict endpoint","Gain ≈","Source"),meta.sample)
#small[Source is the number of squares tested directly. Decimal rounding in the comparison and gain columns is for display. The exact differences are in results.csv.]
#sec[Choosing a verification run]
For the strongest endpoints, replay all #meta.direct source proofs on the full boards. For a faster review, the standalone run proves an improvement at every count using #meta.standalone whole-board witnesses. The economy run reuses cited local coverage results. The two shorter tables can give smaller gains.

#grid(columns:(1fr,1fr,1fr), gutter:8pt,
 panel[#cap[STRONGEST] #v(4pt) #text(size:15pt,weight:"bold")[#meta.fullcost CPU min] \ #small[All best endpoints]],
 panel[#cap[STANDALONE] #v(4pt) #text(size:15pt,weight:"bold")[#meta.alonecost CPU min] \ #small[Full boards]],
 panel[#cap[ECONOMY] #v(4pt) #text(size:15pt,weight:"bold")[#meta.lowcost CPU min] \ #small[Uses earlier lemmas]])
#small[Approximate CPU minutes on the test machine. See `SPEED.md` for what was timed. The comparison covers the 220 open rows below 325 after excluding 22 marked “reported proved”. No claim of priority or optimality is made. These results await independent review and have not been submitted.]
#pagebreak()
#title[1   Why one tile is enough]
#sec[Mass obstruction]
Let $f$ be a nonnegative integrable function on the plane. It may be zero off the board, or may extend past its sides. Suppose
$ integral f < n quad "and" quad integral_Q f >= 1 $
for *every* unit square $Q$ contained in a board of side $L$. A packing of $n$ tiles would force the first integral to be at least $n$ by additivity. A shared edge or vertex has area zero, so touching does not affect the sum.

This excludes side $L$. Moreover the minimum side is attained. In a sequence approaching the infimum, bound all board sizes and put their lower left corners at the origin. Pass to a convergent subsequence of all centres and orientations. Containment is closed, and any overlap of interiors in the limit would persist under sufficiently small perturbations. Hence the limit is a packing. Exclusion proves the strict bound $s(n)>L$.

#sec[An exact grid witness]
The first line of a grid file contains $n,V,N,S,D$. The board side is $V/S$. Its remaining two lines contain integer mesh coordinates $z_0,...,z_N$ and integer density numerators. The verifier checks
$ 0=z_0 < dots.c < z_N=V, quad z_i+z_(N-i)=V. $
For cell $(i,j)$, reflect each index toward the nearer edge using $i mapsto min(i,N-1-i)$, and sort the resulting indices as $p<=q$. Take the numerator at zero-based index $p+q(q+1)/2$. Denote that entry by $c_(i j)$. The cell has density $c_(i j)/D$. The verifier checks nonnegativity and the exact integer inequality
$ sum_(i,j) (z_(i+1)-z_i)(z_(j+1)-z_j)c_(i j) < n S^2 D. $
The sum runs over the entire board. Reflection and exchange of coordinates preserve this density. These symmetries reduce the remaining work to tile centres in the lower-left quadrant and angles $0 <= theta <= pi/4$. Indeed, transposing that quadrant reverses the angle modulo a quarter turn.

#sec[How the new grids were found]
For fixed mesh positions and a list of tile poses, one linear inequality per pose requires captured mass at least one. We minimized total mass with nonnegative density variables, searched for weak poses by numerical minimization, added those constraints and repeated. The final integer arrays are the inputs to the proof. None of the solver's convergence tests, random samples or floating-point minima is a premise.

#panel[*Example.* The witness at side 11.615 has 69 intervals per axis. Its 35 reflected indices require only $35 dot 36/2 = 630$ independent numerators. All $69^2$ cells contribute to the exact total.]
#sec[One certificate can cover several counts]
Suppose $s(m)>B$, put $k=floor(sqrt(m))$ and $j=floor(sqrt(n))<=k$. If $n+k^2-j^2>=m$, then
$ s(n)>B-(k-j). $
A packing at the proposed side has width at least $j$ by area. Place it in the bottom left, add $k-j$ top rows of $k$ tiles and $k-j$ right columns of $j$ tiles, and delete any excess. The strips fit without overlap in side $B$. This contradicts the premise. With $k=j$ the same argument uses only deletion.
#pagebreak()
#title[2   Covering every pose]
#sec[An inner polygon for an interval of angles]
Write $t=tan(theta/2)$. Bin $(a,b)$ covers $[(2a-1)/(2b),(2a+1)/(2b)]$ intersected with $[0,sqrt(2)-1]$. The 84 roots have $a=0,...,83$ and $b=200$. Their union covers the required range. Subdivision replaces $(a,b)$ with $(3a+i,3b)$ for $i=-1,0,1$, retaining all children that meet the range.

At the bin centre use the orthogonal axes given by
$ (cos theta_0,sin theta_0)=((b^2-a^2)/(b^2+a^2),(2a b)/(b^2+a^2)). $
The deviation in angle is at most $1/b$ because $2 arctan t$ has derivative at most two. Put $epsilon=ceil(10^7/b)/10^7$. Relative to the tile centre, express a point in these axes as $(u,v)$. Throughout the bin every tile contains the polygon
$ abs(u)+epsilon abs(v) <= 1/2, quad abs(v)+epsilon abs(u)<=1/2. $
Indeed the absolute sine of the deviation is at most $epsilon$ and its absolute cosine is at most one. The true half extent along either board axis is
$ h(t)=(1+2t-t^2)/(2(1+t^2)). $
It increases up to the fold. At the lower endpoint it gives a safe lower limit for centre coordinates on a board starting at zero. Endpoints of centre boxes are always rounded outward.

#sec[From vertices to a continuum of translations]
For a fixed cell $R$ and inner polygon $P$ let $A(x)$ be the area of $R ∩ (x+P)$. If the three intersections at the vertices $x_i$ of a triangle have positive area, their weighted Minkowski sum is contained in $R ∩ (sum_i lambda_i x_i + P)$. This follows by convexity of both sets. The planar Brunn–Minkowski inequality gives
$ sqrt(A(sum_i lambda_i x_i)) >= sum_i lambda_i sqrt(A(x_i)) $
for all barycentric weights. If a vertex has no certified positive contribution, this cell may be omitted on the entire triangle.

#sec[The final comparison]
For each cell take a vector of rounded-down square roots of vertex masses, in units of $2^(-24)$. Sum their outer products to form $H$. The triangle captures at least $lambda^T H lambda$ in units of $2^(-48)$, plus any mass already certified in full. For any trial vector $z$, positive semidefiniteness gives
$ lambda^T H lambda >= 2 min_i (H z)_i - z^T H z. $
Rational trials are checked by integer arithmetic. Both triangles on a common diagonal must pass. Otherwise the checker covers both spatial halves or all angular children. A failed limit or unresolved region cannot certify a result.
#pagebreak()
#title[3   Exact arithmetic in the fast checker]
#sec[Safe rounding]
Let $G=2^30$. Positions are represented in units $1/G$, densities in units $2^(-32)$, and masses in units $2^(-48)$. An enclosing test uses a rectangle rounded outward. A partial-area test uses a rectangle rounded inward. The verifier rounds densities and final mass contributions down, and credits a whole rectangle only after an enclosure proof. A rectangle enclosed for a parent box remains inside every actual tile in a child box. Discarding nonnegative terms can never increase the lower bound.

#sec[A shortcut for one cutting line]
For displacements $(x,y)$ in integer position units, set $a,b$ to the nearest integers to $G cos theta_0,G sin theta_0$, and $e,f$ to the nearest integers to those same quantities times $epsilon$. Each facet uses one ordinary and one scaled coefficient in each coordinate. The total error per facet is at most $abs(x)+abs(y)$. For $abs(x),abs(y)<=2G$, use the inward threshold $K=G^2/2-4G$. The two tests
$ abs(a x+b y)+abs(-f x+e y)<=K, quad
abs(-b x+a y)+abs(e x+f y)<=K $
therefore imply membership of the original inner polygon.

For each of the four signed sides we bound the linear form and the absolute-value term separately over the rectangle. If all four tests succeed, the whole inner rectangle contributes. If exactly one is inconclusive and its absolute-value term has constant sign, only a single affine cut remains. The general clipping method handles other configurations.

Measure distances from the corner minimizing the affine form. Its slack is $z$, and the increases per unit distance are $A,B>=0$. Write $w,h$ for the rectangle dimensions and $r_+=max(0,r)$. For $0<z<A w+B h$ and $A B>0$, twice the area retained is
$ (z^2-(z-A w)_+^2-(z-B h)_+^2)/(A B). $
The first term is twice the area of the triangle in the positive quadrant after rescaling. Subtract the two portions extending beyond the rectangle. They do not intersect in this range. With a zero coefficient, one cut parallel to a side gives a rectangle. Outside this range, use zero or the full area as appropriate.

#sec[Several cuts at once]
The general path takes the eight vertices of the inner polygon, shrinks them slightly, truncates to the integer lattice and tests them against every exact half-plane. It checks that the six other vertices lie to the left of each directed edge. For a rectangle $[l,r] times [d,h]$, integrate
$ ((x-l)_+ - (x-r)_+) dif y $
along the counterclockwise octagon, using only edge portions with $d<=y<=h$. At almost every height this subtracts the clipped left endpoint from the clipped right endpoint. Each term is a triangle or trapezoid integral rounded down with its sign. See `ARITHMETIC.md` for the integer formulas and the alternate hull method.

#small[The separate rational polygon routine checked 10,075 cell examples. These comparisons detect implementation errors. Certification uses the entire domain of placements.]
#pagebreak()
#title[4   Extensions of earlier measures]
#sec[Adding only the new strips]
A prior certificate may use a coordinate frame of side $S$ that differs from the old board side $B$. Keep its measure, including the total mass outside the old board. Place the larger board of side $L>B$ concentrically. For fixed angle parameter $t$, any feasible centre in the lower-left quadrant satisfies
$ (S-L)/2+h(t) <= x,y <= S/2. $
If both coordinates are at least $(S-B)/2+h(t)$, the original coverage premise applies. Otherwise either $x$ or $y$ lies in the newly exposed strip. Check both strips, including their boundaries. For a bin use the minimum half extent at the lower end and an upper bound at the other end. If the bin reaches the fold, $0.707107$ bounds $sqrt(2)/2$ from above. These outward boxes cover every new placement.

The inherited claim needed here is that the *same measure* covers every legal tile on the earlier board. The earlier numerical lower bound by itself would be insufficient. The whole-board option repeats coverage on the larger board in one pass. Each input row distributes its stated mass uniformly over the eight symmetry images with equal shares and multiplicity.

#sec[Rechecking transformed fields]
A separate group of board witnesses comes from earlier rectangle data. When a source uses a smaller square in a larger frame, clip each rectangle to that square, reduce the mass by the retained area fraction and change coordinates by the common scale. A translation centres the transformed field. Uniformly increasing the weights while keeping their sum below $n$ can make a further extension possible. The resulting rational lists are checked over the entire enlarged board. Their derivation and the sources for each count are in `SOURCES.md`.

#sec[A shorter supplement for periodic fields]
For the six joined witnesses the base is a side $k+1/2$ field of Hakan Karakuş with wall bands of depth $T$. A tile meeting two adjacent bands needs a supplement $beta$ across the tile. In inward distances $x,y$ from that corner, keep just the union of cells meeting the conditions
$ max(x,y)<=T+sqrt(2), quad x+y<=2T+sqrt(5). $
Indeed let $c>=s>=0$ be the absolute direction cosines in decreasing order. The centre coordinates are each at most $T+(c+s)/2$. The half extent along the sum of coordinates is $c$, so $x+y<=2T+2c+s<=2T+sqrt(5)$. Use the supplement once even on overlapping regions. The cited wall and centre tests apply outside these corner cases.

#sec[Joining translated copies]
Extend horizontally by $d>0$. Use the old field up to $A$, its translate by $d$ after $B'$, and their pointwise maximum on the intervening band, with $d<=A<B'$ and $B'-A>=sqrt(2)$. Require $B'$ within the old board. Every tile either ends by $B'$ or begins at or after $A$, because its diameter is $sqrt(2)$. In either case one entire copy certifies its mass. Repeat vertically. The exact integrals, parameter choices, local hypotheses and a second integration method are in `PROOF.md`, `check.py` and `crosscheck.py`.
#pagebreak()
#title[5   A reviewer's guide]
#sec[Start with the arithmetic]
Use Python 3.10 or later on Linux with assertions enabled. Geometric replay needs a C++17 compiler supporting signed 128-bit integers. Search software and network access are unnecessary. Run commands in the extracted directory.
#panel[`python3 verify.py`]
This checks the input hashes, exact masses, all three tables, the transcribed comparison values and every transfer. It does not redo angular coverage or independently establish the literature comparison.

#sec[Replay one count or a complete table]
#panel[
`python3 verify.py --replay best --whole --case 130` \
`python3 verify.py --replay standalone --workers 2` \
`python3 verify.py --replay economy --workers 2` \
`python3 verify.py --replay best --whole --workers 2`]
The first command checks one target and automatically selects its source. The second proves an improvement at every count from whole-board checks. The third checks the shorter table using earlier geometric premises. The last checks every strongest endpoint in full. After a successful standalone run on this release, `--replay remaining` checks only the other 166 strongest certificates, saving 53 repeat checks.

Without `--whole`, a finite extension checks both new strips and a join uses the cited local lemmas. Grid and board proofs always cover the whole board. The standalone mode always runs whole boards. See `catalog.csv` for each proof type and CPU time.

Use `--reference` for the original coverage code or `--sanitize` for the undefined-behaviour sanitizer. Different rounding choices may require more subdivision. An unresolved box or a missing angle bin prevents acceptance.

#panel[*A short review.* One check at $n=291$ gives 17 improvements in about 45 CPU seconds. The verifier lists the resulting endpoints for 171–173, 198–200, 227–229, 258–261 and 291–294. \
`python3 verify.py --replay history --certificate G291_17.212`]
#sec[Previous work and comparison]
The comparison uses the #url("https://squaremath.org/frontier.html","Squaremath survey") by Joshua Levy and The Squares Project, with the conservative comparisons in `comparison.csv`. The border transfer is due to #url("https://github.com/jlevy/squares/issues/1222","Joost de Winter, issue 1222"). The finite and periodic measures and original integer checker are from #url("https://github.com/jlevy/squares/issues/1228","Hakan Karakuş, issue 1228"), building on work by Hiroaki Hosono and Joost de Winter. Additional fields come from #url("https://github.com/jlevy/squares/issues/1224","de Winter after Hosono, issue 1224"). David Park supplied the field for 30 tiles. See the reviews #url("https://github.com/jlevy/squares/pull/1239","1239") and #url("https://github.com/jlevy/squares/pull/1240","1240"). Source hashes, notices and attribution accompany the files.

The new grid searches, extensions, proof checks, timing measurements and exposition were produced with OpenAI ChatGPT and Codex. Replaying two implementations that share source code is a consistency check. Independent mathematical review remains open.

#small[The tables give strict lower bounds on the minimum side, with no claim about the exact value of the optimum. An improvement compares endpoints, even when the earlier inequality was strict.]
#let groups = results.chunks(28)
#for (i,rows) in groups.enumerate() {
  pagebreak()
  title[Strict lower bounds #h(1fr) #text(size:14pt,fill:sea)[#rows.first().first()–#rows.last().first()]]
  small[Each row asserts $s(n)>L$. The source count $m$ identifies the direct proof of the strongest endpoint. When $m$ differs from $n$, apply the rule on page 2. The last two columns give the shorter replay endpoints. All values of $L$ are exact.]
  v(7pt)
  tbl((.48fr,1.32fr,1.24fr,1.07fr,.49fr,1.28fr,1.28fr),("n","Prior ≈","Best L","Gain ≈","m","Standalone","Economy"),rows.flatten(),rowsize:9.8pt,vert:5.75pt)
  v(4pt)
  small[Gain is the best endpoint less the comparison value. See `comparison.csv`, `results.csv`, `standalone.csv` and `economy.csv` for exact arithmetic and certificate identifiers.]
}
