# Certificate format for 94 squares

Read the five ASCII files in `certificates/`. Use one record per line, with whitespace between fields. The first line of `claim.txt` is literal. Indices start at zero. Numeric fields are decimal integers except for the side and slope breaks, which are exact rationals. Accept LF or CRLF. Reject missing or extra records, malformed fields and failed conditions. The trees prescribe the cuts. Recompute every payment.

## 1. Units and input tables

Use unbounded integers. In the formulas `/` is exact division, `floor` rounds toward minus infinity and `ceil(x) = -floor(-x)`. The only truncation toward zero is in a spatial split.

```text
G = 1000000000        D = 16777216
E = G/10              H = G/2
S(j) = floor(isqrt(G² (D² + j²)) / D)
```

A position tick is `1/G` and a slope tick is `1/D`. A slope argument `j` below denotes the real slope `j/D`. Keep weights in the integer units of the table in Section 1 of the note.

**`claim.txt`** has three lines.

```text
s(94) = 10
10
0 1/16 1/8 1/4 1/2 1
```

Require the stated equality and coverage side exactly 10. The six increasing slope breaks must give integer ticks when multiplied by D. The first two ticks must be 0 and D/16, the last D. The file above gives the internal breaks used here. Always take consecutive pairs, including both endpoints.

**`lines.txt`** has 101 rows of 100 nonnegative weights. Row `i`, column `j` gives total mass along the horizontal segment at height `iE` from `jE` to `(j+1)E` in ticks. Require invariance under reversing row order and under reversing each row. Also use the transposed segments with the same weights.

**`points.txt`** starts with `count T`, here `35 999960000`. Require `T > 0`. Each of the next `count` rows is `i j w` with `0 <= i <= j <= 100` and weight `w >= 0` at `(i/20,j/20)` in board coordinates.

**`selectors.txt`** starts with the row count, here 1116. Each row gives a nonnegative weight and 12 signed integers. Put `K = (-20,-7,-2,0,2,7,20)`. For the first six k in K store `G q1(k/20)` in order, then the six `G q2(k/20)`. Complete the lists by `q1(1) = q2(-1)` and `q2(1) = -q1(-1)`. Interpolate linearly between successive knots.

**Symmetries.** Make eight separate copies of every point and selector, including multiplicities. Choose whether to swap the axes, then whether to reflect each coordinate about 5. For points in twentieths each reflection replaces `u` by `200-u`. For a selector define `Q(u,v) = G q(u/20,v/20)`. The twelve stored normals are `(20,k)` then `(-k,20)` in the order above. Extend to opposite normals by negation. For reflection flags `rx,ry` in {0,1}, negate the flagged components of `(u,v)`, then swap if requested, obtaining `(i,j)`. Use the original u,v in the translation term.

```text
Qimage(u,v) = Q(i,j) + 10G (rx u + ry v) / 20
C = 2 sum(line entries) + 8 sum(point weights) + 8 sum(selector weights)
```

Require `C < 94 T`. Include the cost of every copy even if it is never used.

## 2. Regions and tree grammar

**`cover.txt`** has 10,125 rows of the form `i j k TREE`. Require one row per triple, in nested increasing order with `i = 5..49` outermost, `j = 5..49` next and `k = 0..4` innermost. The center cell starts at `(iE,jE)` and has side E. The slope interval [a,b] uses breaks k and k+1 in ticks.

A rail `(q,z)` has value `q + z t/D` in position ticks at slope tick t. A band has lower and upper rails. For each coordinate starting at q use the single band from `(q,0)` to `(q+E,0)`. For k = 0 instead take the three consecutive bands with rails

```text
(q,0)  (q,H)  (q+E,-H)  (q+E,0)
```

TREE is one whitespace-free token. For k = 0 concatenate nine binary trees in increasing x-band order, then y-band order within x. For other k use one tree. Each starts at depth zero. Read in preorder. Clip **at every node before applying its symbol**. Children inherit the clipped bands. Reject depth greater than 52, unread symbols or a missing child.

| Symbol | Rule |
|---|---|
| `-` | Required exactly when clipping proves either band empty. No children. |
| `.` | Prove the payment in Sections 3–5 below. No children. |
| `T` | Put `m = floor((a+b)/2)`. Require `a < m < b`. Read [a,m] then [m,b]. |
| `X`, `Y` | For that band with rails `(q,z),(p,w)`, cut at `(floor((q+p)/2), trunc((z+w)/2))`. Read the lower half then the upper half, sharing this rail. |

**Clipping, Lemma 4.** For each band with those same names, if `b > D/16` the rails are static. Set `q = max(q, floor(G²(D+a)/(2D(S(a)+1))))`. If `q > p` the band is empty. For `b <= D/16`, use the following small-slope rule instead.

```text
Splus = S(b)+1
if q = H, set z = max(z, floor(G² (G+Splus-ceil(G b/D)) / (2 Splus (G+Splus))))
if q = p and z > w, the band is empty for positive slopes
```

For every band retained require `(p-q)D + (w-z)t >= 0` at both t = a,b. Its enclosing extent is the floor of the smaller lower-rail endpoint through the ceiling of the larger upper-rail endpoint. Use closed intervals. Zero slope serves only as an interpolation endpoint.

## 3. Point credit and line layers

For a point copy `(u,v)` in twentieths let `dx = 1+abs(u-2i-1)` and `dy = 1+abs(v-2j-1)` in root cell i,j. Sum its weight once into P if `dx²+dy² <= 100`. This is the farthest corner test in Section 3 of the note. Use P throughout this root.

For each line row start with columns [0,100) and base 0. For a nonempty interval [l,r), let h be its minimum weight and m the first index attaining it. If h exceeds base, emit the layer `(lE,rE,10(h-base))`. Recurse on [l,m) then [m+1,r), both with base h. Sort the emitted layers stably by left endpoint. This is the decomposition in Section 5 of the note.

## 4. Line credit at a leaf

Use Lemmas 5 and 6. Form eight entries in order of slope endpoint a,b, then y rail low,high, then x rail low,high. The x choice varies fastest. Keep this global order for both orientations. Visit horizontal rows first, then vertical rows, each in increasing order.

Row i in either orientation uses h = iE and the layers from row i of `lines.txt`. For a horizontal row at height h in ticks the tangential coordinate is x and the normal coordinate is y. For a vertical row at abscissa h they are y and x. Skip rows outside the normal extent enlarged on both ends by `ceil(G²(D+b)/(2D S(b)))`. With `a = 0` skip a row if either normal rail `(q,z)` has `abs(q-h) > H`.

For each normal rail put `e = q-h`. At each endpoint j in {a,b} compute the lower coefficient `U(e,z,j)`. Here e is base minus line height, the opposite of the constant part of d in Section 4 of the note, scaled by G.

```text
loss = ceil(max(0,z+G/4) (b-a)² / (4D²))
A = floor(S(j)/2) + floor((eD+zj) j / D²) - loss
c = H-e
M = a+b if a > 0, else 2b
R = floor(4cD(M-j)/M²) if c >= 0, else floor(cD/j)
B = -z + R + floor(G² j / (2D(G+S(j)+1)))
U(e,z,j) = min(A,B)
```

M is twice the tangent point in ticks. The negative-c case requires positive a. With tangential rail value f at j, the lower right endpoint W and upper left endpoint V are

```text
horizontal    W = floor(f) + U(e,z,j)     V = ceil(f) - U(-e,-z,j)
vertical      W = floor(f) + U(-e,-z,j)   V = ceil(f) - U(e,z,j)
```

Each layer `(l,r,w)` gives the eight entries `w (min(r,W)-max(l,V))`. A fully covered layer contributes its length times w to every entry. Sum all vectors with nonnegative entries. Drop all other vectors with maximum at most zero. Keep the remaining mixed vectors in encounter order.

While the minimum sum is below `(T-P)G`, choose the mixed vector whose addition gives the greatest new minimum, breaking ties by first position. Stop if none strictly improves the minimum. Add the entire chosen vector. Replace its slot by the last vector and pop the last slot. The line credit L is the floor of the final minimum divided by G. The choice of subset affects sharpness. Clamping a negative entry separately is invalid.

## 5. Selector credit and acceptance

If `P+L >= T` the leaf passes. Otherwise use the two enclosing extents as a rectangle. For each of the twelve stored normals `(u,v)` with knot k take

```text
r = min over j in {a,b} of floor(G² (20D + kj + abs(kD-20j)) / (2D(S(j)+1)))
if 20a <= kD <= 20b, lower r to min(r, 20 floor(S(a)/2))
```

At all four corners (x,y) in ticks require `abs(20 Qimage(u,v) - ux - vy) <= r`. The fixed final knot is redundant as explained after Lemma 3. Also test both charts at each `z = a/D, b/D`. Let `Q1(z), Q2(z)` be the two interpolated lists of **scaled** image values, including the final knot. Use exact rational interpolation. At each corner require

```text
abs(Q1(z) - x - zy) <= floor(S(a)/2)
abs(Q2(z) - y + zx) <= floor(S(a)/2)
```

Sum the weights F of copies passing every test, once per copy at this leaf. A direct scan suffices. The Python program indexes the fixed tests by sorted value and intersects sets of copy indices. It omits copies whose axial values are outside [-G,6G]. Omitting a copy can only lower the credit.

Require `P+L+F >= T`. Accept only if every root and tree is completely checked and the budget inequality holds. Report the root count and `94T-C`. The supplied trees have 1,721,293 paid leaves, 1,219 empty markers and maximum depth 45. These counts are diagnostics only.

## 6. Small examples for a new implementation

These are complete records from `cover.txt`. They can be used to debug the arithmetic before checking all roots.

| Record | Point credit P | Line credit L | Selector credit F used | Total or exclusion |
|---|---:|---:|---:|---|
| `5 5 3 -` | — | — | — | The wall bound 606339062 exceeds 600000000. |
| `5 9 1 .` | 20 | 1021650357 | 0 | 1021650377 |
| `6 22 2 .` | 432 | 991799935 | 8394290 | 1000194657 |

For the last row the slope interval is [1/8,1/4]. The center ranges are [6/10,7/10] and [22/10,23/10]. The least of the eight line sums is 991799935914009690 before division by G. Exactly 52 selector copies pass both tests. These example results are never used as inputs.
