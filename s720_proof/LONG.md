# A size-independent bound with up to nine missing tiles

This supplement is independent of the side-27 computation. It gives an extension for large boards. The bound is deliberately coarse. For dimensions at most 27, use the much smaller bounds in [ALIGNMENT.md](ALIGNMENT.md).

**Theorem.** In any integer-sided rectangle with at most nine square units of empty space, at most $37\cdot11999=443963$ unit squares are tilted. More precisely, every such packing can be reduced by removing upright chains and translating tiles, without rotating or discarding a tilted tile, until either all tiles are upright or the rectangle has smaller side at most 37 and larger side at most 11999.

In particular, for any sequence of larger and larger integer squares with at most nine missing tiles, the number of tilted tiles is bounded independently of the side. The bound concerns orientations, not the positions of all remaining upright tiles.

For either of the size ranges in Sections 1 and 2 below, the proof gives a further conclusion. With $a,b$ fixed, no rectangle with **both sides strictly smaller** than $a,b$ can hold $ab-9$ unit squares. This follows by the dilation and disjoint-closed-square argument in [README.md](README.md), since the open-board mass is less than $ab-9$. The grid shows that the original rectangle is optimal at its fixed aspect ratio.

## 1. Both sides at least 38

Use the C9 pattern of asa.jp described in [Section 3.2 of the source proof](rigorous/CORE-PROOF.md) with its exact [table](rectangle/cover_c9.txt). We use its open-square covering property as an earlier result. Here $L=18$ is the pattern depth. On an $a\times b$ rectangle with both dimensions at least $2L+2$, use the same distance classes separately in each coordinate. In the first coordinate use $\min(i,a-1-i,L)$ for a block index and $\min(i,a-i,L)$ for an internal line. Reflect the within-block coordinates as in the square pattern, and use $b$ for the second coordinate.

Reflect an interior tile so that its center is in the lower-left quarter. Its largest first coordinate is at most $(a+\sqrt2)/2<a-L$, and similarly its second coordinate is less than $b-L$. Throughout the tile, the pattern therefore agrees with that of a square of side $\max(a,b)$ in the same lower-left coordinates. In a periodic strip it makes no difference which side of the midpoint is used for the reflection because the within-block pattern is mirror symmetric there. The tile is strictly inside that square. Thus its mass is at least one.

The deficit is bilinear in the sense that it has form $c_0+c_1a+c_2b+c_3ab$. For each of the block and line classes, the number of occurrences in one coordinate is constant or affine in the dimension. The contributions are products of the two counts. At the four pairs in $\{38,39\}^2$, [rectangles.py](rectangles.py) gives the same deficit

$$
\frac{1359407904}{150994944}>9.
$$

Bilinearity gives this value for all $a,b\ge38$.

## 2. Smaller side from 2 to 37 and larger side at least 12000

Here is a separate elementary cover for thin rectangles. Write $a$ for the width and $b$ for the height. Set

$$
p=1/20,\qquad r=1-p,\qquad \delta=p^2=1/400.
$$

Start with ordinary area. For $i=0,\ldots,a-1$, subtract area density $r^i$ on the thin strip $i<x<i+\delta$. On every internal vertical line $x=i$ add length density $\delta r^{i-1}$. Make the same subtractions and additions reflected about $x=a/2$. The removed strips from the two changes have disjoint interiors, and the resulting density is nonnegative. Per unit height the mass saved is twice the difference between $\delta\sum_{i=0}^{a-1}r^i$ and $\delta\sum_{i=1}^{a-1}r^{i-1}$. In total this saves

$$
2b\delta r^{a-1}\ \ge\ 60(19/20)^{36}>9.
$$

We prove separately for the unreflected change that it never lowers the mass of a closed unit square strictly inside the rectangle. Reflection proves the same for the second change.

**Chord comparison.** Let $s,c$ be the sine and cosine of a folded positive tilt, $0<s\le c$. Write $t=c+s-1$ and let $\ell$ be the vertical chord length as a function of distance from the left extreme, taken as zero outside $[0,1+t]$. Thus $sc\,\ell(z)=\min(z,s,1+t-z)$ on its support. We have $0<t\le s\le c$. For $0\le x\le1$ put

$$
h(x)=sc\{\ell(x)+r\ell(x+1)\}=
\begin{cases}
rt+px,&0\le x\le t,\\
x,&t\le x\le s,\\
s,&s\le x\le c,\\
1+t-x,&c\le x\le1.
\end{cases}
$$

For $0<e\le\delta$ with $x+e\le1$, we claim

$$
\frac{r}{e}\int_0^e h(x+u)\,du\ \le\ h(x). \tag{1}
$$

If $s\ge p$, then $t=s-s^2/(1+c)\ge(2-\sqrt2)s>s/2$. The function $h$ has Lipschitz constant at most one and $h(x)\ge rt$. The left side of (1) is at most $r(h(x)+e/2)$, which suffices since $p h(x)\ge prt>r\delta/2$.

Now suppose $s<p$. We have $1-c=s^2/(1+c)\le 2s^2/3$, so $t=s-(1-c)\ge rs$. For $x\ge t$, the bound $h(x)\ge t$ proves (1) because $h\le s$. For $x<t$ use

$$
s-h(y)\ge p(s-y)_+\qquad(0\le y\le1),
$$

where $z_+=\max(z,0)$. Averaging on $y=x+u$ gives

$$
\frac1e\int_0^e h(x+u)\,du
\le s-\frac p\delta\int_0^\delta (s-u)_+\,du+px.
$$

Here increasing the averaging length lowers the average of the nonincreasing positive part, and shifting its argument by $x$ lowers it by at most $x$. The subtracted term is at least $1-c$. Indeed for $s\le\delta$ it is $ps^2/(2\delta)\ge2s^2/3$. For $\delta\le s\le p$ it is $p(s-\delta/2)\ge2s^2/3$, as can be checked at both endpoints by concavity of the difference. Thus the average of $h$ is at most $t+px$. Multiplying by $r$ gives at most $rt+px=h(x)$, proving (1).

**Applying the comparison.** Let $i$ be the first integer abscissa at or to the right of the tile's left extreme and let $x\in[0,1)$ be its relative coordinate. The added line mass is $\delta r^{i-1}h(x)/(sc)$. For the subtracted strips, integrate the weighted sum of chords at abscissae $j+u$ as $u$ runs from 0 to $\delta$. When $x+u\le1$, this weighted sum is $r^i h(x+u)/(sc)$. When $x+u>1$, the first index is $i-1$ and it is $r^{i-1}h(x+u-1)/(sc)$. Only indices inside the board can contribute since the tile is strictly inside. Individual endpoint values do not affect the integral.

On the first interval (1) bounds the average weighted chord by $r^{i-1}h(x)/(sc)$. On a nonempty second interval, (1) with starting point zero bounds the average of $h(x+u-1)$ by $h(0)/r=t$. In this case $x>1-\delta>s$, so $h(x)\ge t$. The bound on the average weighted chord follows on both pieces. This proves that the line mass pays for the area removed. For zero tilt use upper semicontinuity of the resulting finite nonnegative measure on closed squares under rotation, as in [README.md](README.md).

## 3. Conclusion

In either range the mass deficit exceeds nine. If the unused area is at most nine, [the deletion lemma](ALIGNMENT.md) applies. After each removal reorder the two dimensions if necessary. A dimension of 1 already rules out every tilt. Otherwise the process ends with dimensions at most 37 and 11999, or earlier with no tilted tiles. It preserves all tilted tiles. The area of the remaining rectangle gives the stated bound.

The thin-rectangle calculation in Section 2 uses only elementary inequalities. The large-rectangle calculation in Section 1 relies on asa.jp's geometric covering result. The new steps are the rectangular extension, the elementary strip construction and their use with chain deletion. No optimality claim is made for the numerical constant.
