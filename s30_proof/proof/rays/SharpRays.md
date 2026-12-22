# Sharp ray cost and the directions of separating normals

Use the hypotheses and notation of Rays.md. In particular every centre coordinate differs by at most $b=(\sqrt2-1)/2$ from its nominal coordinate, $K=2b$, $h_t=\sqrt{1+t^2}$, $F_t=h_t-1$, $P(t)=\min(|t|,1/|t|)$ with $P(0)=0$. We prove three further necessary conditions without finite enumeration.

1. For consecutive cells on a ray towards its vacancy, **every** separating normal $(1,p)$ read in the direction of the ray satisfies $|p|<1$.
2. In an opposing diagonal pair, every separating normal read on its larger component has slope strictly between zero and $43/80$. Every tile with a recorded coordinate also has slope magnitude below $43/80$. This includes every tile missing the integer marks.
3. At a tile with a recorded coordinate, every incoming separating normal, with transverse coordinate oriented towards its vacancy, has slope strictly between zero and $43/80$.

Only strict separations are considered. For a strict packing such separating side normals always exist.

For the implication concerning missed marks see Boundary.md. With both axes directed towards the vacancies, a missed forward corner forces a record.

## The cost

For $0\le x\le1$ put
$$
 g(x)=h_x+(1+x)/h_x-2-Kx.
$$
This has $g(0)=0$, $g(1)=K$, and
$$
 g'(x)=x/h_x+(1-x)/h_x^3-K,\qquad
 g''(x)=-3x(1-x)/h_x^5.
$$
Thus $g$ is increasing and concave, with $Kx\le g(x)\le(1-K)x$.

For arbitrary finite separating slopes we have
$$
 C(z,p,q)\ge K|p-q|+|g(P(p))-g(P(q))|. \tag{A}
$$
This strengthens (1) of Rays.md. The bound is exact for every $q=0$, $|p|\le1$, upon minimizing over $z$.

Use the exact minimum of $C$ in Rays.md. Write $x=\min(|p|,|q|)$, $y=\max(|p|,|q|)$. For $y\le1$ set $T_y=(1-y)/h_y$. After subtracting $K|p-q|$, the minimum is $g(y)\pm(T_y-K)x$, with plus for opposite signs and minus for equal signs. In the first case $g(x)\ge Kx$ suffices. In the second, $g(x)=2F_x+(T_x-K)x\ge(T_y-K)x$ suffices.

Suppose $y\ge1$. It suffices to check opposite signs. Indeed the equal-sign minimum after subtracting $K|p-q|$ is larger by $2x(y-1)/h_y+2Kx$ when $xy\le1$, or by $2(1-x)/h_y+2Kx$ when $xy\ge1$. The last quantity is nonnegative since $(x-1)/(xh_y)\le(x-1)/x^2\le1/4$ if $x>1$.

For opposite signs and $0\le x\le1/y$, the desired difference is
$$
 h_y+(1+y+x-xy)/h_y-2-K(y+x)-g(1/y)+g(x).
$$
It is concave in $x$. At $x=1/y$ it is nonnegative by (1) of Rays.md, since the two $P$ values coincide. At $x=0$ it is nonnegative because the expression defining $g$ is increasing also on $[1,\infty)$. There the same derivative formula is nondecreasing by the expression for $g''$ and $g'(1)>0$. For $x\ge1/y$ the minimum after subtracting $K|p-q|$ increases at rate $(1+y)/h_y-K\ge1-K$. The required difference of $g$ values is Lipschitz with constant $1-K$, proving (A).

The recurrence for $A_i$ in section 2 of Rays.md now gives
$$
 A_i(q)>g(P(q)).
$$
The induction starts at the wall with $q=0$ on the incoming edge. Let $p$ be any strict separator on a step ending at tile $i$, and put $a=|p|$. The centre inequality and the disk lower bound give
$$
 K(1+a)\ge 2(u_i+p v_i)> g(P(a))+ F_a .
$$
For $a\ge1$ this is impossible. The right side minus $K(1+a)$ vanishes at one and has derivative $a/h_a-K-r^2g'(r)\ge0$ for $r=1/a$. Indeed $r^2g'(r)$ is increasing on $[0,1]$ since
$$
 2g'(r)+r g''(r)\ge2g'(1)-3r^2(1-r)\ge 2g'(1)-4/9>0,
$$
and $g'(1)=1/\sqrt2-K$. This proves the first assertion.

## A sharper threshold

Use $d=43/80$ and put
$$
 f(t)=g(t)+2F_t-t=3h_t+(1+t)/h_t-4-\sqrt2\,t.
$$
Then $0<f''(t)=(2+5t^2-3t)/h_t^5\le2$ on $[0,1]$. We have $f(0)=0$ and $f(d)>0$. For the latter, after multiplying by $h_d$ and squaring positive sides it suffices to show
$$
 (4+3d^2+d)^2-(16+2d^2)(1+d^2)>8\sqrt2\,d(1+d^2).
$$
The left side is $321058167/40960000$ and the coefficient of $\sqrt2$ on the right is $354707/64000$. The difference of their full squares is $9014445899089/1677721600000000>0$. By convexity $f(t)>0$ for $t\ge d$. Concavity of $f(t)-t^2$ gives $f(t)\ge -t(d-t)$ for $0\le t\le d$.

Consider a recorded tile in its favourable frame, of slope $t>0$. Its incoming normal $p$ satisfies $|p|<1$, allowing $p=0$ at the wall. Thus
$$
 2u>g(|p|)+H(t,p)-1-2p v.
$$
On $[-1,0]$ the right side is at least its value at zero. On $[0,t]$ and $[t,1]$ it is concave, and it increases on $[t,1]$ since $W_t-2v>0$. Consequently
$$
 2u>\min\{2w_t,\ g(t)+F_t-2t v\}.
$$
Since $u<w_t$, it follows that $0>J_i(t)>f(t)$. In particular $0<t<d$.

For every favourable tile and every $d\le q\le1$ one has $J_i(q)\ge0$. If it were negative the coordinate would be recorded. Its slope $t$ would lie in $(0,d)$, and
$$
 J_i(q)=J_i(t)+2(w_t+v)(q-t)>-t(d-t)+t(q-t)\ge0.
$$
The second inequality uses $2(w_t+v)>t$, as proved next.

In the transverse ray the slope is $-t$, giving
$$
 2v>\min\{2w_t,\ g(t)+F_t+2t u\}. \tag{B}
$$
Indeed on $[0,1]$ the right side of the centre recurrence is at least its value at zero since $H(-t,p)=1+2w_t+T_t p$ and $g(p)\ge Kp\ge 2pu$. On $[-1,0]$ concavity on the two linearity intervals and monotonicity on $[-1,-t]$ suffice. In particular $2v>Kt$ since $2w_t/t\ge K$ by concavity of $w_t$. For $0<t<d$, $2w_t/t>1-K$, by monotonicity and evaluation at $d$ (even $2w_{3/5}/(3/5)>1-K$). Hence $2(w_t+v)>t$ as required.

An opposing diagonal pair needs $J_i(q)+J_j(q)<0$ in its joining frame. Section 3 of Rays.md gives $0<q\le1$, so $q<d$. Finally, section 4 of Rays.md gives $J_j(p)+2F_p<0$ at the predecessor of a recorded tile, and $0<p<1$ by the wall and sign arguments and the first assertion above. Since $J_j(p)+2F_p>g(p)-p+2F_p=f(p)$, this forces $p<d$. The same backward-step argument applies to arbitrary strict incoming normals in this range, since no use of the supplying tile is needed in the case $|p|<1$.

## An additional diagonal forced by a record

Suppose tile $B$ has a recorded horizontal coordinate. Orient the board so it moves right and down. Its offsets are $(u,-V)$ in right-up axes, and it has slope $-a$, $0<a<43/80$. Let $D$ be one cell down and left. Suppose $D$ moves right and up with offsets $(x,y)$, and that it starts at the left wall or the tile immediately preceding it from the left also moves up and has no horizontal record. Then $D,B$ must separate on a predominantly vertical side normal. This extends an implication from the small-angle proof to the whole displacement neighbourhood at arbitrary tilt.

We first record numerical consequences of (B) at a favourable tile with positive slope $t$ and transverse magnitude $v$. With $d_t=(1-(1-t)/h_t)/2$,
$$
 v/t-F_t w_t/t^2 > .121,\qquad (d_t-v)/t <.293. \tag{C}
$$
If $t\le43/80$ the first bound improves to $.207$. To check these constants, write $r=t/(1+h_t)$, so $w_t/t=(1-r)/(2h_t)$, $d_t/t=(1+r)/(2h_t)$. For the $w_t$ alternative in (B), the first expression is greater than $(1-r)^2/(2h_t)$, decreasing to $(2-\sqrt2)^2/(2\sqrt2)>.121$. At $43/80$ it is still above $.207$, using $r<.26$, $h_t<1.14$. The second is below $r/h_t$, increasing to $(\sqrt2-1)/\sqrt2<.293$ since $t\le1$. For the other alternative use $v/t>K/2+r/2$, $w_t/t\le1/2$, $d_t/t\le(1+r)/2$.

Since $u+a V<B_a$, (C) gives $w_a-u>.207a^2$. Both components of the centre difference $(1+u-x,1-V-y)$ are positive. A separating normal must have both components positive, except possibly a negative vertical component if the horizontal difference exceeds one. A horizontal side normal $(1,p)$ with $-1\le p\le0$ is impossible. Indeed $H(-a,p)\ge1+2w_a+pT_a$ by expansion, while the other projected width is at least one, so separation would require
$$
 u>w_a+x-p(1-V-y-T_a/2)>w_a.
$$
This uses $V+y\le K<1/2$. Reversing the projection sign cannot separate since $1-V-y<1$.

The only other possible near-horizontal side normal is $(1,p)$ with $0<p\le1$ supplied by $D$. Write $E_D=x+p y-B_p$. We claim $E_D>.121p^2$. At the wall $x>w_p$, and (C) gives this immediately. Otherwise let $r$ be the incoming normal slope, $|r|<1$. The preceding tile $j$ has $J_j(r)\ge0$ for $0\le r\le1$ by the hypothesis. For $r<0$ it satisfies $J_j(r)\ge (1-K)|r|$. By the recurrence in Rays.md,
$$
 2E_D>J_j(r)+2F_p+(T_p+2y-1)(p-r)\qquad(r\le p).
$$
For $r<0$ the lower bound is at least its value at zero since $1-T_p-2y\le1-K$ as in section 4 of Rays.md. On $[0,p]$ drop $J_j(r)$ and use the minimum of the two affine endpoint values. If $r>p$ the expression after $J_j(r)$ equals $2F_p+(W_p+1-2y)(r-p)\ge 2F_p$. Thus $E_D>\min(F_p,p y-F_pw_p)>.121p^2$ by (C).

Finally, horizontal separation would require
$$
 1+u-x+p(1-V-y)>(h_p+H(-a,p))/2,
$$
or $u>w_a+E_D+p(V-d_a)$. This implies
$$
 .207a^2+.121p^2 < .293ap ,
$$
contradicting $4(.207)(.121)>.293^2$. A negative horizontal component cannot give a separating normal of positive vertical component because $1-V-y<1$. For a negative vertical component and predominant vertical axis the projection with vertical component $-1$ is at most $(1+b)-(1-K)=b+K<1$, again impossible. Thus the remaining side normals have positive components and are predominantly vertical. The same rule holds after reflections and transposition.

## Two useful smaller bounds

Every recorded coordinate has displacement **below .106**, improving the previous .175. Indeed the recording inequality and (B) give
$$
 u<\max\left\{\frac{w_t}{h_t+t},\,
 \frac{t-(1+t)F_t-tg(t)}{2(1+t^2)}\right\}.
$$
The first entry is increasing up to $d=43/80$. Its derivative has the sign of $1-t-h_t(1+t-h_t)$, which decreases there and is positive at $d$ (use $h_d<1.1354$ in $2+t^2-t-h_t(1+t)$). Its endpoint value is below $.106$ by $h_d>1.1353$. In the second entry use $g(t)>.414t$ and $F_t>.46t^2$. The required positivity reduces to
$$
 .212-t+1.086t^2+.46t^3>0.
$$
The tangent bound $t^3\ge t/3-2/27$ leaves a quadratic with negative discriminant.

Also, at any marked adverse tile passed by the backward propagation with $E_i<0$, the slope $t$ is below **.221**. Its recorded displacement $V$ is below $w_{.221}<.097$. To see this, repeat the marked estimate of section 4 of Rays.md with $g(|p|)$ in place of $KP(p)$. It suffices to check $-1<p<1$ by the first result above. Concavity on the two positive intervals split at $t$ gives the same endpoint test. The negative interval still gives at least the value at zero since $g(|p|)\ge K|p|$. The resulting bound is
$$
 E_i>\min\{2w_t-2tV+3F_t-t,\ g(t)+4F_t-t\}.
$$
The first term is nonnegative as in Rays.md and the second is convex, being $f(t)+2F_t$. It vanishes at zero and is positive at $.221$, as is checked from $5h_t+(1+t)/h_t-6-\sqrt2\,t$ by substituting $h_{.221}>1.0241$ (the function increases in $h_t$) and $\sqrt2<1.4143$. This proves the claimed bounds.

The same $.221$ slope bound holds at **every favourable predecessor traversed in the backward propagation**, except for the tile that starts the propagation. Indeed $J_j(p)+2F_p<0$ at the predecessor for an incoming slope $0<p<d$. The predecessor is recorded at a slope $0<s<d$. The minimum of $J_j(p)+2F_p$ on $[0,d]$ occurs at $s$. To its right the function increases. To its left the derivative is bounded above by
$$
 K-1-T_d+2d/h_d=K-1+(3d-1)/h_d<0
$$
using $h_d>1.1353$. Consequently $0>J_j(s)+2F_s>g(s)+4F_s-s$, giving $s<.221$ again. In particular every intermediate tile in the propagation, whether favourable or marked adverse, satisfies this bound.

This estimate can be iterated. If $k$ favourable tiles lie *strictly later* on the propagated segment towards its originating record (count the origin), a favourable intermediate tile of slope $s$ satisfies
$$
 J_j(s)+2k F_s<0,\qquad g(s)+(2+2k)F_s-s<0 .
$$
For $k=1$ the result holds even with intervening marked tiles, by the preceding argument. Induct backwards, maintaining $E_i+2k F_t<0$ where during the induction $k$ counts favourable tiles from $i$ to the origin, including $i$ if favourable and excluding the origin. At a favourable intermediate tile this agrees with the count in the statement. A marked tile immediately preceding the origin starts with $k=0$ and $E_i<0$ as required. For a step between intermediate tiles the side normal is supplied by one of the two, so $p\le.221$ by their slope bounds and the exclusion of steep normals. Each ray has at most five tiles including the unmarked adverse stopping tile. Thus any step with intermediate predecessor has $k\le2$. In (4) of Rays.md the part following $J_j(p)$, with the extra $2kF_t$, is at least $(2+2k)F_p$. For $p\le t$ this is immediate from the old bound. For $p\ge t$ use $(2+2k)F'(p)\le6(.221)<2-K$. The minimum of $J_j(p)+(2+2k)F_p$ on $[0,.221]$ occurs at $s$ in both sign cases since $6(.221)<1+T_{.221}-K$. This passes the bound to $E_j$ with the count increased by one for a favourable predecessor and unchanged for a marked predecessor. The corresponding favourable slope bounds for $k=1,2,3$ are $.221,.142,.106$ respectively, by convexity and substitution into $(3+2k)h_s+(1+s)/h_s-4-2k-\sqrt2\,s$.
