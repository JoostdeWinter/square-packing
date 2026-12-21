# A stronger chain test for further work

The variant below tightens one mathematical estimate in the chain test. I tried it on eight cases that had already resisted the side-6 search. All eight hit a search limit again. I kept this experiment separate from both results so future work can reproduce the test without changing the verifier.

This note uses the notation of sections 8–9 in PROOF.md. It concerns only the optional search at side 6. The full 5.98 proof is independent of every chain test. Both tests here apply under exactly the longitudinal-separation premise of section 8 and with all slopes of magnitude at most 0.620.

## 1. Better weights in the sign test

With $c=(1+z^2)^{-1/2}$ and $F(z)=1/c-1$,

$$
h(z,t)-1 = F(z)+c\{|z-t|+z(t-z)\}.
$$

Thus for $|z|\le e$ it suffices to take the cost per unit slope change to be

$$
K=\frac{1-e}{1+e^2/2}
$$

since $c\ge1/(1+e^2/2)$. Only the tilt of the tile itself enters $e$. In particular the neighbouring tilts need not enlarge this bound. This proves the sign test with a stronger weight by the same level integral.

## 2. A penalty only for crossing zero

Write $p,q$ for the incoming and outgoing separating slopes at a tile. For $p\le q$ and $z\ge0$, let $d=0$ except for $p<0<q$, when

$$
d=\frac{z(-p)}{z-p}.
$$

Then

$$
h(z,p)+h(z,q)-2\ \ge\ c(1-d)(q-p)\ \ge\ (1-F(z)-d)(q-p).
$$

For the proof use $2F(z)/c\ge z^2$. After dividing the left side by $c$ and subtracting $q-p$, a lower bound is

$$
2(p-z)_+ + 2(z-q)_+ +z(p+q-z)
\ \ge\ zp + (2-z)(z-q)_+.
$$

Here the positive part is $w_+=\max(w,0)$. For $p\ge0$ this is nonnegative. For $q\le0$ it is at least $z(2-z+p)\ge0$. If $p<0<q$, write $r=-p$. Since $d\le2-z$, the last bound is at least $-zr+d(z-q)=-d(q-p)$. The second inequality follows from $1-c\le F(z)$ and $c\le1$.

For $z<0$ replace $(p,q,z)$ by $(-q,-p,-z)$, and for $p>q$ first exchange $p,q$. Hence a positive increment $q-p$ incurs a penalty only if it crosses zero. A positive $z$ then needs a negative incoming slope, which must be the previous tile's tilt. A negative $z$ needs a positive outgoing slope on the next tile. For a negative increment, interchange previous and next.

For either sign of the increment, let $d_i^+$ or $d_i^-$ bound the possible penalty on that tile. For each of the two opposite-sign neighbour combinations use $ab/(a+b)$ where $a,b$ bound the respective absolute tilts. It is increasing in both arguments. Use zero for a missing neighbour, a zero magnitude or a sign that cannot occur. Take the larger of the two penalties for each direction. Using this bound even when a zero crossing is impossible only loses strength.

Recall that $Y_i\le y_i-F(z_i)/2$ and $Z_i\ge y_i+F(z_i)/2$ from section 9. If

$$
\max_i (Z_i+d_i^-/2) - \min_i(Y_i-d_i^+/2)\le1,
$$

choose $M$ between the maximum minus $1/2$ and the minimum plus $1/2$. For a positive increment the inequalities give $y_i-M\ge-(1-F(z_i)-d_i^+)/2$. For a negative one they give $y_i-M\le(1-F(z_i)-d_i^-)/2$. The width bound therefore gives

$$
\tfrac12(h(z_i,p)+h(z_i,q)-2)+(q-p)(y_i-M)\ge0
$$

at every tile. Summing cancels $M$ and contradicts strict longitudinal separation.

For tilts bounded by $a/1000,b/1000$ in the implementation, the half-penalty in millionths is rounded up to $\lceil 500ab/(a+b)\rceil$. Cost $K$ is rounded down to millionths. The largest numerator in the half-penalty fits a signed 32-bit integer, and the calculation of $K$ uses signed 64-bit multiplication.


## 3. Testing the variant

The small patch adds mode bit 131072. The compiled experiment uses the full set of rules in mode 61189 plus this bit. The search caps can leave unresolved branches. The following commands run the first case from the root of the extracted package on a Linux system with GNU patch. An incomplete result exits with code 1.

```sh
patch -o trial.cc check.cc < research/chain.patch
g++ -std=c++17 -O3 -DBINS=64 -march=native -mprefer-vector-width=512 trial.cc -o trial
./trial 1780 6 13 3250 192261 90 6000 0
```

The example targets x86-64. Omit the vector-width flag on other architectures. The table records the returned statuses and search counters with this variant. The full baseline tables remain in the parent folder. Change only the first argument of the executable to repeat a different row.

| Class | Status | Nodes | Maximum depth |
| ---: | --- | ---: | ---: |
| 1780 | INCOMPLETE | 785 | 56 |
| 639 | INCOMPLETE | 3,250 | 38 |
| 762 | INCOMPLETE | 673 | 56 |
| 1176 | INCOMPLETE | 2,813 | 56 |
| 2725 | INCOMPLETE | 1,256 | 56 |
| 2710 | INCOMPLETE | 2,163 | 56 |
| 859 | INCOMPLETE | 3,250 | 40 |
| 810 | INCOMPLETE | 3,250 | 44 |
