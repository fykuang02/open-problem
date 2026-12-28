# A polynomial lower bound for the half-filled correlation deficit

**Partial result for [Physics Commons PC-91100](https://github.com/OpenRSI-Foundation/physics-commons/issues/9668).** For every hopping range $R\ge2$, set $p=4R-1$, $a=(1-\sqrt{1-1/R})/2$, $\rho=pa-1$ and $A=1/4-R\rho(1-\rho)$. Then

$$
\boxed{\displaystyle I_R-L_R\ \ge\ \frac{4A^3}{9 R p^4}.}
\tag{1}
$$

In particular $\liminf R^5(I_R-L_R)\ge 1/36864$. A second result identifies a class of perturbations where the exponent $10/3$ is sharp. Start from any union of $(p-1)/2$ whole grid cells, and expand its occupied arcs outwards to half filling. If a fixed positive fraction of the added length goes into gaps initially one cell wide, then $I(E)-L_R=\Omega(R^{-10/3})$. The exponent is attained within this class along the primes $p=4R-1$. Unequal movements and arbitrary correlations between the ends are allowed in the lower bound.

[Zhang and Cui, proposal #9668 and accompanying proof, §§2–8](https://github.com/DelicateNorman/fermion-pauli-hole/blob/754b1b11a376a433c25b223e024e9a99a6256980/proof.tex) proved strict positivity at every range and a prime-subsequence upper bound $O(R^{-13/4})$. [Soga, #10303](https://github.com/OpenRSI-Foundation/physics-commons/issues/10303) already disproved the proposed positive scaled liminf by improving this to $O(R^{-10/3})$. The matching lower estimate there concerns those specific examples. Here the new question is how small the gap can be, uniformly over the choice of sea. The key to (1) is a half-integer occupation count, which holds even if all the arc ends are far from a common grid. It forces a nonzero *smoothed* discrepancy on grid harmonics.

## 1. Overlap and a folding inequality

Write $f=1_E$ for the occupied momenta in turns on $\mathbb T=\mathbb R/\mathbb Z$ with normalized measure $1/2$ for $E$. The set is a union of at most $R$ arcs. Write $f_n=\int f(t)e^{-2\pi i n t}\,dt$. The magnitude of the connected density deficit at $n\ne0$ is $|f_n|^2$. With $|t|$ the circle distance from zero, put

$$
F(t)=\int f(x)f(x+t)\,dx-1/4,\qquad
F_*(t)=R(a-|t|)_+-Ra^2.
$$

Both have zero mean, $I(E)=\sum_{n\ne0}|f_n|^4=\|F\|_2^2$, and $L_R=R^2(2a^3/3-a^4)=\|F_*\|_2^2$. The overlap loss from translation is at most $R|t|$. Since $Ra(1-a)=1/4$, the expansion in §2 of the proposal gives

$$
\Delta= I(E)-L_R
=\|F-F_*\|_2^2+2R\int_{|t|\le a}(a-|t|)(F-F_*)(t)\,dt.
\tag{2}
$$

Both terms are nonnegative. In particular, writing $c_n=R\sin^2(\pi n a)/(\pi n)^2$ for the nonconstant coefficients of the tent,

$$
\sum_{\ell\ne0}(|f_{p\ell}|^2-c_{p\ell})^2\le\Delta .
$$

Fold all the cells onto one circle of unit length, defining

$$
Q(u)=\sum_{j=0}^{p-1} f((u+j)/p)-p/2 .
$$

It has mean zero and Fourier coefficients $p f_{p\ell}$ for $\ell\ne0$, by changing variables. Its values are half-integers almost everywhere, and its total variation is at most $2R$ because each original end contributes a unit jump at its folded location. This also counts the seam at zero with periodic conventions.

For $0<h\le1/4$ let $B_h=1_{[-h,h]}/(2h)$ on the circle. Then

$$
\boxed{\displaystyle
\|B_h*Q\|_2^2\le R\rho(1-\rho)+p^2\sqrt{\frac{\Delta}{3h}}.}
\tag{3}
$$

Indeed $R(a-1/p)(1-a-1/p)=1/(4p^2)$ gives $0<\rho<1$. Parseval on an interval of length $\rho$ gives
$p^2\sum_{\ell\ne0}c_{p\ell}=R\rho(1-\rho)$. Each squared Fourier multiplier of the box is at most one, and the sum of their squares is $\|B_h*B_h\|_2^2=1/(3h)$ by integration of the triangle. Apply Cauchy–Schwarz to the discrepancy in the preceding display.

## 2. Universal bound

Off the $h$-neighborhoods of the at most $2R$ folded ends, the average $B_h*Q$ is equal to $Q$, so

$$
\|B_h*Q\|_2^2\ge (1-4Rh)/4 .
$$

The quantity $A$ in (1) is positive. Indeed $a\le(1-1/\sqrt2)/2<1/6$, $p\ge7$ and $R\rho=1/[4p(1-a-1/p)]<1/(2p)$. Combining with (3) yields $\Delta\ge 3h(A-Rh)^2/p^4$ for $Rh\le A$. Taking $h=A/(3R)$ gives (1), including for seas with fewer arcs. Since $A\to1/4$ and $p/R\to4$, the stated liminf follows.

This argument quantifies a feature of *every* Fermi sea at half filling. The occupation count cannot be constant when folded an odd number of times. The number of jumps prevents this obstruction from disappearing under averaging on a scale of order $1/R$.

## 3. A lower bound for outward expansion

Suppose now that the initial occupied set consists of $(p-1)/2$ of the $p$ equal cells of width $b=1/p$, with at most $R$ occupied runs. Move the ends only outwards, adding a total length $\mu=1/(2p)$. In each initially empty gap of length $b$ let $d_j$ be the sum of the distances added from its two ends. Fix $0<\beta\le1$ and assume

$$
\sum_j d_j\ge \beta/(2p).
\tag{4}
$$

There is no condition on which of the other gaps receive the remaining length. Rotate so that the initial boundaries are on $b\mathbb Z$.

First, on $0\le t\le b$, each occupied run has length at least $b$. The loss under translation equals the sum of $\min(t,\text{gap length})$ over the gaps, since strips arriving from different runs cannot overlap and a strip can cross only one gap. Thus $(F-F_*)(t)\ge\sum_j(t-b+d_j)_+$ there, with an additional nonnegative linear term if there are fewer than $R$ runs. As $a>b$, the edge term in (2) gives

$$
\Delta\ge4R\sum_j\int_{b-d_j}^b(b-t)(t-b+d_j)\,dt
=\frac{2R}{3}\sum_j d_j^3 .
\tag{5}
$$

Take $H=p^{-5/3}$ and $h=pH=p^{-2/3}$. If $\sum_{d_j>H}d_j\ge\beta/(4p)$, then (5) gives $\Delta\ge(\beta/24)p^{-10/3}$.

Otherwise at least $\beta/(4p)$ of the added material lies within distance $H$ of grid vertices. Let $G$ count the folded added material, so $G\ge0$, $\int G=1/2$ and $Q=G-1/2$. The initial count is spatially constant. At least $\beta/4$ of the mass of $G$ lies in $[-h,h]$ and hence the same mass of $B_h*G$ lies in $[-2h,2h]$. Cauchy–Schwarz gives

$$
\|B_h*Q\|_2^2\ge\frac{\beta^2}{64h}-\frac14.
$$

For sufficiently large $p$ depending only on $\beta$, the difference of this last lower bound and $R\rho(1-\rho)$ is at least $\beta^2/(128h)$. Now (3) gives $\Delta\ge 3\beta^4 p^{-10/3}/128^2$. This proves the second lower bound. A necessary condition for an outward expansion to beat this order is that the fraction in (4) tend to zero.

## 4. Sharpness in the restricted class

For clarity, here is how to enforce (4) within [Soga's sparse construction, §§1–4](https://github.com/gawakkyu0603-bit/physics/blob/4ca245a0a4223bebaa8e594e57bbfd2980bad025/OpenRSI-Physics/physics-commons-pc91100/solution.md). Only the restriction of the pool of selectable pairs is needed. We give the estimates to make clear why that restriction is harmless.

Take $p\equiv3\bmod4$ prime and occupy the cells centered at $j/p$ for nonzero squares $j$. Let $c_j$ be these bits and $s_j=c_j-c_{j-1}$ the jumps at $x_j=(j-1/2)/p$, with indices modulo $p$. Then

$$
\sum_j c_j c_{j+m}=R-1+R1_{m=0},\qquad
\sum_j s_j s_{j+m}=R(2\,1_{m=0}-1_{m=1}-1_{m=-1}).
\tag{6}
$$

Indeed $2c_j=1+\chi(j)-1_{j=0}$ with the odd quadratic character $\chi$. For $m\ne0$, summing $\chi(1+m/j)$ over $j\ne0$ gives $-1$ and yields (6) by expansion and differencing. See also [Mertens and Bessenrodt, §3](https://arxiv.org/pdf/cond-mat/9707104) for the discrete Legendre sequence. Thus there are $2R$ ends. The centered overlap $F^0$ of the unexpanded cells is $R(b-|t|)_+-Rb^2$ by linear interpolation, so $\|F^0-F_*\|_\infty=O(p^{-2})$.

**Selecting pairs.** The second identity at $m=1$ counts exactly $R$ spacings of one cell between consecutive ends, since any two adjacent nonzero jumps are opposite. Of these spacings $R/2+O(1)$ are gaps. Indeed reflection followed by interchanging the bits leaves the pattern unchanged except at cell zero, so it interchanges the counts of the local words $101$ and $010$ up to $O(1)$. On removing the exceptional end indices $0,1$ and the fixed point of $j\mapsto1-j$, the other ends form reflected pairs with equal jumps. Retain only pairs having at least one end adjacent to a one-cell gap. There remain $M\asymp p$ pairs since distinct gaps have disjoint ends.

Take $k=\lfloor p^{2/3}\rfloor$ such pairs with union of indices $S$ and with

$$
\sum_m \#\{(i,j)\in S^2:j-i=m\}^2\ll k^2+k^4/p.
$$

For a uniform sample without replacement, each quadruple of equal differences using $d$ pairs is retained with probability at most $(k/M)^d$. For $d\le2$ there are $O(M^d)$ possibilities. For $d=3,4$ there is a singleton pair occurrence, whose index is determined by the other three, giving $O(M^{d-1})$ possibilities. The claimed choice follows by expectation. Move each selected end to $x_j-s_j w$ with $w=1/(4pk)$. This gives exactly half filling and (4) with $\beta=1/2$.

**Overlap cost.** Write $g=f-f^0$ for the added strips, $C(u,v)(t)=\int u(x)v(x+t)\,dx$. Split $g$ into its even and odd parts. At each selected $x_j$ their shapes in local coordinates $z$ are respectively $1_{|z|<w}/2$ and $-s_j\operatorname{sgn}(z)1_{|z|<w}/2$ by reflection.

* Since $f^0(x)+f^0(-x)=1-q(x)$ for the central cell $q$, the centered even cross term is $b\mu-C(q,g_{\rm even})$. Its squared norm is at most $2wb\mu$, by the mean and the pointwise bound from at most two windows.
* $C(f^0,g_{\rm odd})$ is a sum of disjoint tents $-(w-|t-m/p|)_+/2$ with multipliers $A_m=\sum_{j\in S}s_js_{j-m}$. This follows by integrating across the unique possible jump in each window. By (6), $\sum A_m^2\le 8Rk$. The squared norm including the reversed cross term is $O(Rkw^3)$.
* $C(g,g)$ near $m/p$ is bounded by $w$ times the pair count at $m$ and vanishes outside these neighborhoods of radius $2w$. Its centered squared norm is $O((k^2+k^4/p)w^3)$.
* The edge term vanishes on $|t|\le b-2w$ and costs $O(Rkw^3)$ elsewhere inside $|t|\le a$, since $a-b=O(p^{-3})$, $\|F-F^0\|_\infty\le3\mu$ and $\mu=2kw$.

Combining these bounds with (2) gives $\Delta=O(p^{-10/3})$. Thus the lower bound in §3 is sharp even with the extra restriction that at least half the filling correction goes into initially one-cell gaps. The upper estimate uses Soga's method and does not improve his order for the unrestricted minimum.

## Scope and checks

The sharp exponent for unrestricted $I_R-L_R$ remains open. Neither a sign constraint on movements nor the existence of an underlying grid follows from (1). The finite-block entropy problem [#9153](https://github.com/OpenRSI-Foundation/physics-commons/issues/9153) concerns the same admissible seas and a different functional. For background on the role of the Fermi points see [Jones](https://arxiv.org/abs/2202.11728).

Run `python -B -I -X utf8 check.py` in this directory. The [exact rational tests](check.py) check folded smoothing, the discrepancy bound, the edge inequality and the selectable pair counts. The [output](check_output.txt) is supplementary to the proof. See the [research log](log.md).
