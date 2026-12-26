# Controlling the reverse transition sum

We sharpen [Kernel §§4–5](kernel.md). The [tail argument](tail.md) further improves the integrated bound below and removes the additive logarithm. Suppress the fixed shape $J$ from $\mathcal A=\sum_i J_iA(e_i)$, $B=B_J(s)$, $T=T_J(s)=\mathcal A B$, and $W=W_J(M)$. Write $Z=\max_i\xi_i$ and $\mathcal B=\sum_x G(x)^2$ for the longest axial length and the bubble. In particular $B$ and $\mathcal B$ are different. As before $M=2^{n+1}$, $U=\log M$, $a_U=-\log W/U$ and $E=\log(W/W^{\rm rev})$.

We prove the pointwise bound and integrated comparison
$$
 \boxed{\quad
 \mathcal A\le T\le C_J\sqrt{\mathcal A},\qquad
 0\le E\le\min\{a_U-1/2,\ a_U/4,\ 1-a_U\}\,U+O_J(\log U).
 \quad}                                                        \tag{1}
$$
In particular $E\le U/5+O_J(\log U)$. This improves the loss $U/4$ in Kernel (9). Since the two shapes' losses are nonnegative, their **difference** has the same bound in absolute value. If the reverse widths have the same logarithmic power and both true exponents exist, their inverse exponents can differ by at most $1/5$. We have no proof that the reverse widths do agree in this sense.

## 1. Close displacements of independent sinks

For $x\ne0$ define $d(x)=\max_i |x_i|/\xi_i$. By coordinate monotonicity and [Folding (6)](folding.md),
$$
 A(x)\ge1-e^{-d(x)/2}.
$$
Let $X,Y$ be independent with law $G/s$, $e$ any nearest-neighbour vector, and $V=Y-X+e$. For $1/Z\le t\le1$,
$$
 \Pr\{d(V)\le t\}\le C_J t^2.                      \tag{2}
$$
Set $d(0)=0$ here. We give details because the three lengths need not be comparable.

It suffices to work at large $s$. Denote the lengths in decreasing order by $Z,L,l$. If $tl<1$, the number of lattice points in the indicated box is at most $CtZ(1+tL)$ since $tZ\ge1$. Every value of $V$ has probability at most $\mathcal B/s^2\le C_J/(s Z)$ by Cauchy–Schwarz and [Thermal (1)](../fixed-ratios/thermal.md). Thus the box probability is at most $C_J(t/s+t^2L/s)\le C'_J t^2$ since $L\le Z\le C_J s$ and $t\ge1/Z$.

If $tl\ge1$, partition each coordinate into consecutive integer intervals of length $h_i=\lceil t\xi_i\rceil$. Use nonnegative intervals starting with $[0,h_i-1]$ and negative intervals starting with $[-h_i,-1]$, numbered from zero outwards on each side. Inside each octant the masses of the resulting cells under $G/s$ are nonincreasing in the three interval numbers separately, by [coordinate reflection](../fixed-ratios/planes.md). The mass of any one coordinate interval is at most $h_i/\xi_i\le2t$ by [Planes (1)–(2)](../fixed-ratios/planes.md).

For a cell with numbers ordered as $a\ge b\ge c$ after sorting, its mass $p$ satisfies $p\le2t/[(a+1)(b+1)]$. Indeed all cells obtained by decreasing the first two sorted numbers have mass at least $p$ and lie in the one coordinate interval with label $c$. Sum over the eight octants and six possible orders to obtain
$$
 \sum_{\text{cells}}p^2\le C t^2
    \sum_{a\ge b\ge c\ge0}\frac{1}{(a+1)^2(b+1)^2}\le C' t^2 .
$$
The sum over $c$ contributes $b+1$ and that over $a\ge b$ costs at most $C/(b+1)$. On $d(V)\le t$ the coordinates of $X,Y$ differ by at most $h_i+1\le2h_i$. Each cell therefore has only boundedly many possible partner cells in either direction. Independence and $2pq\le p^2+q^2$ give (2). The remaining bounded levels follow by enlarging the constant since $t\ge1/Z$.

For the actual current experiment with the axis chosen in proportion to $J_i$, the joint law of the symmetrized displacement and disconnection has masses $\mathcal A L_s(x)/\sum_iJ_i$ by [Kernel (2)](kernel.md). Dropping disconnection bounds this law by the mixture of the independent-sink laws just estimated, with the same symmetrization. The nonzero displacements with $d\le t$ have joint mass at most
$$
 \min\{\mathcal A/\textstyle\sum_iJ_i,\ C_J t^2\}
$$
for every $0<t\le1$ since below $1/Z$ the set is empty. Now $T/\sum_iJ_i$ integrates $1/A(x)\le1+2/d(x)$ against that joint law. Write $a=\mathcal A/\sum_iJ_i$. By the tail formula for the reciprocal, the bound is at most
$$
 3a+2\int_0^1\min\{a/t^2,C_J\}\,dt
 \le C'_J\sqrt a .
$$
Split at $\sqrt a$. For bounded levels the pointwise estimate in Kernel §4 and the positive lower bound on $\mathcal A$ suffice. This proves the first part of (1).

## 2. A density bound for the derivative of the row

By the switched pair-product majorant in [Kernel §1](kernel.md), $H(x,y)\le2\mathcal B$ by Cauchy–Schwarz. Combining (2) of that note with [Thermal (1)–(3)](../fixed-ratios/thermal.md),
$$
 L_s(x)\le\frac{C_J\mathcal B}{s^2\mathcal A}
     \le\frac{C_J}{s Z\mathcal A}\le \frac{C'_J}{Z^2}.
$$
We used $\mathcal B\le C_J s/Z$ and $Z\le C_J s\mathcal A$. Write $r(x)=\|x\|_\infty$. By Kernel §4,
$$
 B-1\le2Z\sum_{x\ne0}\frac{L_s(x)}{r(x)}
       \le C_J Z^{1/3}\qquad (Z\ge1).                            \tag{3}
$$
Indeed split at $r=Z^{2/3}$. Inside, the sum before multiplication by $2Z$ is bounded by $C Z^{-2}\sum_{r\le Z^{2/3}}r$. Outside, use the unit mass of $L_s$. The same estimates give
$$
 (B-1)/\mathcal A\le C_J s\sum_{x\ne0}L_s(x)/r(x).               \tag{4}
$$
Enlarge the constant on bounded levels using $Z\le C_J s\mathcal A$ there as well.

## 3. A fourth moment on the thermally relevant levels

By (3) and $Z\le C_J s\mathcal A$ we have $B^4\le C_J(1+Z)B\le C'_J s\mathcal A B$ since $s\mathcal A$ is bounded below. This cancels the reciprocal disconnection weight exactly in one direction,
$$
 \int_{s\le M^4} B^4\,d\pi_{J,U}
 \le\frac{C_J}{W}\int_1^{M^4}\frac{sB}{M^2+s^2}\,ds
 \le\frac{C'_J(1+U)}{W}.
$$
Indeed [Kernel (5)](kernel.md) bounds the integral on each dyadic interval $[m,2m]$ before division by $W$ by $C_J m^2/(M^2+m^2)$. The omitted probability is at most $d_J(M^4)/W\le C_J/M$ by the two thermal bounds, where $d_J(s)=\beta_c(J)-b_J(s)$. With $p_*=\pi_{J,U}\{s\le M^4\}$, Jensen on this restricted law gives
$$
 e^{-E}=\mathbb E_\pi(1/B)
 \ge p_*^{5/4}\left(\int_{s\le M^4} B^4\,d\pi_{J,U}\right)^{-1/4}.
$$
This proves $E\le a_U U/4+O_J(\log U)$ in (1). Combine with the two bounds of Kernel (9). The maximum of $\min(a/4,1-a)$ is $1/5$.

A separate argument gives an explicit form of the first of the three bounds. The [weak cubic count (6)](../layer-comparison/field-counts.md) gives mass at most $C_J r^2$ in any sup ball of radius $r\ge1$, by integrating $\min(Cr^3,C_J u^{-3})$ in the entry cutoff $u$. Thus $\sum G_{b_J(2m)}(x)/r(x)$ over $x\ne0$ is at most $C_J\sqrt m$, by dyadic shells up to $\sqrt m$ and total mass thereafter. Integrate (4) over $[m,2m]$ using $L_s(x)=dG_{b_J(s)}(x)/ds$. Each dyadic interval now costs at most $C_J m^{3/2}/(M^2+m^2)$ before division by $W$. Their sum is $O_J(M^{-1/2})$, giving
$$
 E\le\log\left(1+\frac{C_J}{W\sqrt M}\right).
$$
All bounds concern the exact infinite-volume law. They use no assumed thermal or length exponents.
