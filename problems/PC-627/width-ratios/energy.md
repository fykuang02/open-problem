# A bound from energy correlations at several distances

Use the setting and definitions $G,p,e_0,R(x,y),v$ of [Shells](shells.md) at susceptibility $s$. Here all sets are lattice sets and the scale is denoted by $r$. Write $e_z$ for the translate of $e_0$ and put
$$
 C_s(r)=\max_{i=1,2,3}\operatorname{Cov}(e_0,e_{r e_i}),\qquad
 F(H)=\sum_{x\in H}G(x),\qquad Q_l=\{x:\|x\|_\infty\le l\}.
$$
The spatial estimate in §1 needs no exponent assumptions. Its power consequences in §2 are conditional. In particular an energy bound at the critical point alone is not a bound at the subcritical levels used here.

## 1. A finite family of separated measurements

For large $s$ let $r_*$ be the largest power of two at most $\min_i\xi_i(s)$ and $T=\lceil 4\log(s)\max_i\xi_i(s)\rceil$. Use powers of two $4\le r\le r_*$. Put $l_r=32r$ except that $l_{r_*}=\max(32r_*,2T)$. For a sign vector $\epsilon$ let
$$
 B_{r,\epsilon}=\{x:4r\le\epsilon_j x_j<5r\quad(j=1,2,3)\},
 \qquad b_r=F(B_{r,\epsilon}),\qquad
 A_r=F(Q_{l_r})/\min(b_r,b_{2r}) .
$$
Sign symmetry makes $b_r$ independent of $\epsilon$. At the top take $b_{2r_*}=b_{r_*}$ by convention. At scale $r$ make the following pairs of sets.

* Divide $r\le\|x\|_\infty<2r$ into sectors by the first maximizing axis and the signs of the three coordinates, assigning zero a positive sign. At $r_*$ use the whole region from $r_*$ through $T$ inclusive. Pair each sector with the corner $B_{r,\epsilon}$ of matching sign in the maximizing coordinate and opposite signs in the other two.
* Pair two corners at scale $r$ if their signs differ in exactly one position.
* For $r<r_*$ pair each corner with the corner of the same signs at $2r$.

For a pair $U,V$ write $S_U=\sum_{x\in U}\sigma_x$. Define
$$
 P_r=\max_{U,V}\frac{\operatorname{Cov}(e_0,S_U S_V)}{F(Q_{l_r})}.
$$
All these pairs have separation at least $r$ and are each on a common side $\epsilon_i x_i\ge r$ of the origin for some signed axis. We claim
$$
 \boxed{\quad
 P_r\le \min\{v,\ C l_r^3\sqrt{C_s(r)}\},\qquad
 v\le C_J+C_J\log s\sum_r A_r^2 P_r .
 \quad}                                                       \tag{1}
$$

First, [Shells (2)](shells.md) and $\|y-z\|^2\le2(\|y\|^2+\|z\|^2)$ give $D(U,V)\le p(Q_{l_r})\sum_{x\in U\cup V}p(x)\|Y_x\|^2\le p(Q_{l_r})$ for $D=R/(sv)$ since the sets are disjoint. This proves $P_r\le v$. For the energy bound reflect in $\epsilon_i x_i=r/2$, a lattice site plane. The centered bond sum at the origin is entirely on the near side. By reflection positivity and ordinary Cauchy–Schwarz,
$$
 \operatorname{Cov}(e_0,S_U S_V)
 \le\sqrt{C_s(r)}\ \langle S_U^2 S_V^2\rangle^{1/2}.
$$
Indeed the reflected energy is $e_{\epsilon_i r e_i}$ because both bond orientations are present. For these coordinate reflections one may condition on the spins on the reflecting plane in a symmetric finite box. The two halves are then independent mirror images. Apply Cauchy–Schwarz to their conditional means and take the unique subcritical limit. By the Lebowitz fourth-moment inequality the last factor is at most $\sqrt{3\langle S_U^2\rangle\langle S_V^2\rangle}$. Each second moment is bounded by $C l_r^3 F(Q_{l_r})$ since the union is inside $Q_{l_r/2}$. This proves the first half of (1).

For the converse, write $D=R/(sv)$ and let $Y_x$ be the centered vectors in [Shells (2)](shells.md). Omit both ordered tails where either point is in $Q_3$ or outside $Q_T$. By the product bound and plane tails as in [Shells §3](shells.md), their total $D$ mass is at most $C_J/v$. On the remaining set $I$ let $y_*$ be the $p$-mean on a fixed top corner, say the positive one. Expanding the square shows
$$
 D(I,I)\le\sum_{x\in I}p(x)\|Y_x-y_*\|^2.
$$
Join each $Y_x$ in its sector to the $p$-mean on its paired corner, ascend through the corners with those signs, and finally change at most three signs one at a time at the top. The squared distance is at most $C\log s$ times the sum of the squared increments by $\max\xi_i\le s$.

For the first step from sector $U$ to corner $B$, Jensen gives
$$
 \sum_{x\in U}p(x)\|Y_x-y_B\|^2
 \le 2D(U,B)/p(B)\le 2P_r A_r/v.
$$
An edge between corners $B,B'$ at scale $r$ carries total starting mass at most $F(Q_{l_r})/s$ since all paths using it start in that cube. Both corner masses are at least $F(Q_{l_r})/(s A_r)$ by definition. By Jensen the edge costs at most
$$
 \frac{F(Q_{l_r})}s\,\frac{2D(B,B')}{p(B)p(B')}
 \le 2 A_r^2 P_r/v .
$$
There are a bounded number of sectors and edges per scale. Summing and using $D(I,I)\ge1-C_J/v$ proves the converse.

## 2. What an energy power would imply

Here are explicit hypotheses for interpreting (1). For a fixed shape suppose for some $1\le p<3$ the three lengths and the **total** critical mass in cubes satisfy
$$
 \xi_i(s)=s^{1/(3-p)+o(1)}\quad (i=1,2,3),\qquad
 \sum_{x\in Q_R}G_c(x)\le R^{3-p+o(1)}.                         \tag{2}
$$
No individual axial count is used. Here $p$ in a power is a number, distinct from the probability row $p(x)$ of §1. Then $l_r/r\le s^{o(1)}$ and $\max_r A_r\le s^{o(1)}$.

For the latter conclusion use GKS and (2) for the numerator. To bound $b_r$ from below fix $\eta>0$ and take the smaller of $s$ and $t=r^{3-p+\eta}$. If this is $t$ then $\min_i\xi_i(t)\ge r$ for all sufficiently large $r$. Otherwise the lengths at $s$ already exceed or equal $r$. Apply [the subcritical box lower bound (5)](../width-comparison/profile.md) with constant 5 at this smaller level $u$, and GKS up to $s$, to get
$$
 b_r\ge c r^3 u/\prod_i \xi_i(u)
       \ge r^{3-p-\eta p/(3-p)-o(1)} .
$$
Indeed $u\le r^{3-p+\eta}$ and $1-3/(3-p)=-p/(3-p)$. Bounded $r$ use positivity at any fixed positive temperature below the limiting one. Send $\eta$ to zero. This argument is uniform over the dyadic radii and also applies to the adjacent corner when needed.

Now assume in addition for some $0<E<3$ that
$$
 C_s(r)\le s^{o(1)} r^{-2E}\quad(4\le r\le r_*,\ r\text{ dyadic}) . \tag{3}
$$
The error in (3) must be uniform over these scales. By (1),
$$
 v(s)\le s^{(3-E)/(3-p)+o(1)},\qquad
 W_J^{\rm rev}(M)\ge M^{-(3-E)/(3-p)-o(1)} .                     \tag{4}
$$
Indeed $\sum_r r^{3-E}\lesssim r_*^{3-E}$, and $db=ds/(sv)$ on $[M,2M]$ with $W^{\rm rev}\asymp W$. The same lower bound holds for $\beta_c-b(M)$. In particular $\underline\gamma\ge (3-p)/(3-E)$. This is useful when $E>p$.

For example, a sufficient extra estimate for the matching upper width bound is
$$
 P_{r_*}\ge r_*^{3-E}s^{-o(1)} .                                \tag{5}
$$
It would suffice to have it for any one of the separated pairs specified at the top. By $P_{r_*}\le v$, this gives the reverse power inequality on $v$. Integrating $db=ds/(sv)$ then yields $\gamma=(3-p)/(3-E)$ and $W^{\rm rev}=M^{-1/\gamma+o(1)}$ by [Thermal scales](../critical-comparison/thermal-scales.md). Thus for two shapes satisfying (2)–(5) with the same ratio $(3-p)/(3-E)$, even with different $p,E$, the signed average tends to zero. A two-sided energy power alone does not supply (5). The reflection estimate is an upper bound and does not control the amount of the mixed response in any given pair.

There is also a necessary condition under (2) and (3) for $1\le p\le3/2$. Coordinate monotonicity alone would not convert a cube mass bound into the same pointwise bound along a thin axis. Instead, if one also has the **full** critical count bound $\#\{G_c\ge u\}\le u^{-3/p-o(1)}$ at zero, the bubble at level $s$ is at most $s^{(3-2p)/(3-p)+o(1)}$. To see this split the row at $s^{-p/(3-p)}$, use the row sum below it and integrate the count above it. The inverse Aizenman–Graham bound then gives $v\gtrsim s/\mathcal B_s\ge s^{p/(3-p)-o(1)}$, forcing $E\le3-p$ in (3). These conditional implications do not establish (2), (3) or (5) for unequal couplings.
