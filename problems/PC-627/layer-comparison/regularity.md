# Uniform control of pairs around a critical coupling vector

Fix strictly positive $J$ and $K_*=\beta_c(J)J$ in the nearest-neighbour three-dimensional ferromagnet. Put $G_*(x)=\langle\sigma_0\sigma_x\rangle_{K_*,0}$, and denote the raw infinite-volume two-point function by $G_{K,h}(x)$ at constant nonnegative field $h$. At zero field take the free or plus state. We claim that near $K_*$,
$$
 \boxed{\qquad
 \sup_x |G_{K,h}(x)-G_*(x)|
 \le C_J\left(\|K-K_*\|_\infty^{1/2}+h^{2/5}\right).
 \qquad}                                                       \tag{1}
$$
This includes perturbations changing the ratios and either sign of the shift of temperature. For any $p>\max(2,p_+)$ from [Field counts](field-counts.md), the powers $1/2$ and $2/5$ can be replaced by $1/(p-1)$ and $2/(2p-1)$ respectively. The endpoint $p=3$ is available even if $p_+=3$.

## 1. Keeping a connected factor in a bond derivative

On a finite ferromagnetic Ising graph in nonnegative fields let $G(a,b)$ be a raw pair, $m_a$ the mean and $C(a,b)=G(a,b)-m_a m_b$. Then
$$
 0\le\operatorname{Cov}(\sigma_x\sigma_y,\sigma_a\sigma_b)
 \le\sum_{(u,v)=(a,b),(b,a)}
 [C(x,u)G(y,v)+G(x,u)C(y,v)].                                  \tag{2}
$$
An elementary current proof follows. Introduce a zero-field ghost $g$ joined to the original sites with the field strengths. In the following, all double-current masses include division by the square of the empty-source sum, and $ab$ denotes the parity set of the two labels. By switching, the covariance equals the mass with sources $xyab,\varnothing$ on which $a,b$ are disconnected in the summed current. Indeed the connected part switches to the product $G(x,y)G(a,b)$. Each disconnected configuration pairs $x,y$ with different members of $a,b$. For a specified matching $(x,u),(y,v)$ switch one pair to get currents with these two source sets. The two marked components remain disjoint. This works with repeated labels by parity cancellation, counting any site as connected to itself. If $x=y$ or $a=b$ the covariance is zero.

At least one of the two marked components avoids $g$. On the part where the component $D$ of $x,u$ avoids $g$, compare to the pair of currents with sources $xu,\varnothing$. Fix $D$ and both currents on it. All edges leaving $D$ are absent. If $y,v$ are outside $D$, the ratio of exterior sums with and without the second pair is $G_{D^c}(y,v)\le G(y,v)$ by GKS in the enlarged graph. If either is inside, this part of the mass is zero. The total mass with sources $xu,\varnothing$ and $x$ disconnected from $g$ is $C(x,u)$, since switching $x,g$ on connection gives $m_xm_u$. This proves the first product in (2). Interchange the marked components for the other product, allowing an upper bound if neither hits the ghost. The switching rule is the one in [Duminil-Copin and Tassion, Lemma 2.5](https://arxiv.org/pdf/1502.03050). Only the summed support defines $D$.

## 2. The subcritical estimate

First vary $\beta$ along $J$. Write $D=2p-1$ and use the following two bounds from [Field counts (7) and (15)](field-counts.md) for the indicated choices of $p$,
$$
 B(s)=\sum_{G_*\ge s}G_*^2\le C_p s^{2-p},\qquad
 M(h)=m_{\beta_c}(h)\le C_p h^{1/D}.
$$
All estimates below are for sufficiently small positive $h$. On finite free boxes at $\beta\le\beta_c$, GKS, GHS and [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2) give
$$
 m_x\le M(h),\quad \sum_z C(x,z)=\partial_h m_x\le m_x/h,\quad
 0\le C(x,z)\le G_*(z-x).
$$
GHS is applied to each site along the uniform field. Set $s=h^{2/D}$. Splitting by the last majorant at $s$ gives
$$
 \sum_z C(x,z)^2\le B(s)+s M(h)/h
 \le C_p h^{-2(p-2)/D}.
$$
In (2) write the raw factor as connected plus the product of means. On summing over bonds with weights $J_i$, the two connected factors cost at most a constant times the last squared norm bound by Cauchy–Schwarz and bounded degree. The remaining terms cost at most $C_J M(h)^3/h$, of the same order. Thus, uniformly in the endpoints and box,
$$
 0\le\partial_\beta G_{\beta,h}(x,y)\le C_p h^{-2(p-2)/D}.       \tag{3}
$$
Also $0\le G_{\beta,h}(x,y)-G_{\beta,0}(x,y)\le m_xm_y$ by GKS and the nonpositive truncated triple of GHS integrated in the field. At fixed $h$ integrate (3) and exhaust the boxes. At $\beta_c$ there is no jump in the magnetization by [Aizenman, Duminil-Copin and Sidoravicius, Corollary 1.4](https://arxiv.org/pdf/1311.1937#page=8). We obtain
$$
 0\le G_*(x)-G_{\beta_c-t,0}(x)
 \le C_p[h^{2/D}+t h^{-2(p-2)/D}] .
$$
Here and below a scalar inverse temperature as subscript denotes couplings $\beta J$. Choosing $h=t^{D/(D-1)}$ gives the asserted zero-field power $2/(D-1)=1/(p-1)$.

## 3. The ordered side without an infrared bound on the constant mode

We need a finite-box bound on the means at $\beta_c+u$ for $0\le u\le t$. For $t\le h^{1-1/D}$ the infinite uniform mean $v=m_{\beta_c+u}(h)$ satisfies
$$
 v\le M(h+A t v)\le C_p(h+A t v)^{1/D},\qquad A=2\sum_i J_i .
$$
This is the fixed-level comparison in [Field counts §6.1](field-counts.md) before sending $h$ to zero. If $Atv\le h$, this gives $v\le C'_p h^{1/D}$. Otherwise $v^{D-1}\le C'_p t$, with the same conclusion. Thus the finite free means are bounded by $C'_p h^{1/D}$ by GKS. The row sums of connected correlations are at most $C'_p h^{1/D-1}$.

On one such finite free box put
$$
 E(u)=\max_{x,y}
   [G_{\beta_c+u,h}(x,y)-G_*(y-x)]_+ .
$$
The initial bound is $E(0)\le M(h)^2$. On the set $G_*(z-x)\ge s$ one has $C(x,z)^2\le G_*(z-x)^2+2E(u)C(x,z)$, since $0\le C(x,z)\le G_*(z-x)+E(u)$. On the complementary set use $C(x,z)^2\le(s+E(u))C(x,z)$. Hence
$$
 \sum_z C(x,z)^2 \le B(s)+(s+2E(u)) C'_p h^{1/D-1}.
$$
Apply (2) again and integrate before maximizing. This yields
$$
 E(u)\le C_p h^{2/D}+C_p u h^{-2(p-2)/D}
          +C_p h^{1/D-1}\int_0^u E(v)\,dv .
$$
Gronwall's inequality and $u h^{1/D-1}\le1$ imply $E(u)\le C''_p h^{2/D}$ uniformly in the box. Exhaust at positive field. To bound the raw pair at any requested field $h_0\ge0$, apply the estimate with $h=\max(h_0,t^{D/(D-1)})$ and use GKS. For zero-field plus moments use the right limit in $h$ at fixed temperature. The free moments are at most the plus moments by GKS with a wired exterior.

## 4. Perturbing the shape

Put $t=\|K-K_*\|_\infty/\min_i J_i$. Then $(\beta_c-t)J\le K\le(\beta_c+t)J$ entrywise. The free zero-field pair at the lower vector is a lower bound, and the positive-field pair at the upper vector from §3 is an upper bound, including for a zero-field plus pair. For $t=h_0=0$ use critical uniqueness. This proves (1) and its $p$ versions. The constants are pointwise in the reference shape. For $p=3$ the inputs can be taken uniform on compact positive sets by the infrared energy comparison and the graph-independent estimates in [Field counts](field-counts.md).

In particular two different shapes at their own critical points have nearby **absolute** pair values when their normalized coupling vectors are close. An error of this kind need not be small relative to a faraway pair. It leaves open the comparison of critical powers over a fixed, nonvanishing change in shape.

## 5. A comparison after independent retuning

Write $K_*(J)=\beta_c(J)J$. Normalize $J_3=1$ and restrict the two free ratios to a compact positive square. There is a constant $c>0$ such that for $0<s\le 1/2$, if $\|J-J'\|_\infty\le c s^2$, then
$$
 N_J(2s)\le N_{J'}(s),\qquad
 \tfrac14 B_J(2s)\le B_{J'}(s)\le4 B_J(s/2).
$$
Here every count and sum is at its **own** transition. Indeed monotonicity and homogeneity give uniform Lipschitz continuity of $K_*$ on the square by bounding $J'$ between $(1\pm C\|J-J'\|_\infty)J$ for nearby points. Equation (1) makes the supremum of the pair differences at most $s/2$. A pair of size at least $2s$ remains above $s$ and retains at least half its value. A pair above $s$ at the second shape is at least $s/2$ at the first and no more than twice the corresponding value there. This proves the bounds by summation.

Thus a sequence $J_n$ within $c4^{-n}$ of $J$ gives the same two logarithmic envelopes for $B_{J_n}(2^{-n})$ as $J$ itself, by shifting the index one step on either side. The shift in threshold cannot be iterated a number of times of order $4^n$ while retaining the original scale. This is the obstruction to deducing (5) of [Transfer](transfer.md) for a nonvanishing distance from this estimate.
