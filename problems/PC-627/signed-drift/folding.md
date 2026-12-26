# Separating the two roots of a current experiment

Use nearest-neighbour couplings $K_i=\beta J_i$ with $J_i>0$ on $\mathbb Z^3$, one term per undirected bond. Write $G(x)=\langle\sigma_0\sigma_x\rangle$ and $\chi=\sum_xG(x)$ at zero field, $0<\beta<\beta_c(J)$. In the [two-current experiment](../fixed-ratios/matching.md) replace the adjacent roots by $0,x$. Each root $a$ independently chooses a sink $y$ with law $G(y-a)/\chi$ and a current with sources $a,y$. Let $A(x)$ be the probability of disconnection of the roots in the sum. Set $A(0)=0$.

For every coordinate axis $i$ we obtain
$$
 \boxed{\quad q_i(k)=\frac{A(k e_i)}{1-G(k e_i)}
       \text{ is nondecreasing for }k\ge1,\qquad
       0<q_i(k)\uparrow1 .\quad}                                    \tag{1}
$$
The unnormalized $A(x)$ is nondecreasing in every $|x_i|$, holding the other coordinates fixed. The normalization in (1) is asserted on axes. These statements compare separations within each fixed shape. Section 4 gives a necessary spatial signature of differing thermal exponents at two shapes.

## 1. A conditional reflection inequality

Use an even periodic cube with uniform field $h\ge0$. Denote the raw pair by $G_h$, with $G_h(r,y)=G_h(r e_i+y)$ for $y_i=0$. For $m\ge0$ and $n=m+1$, with the side large enough for these fixed sites, the quantity
$$
 \frac{G_h(m,y)-G_h(n,y)}{1-G_h((m+n)e_i)}                         \tag{2}
$$
is nonnegative and nonincreasing in $h$. The numerator alone is also nonincreasing. The sign of the numerator is the usual reflection comparison, see [Aizenman, Appendix E](https://arxiv.org/pdf/2509.02850#page=45). For the ratio we use a duplicated-spin argument in the tradition of [Lebowitz](https://www.researchwithrutgers.org/en/publications/ghs-and-other-inequalities/), conditioning a specified reflected pair to disagree.

Reflect in the bond plane at height $(m+n)/2$ by $\theta$. Take the half containing $a=0$ and $b=m e_i+y$. The other boundary of this half is also a bond plane. For each site $z$ in the chosen half put
$$
 s_z=(\sigma_z+\sigma_{\theta z})/2,\qquad
 t_z=(\sigma_z-\sigma_{\theta z})/2,\qquad S=\{z:s_z\ne0\}.
$$
Given $S$, the $s$ spins on $S$ and $t$ spins on $S^c$ are independent ferromagnets with doubled internal couplings, fields $2h$ and zero respectively. Indeed paired internal edges give $2K_{zw}(s_zs_w+t_zt_w)$, and each crossing edge gives $K_i(2\mathbf1_{z\in S}-1)$. The law of $S$ therefore has weights
$$
 w_h(S)=Z_{2h}(S) Z_0(S^c)
          \prod_{z\text{ incident to a crossing edge}}
             \exp[K_i(2\mathbf1_{z\in S}-1)]
$$
with the partition functions on the indicated induced graphs.

These weights are log-supermodular. To check this for each partition function, extend to the whole half by adding independent zero-field spins at omitted sites. The extra powers of two cancel in the lattice condition. In the full vector of edge and field parameters, all first partials of $\log Z$ and all mixed second partials are nonnegative by GKS. Thus $\log Z$ is increasing and supermodular. The parameter vector of an intersection is the coordinatewise minimum and that of a union dominates the maximum. Complementation preserves the lattice condition, and the remaining site weights have equality. Furthermore, for $h_2\ge h_1\ge0$ the ratio $w_{h_2}(S)/w_{h_1}(S)$ is increasing in $S$. Integrate the derivative $2\sum_{z\in S}\langle s_z\rangle_{S,2h}$ of $\log Z_{2h}(S)$, which is increasing by GKS. FKG applied to this likelihood ratio shows that $S$ increases stochastically with the field. The same proof holds under the restriction $a\notin S$, since this fixes a single membership bit.

By reflection symmetry the numerator of (2) is $2\langle t_a t_b\rangle$ and the denominator is $2\Pr(a\notin S)$. Hence (2) is the conditional expectation given $a\notin S$ of
$$
 \mathbf1_{\{a,b\notin S\}}\langle t_a t_b\rangle_{S^c,0},
$$
taken as zero when a spin is missing. This nonnegative function decreases with $S$ by GKS. Both the conditional and the unconditional comparison follow. This also covers $a=b$.

## 2. Zero-field response and the normalization

In the cube write $T=\sum_z\sigma_z$, $r(x)=\operatorname{Cov}(\sigma_0\sigma_x,T^2)$ at zero field. It is the second derivative of $G_h(x)$ there. Exactly as in [Currents §4](../fixed-ratios/current.md), with arbitrary root displacement,
$$
 r(x)=2\chi^2 A(x).                                                 \tag{3}
$$
Here the quantities are first taken on the torus. Indeed the two cross pairings of the summed covariance give the two orders of the sinks on the disconnection event. No coupling between the roots is needed. For each fixed $x$ these expressions converge to their infinite-volume versions. The covariance for sinks $y,z$ is bounded by
$G(y)G(z-x)+G(z)G(y-x)$ in each volume, and the [uniform subcritical torus tails](../layer-comparison/order.md) allow summation after local convergence. The free-box switching argument of [Currents §4](../fixed-ratios/current.md) identifies this infinite sum with the experiment above. In particular $A(x)>0$ for $x\ne0$ by the variance term with sinks $0,x$ and finite energy.

By spin flip the derivative of (2) at zero vanishes, and its second derivative is nonpositive. Substitution of (3), followed by the limit at fixed sites, gives
$$
 A(n e_i+y)-A(m e_i+y)
 \ \ge\ [G(m e_i+y)-G(n e_i+y)]\, q_i(m+n)\ \ge\ 0 .              \tag{4}
$$
For the maximum principle below we need $q_i(k)\le1$. One proof uses the same conditioning argument with two **independent copies** of any finite ferromagnet. Treat corresponding sites as reflected pairs, now without crossing edges. The conditional ratio is
$$
 \frac{\langle\sigma_a\sigma_b\rangle_h-
              \langle\sigma_a\rangle_h\langle\sigma_b\rangle_h}
      {1-\langle\sigma_a\rangle_h^2}.
$$
It decreases with $h$ by the same proof. At zero field on the transitive torus the second derivative is $r(b-a)-2\chi^2(1-G(b-a))\le0$. Passing to the limit gives $A(x)\le1-G(x)$.

Write $d_k=1-G(k e_i)$. With $y=0$, $m=k\ge1$, (4) says
$$
 q_i(k+1)\ \ge\
 \frac{d_k}{d_{k+1}}q_i(k)
 +\left(1-\frac{d_k}{d_{k+1}}\right)q_i(2k+1).                    \tag{5}
$$
The first weight is strictly positive and both weights are nonnegative. By the estimate below $q_i(k)\to1$. If some term on the tail starting at $k$ were smaller than $q_i(k)$, the tail minimum would be attained. At its first occurrence after $k$, (5) would force the preceding term to have the same minimum, a contradiction. This proves (1).

## 3. A bound on the remaining spatial scales

Put $X\sim G/\chi$. For every $k\ge1$,
$$
 1-q_i(k)\le1-A(k e_i)
 \le \Pr(X_i\ge k/2)+\Pr(X_i>k/2)
 \le \exp[-k/(2\xi_i)],                                          \tag{6}
$$
where $\xi_i$ is the axial exponential length. To see the middle inequality put $x=k e_i$. On the connection event the weight of sinks $y,z$, before dividing by $\chi^2$, is bounded both by $G(y)G(z-x)$ and by $G(y-x)G(z)$. For the second bound switch the roots along a path in the sum and drop the connection event. These bounds pass from finite boxes as in (3). For $y_i\ge k/2$ sum the first bound. For $y_i<k/2$ sum the second and use reflection, retaining the strict inequality.

Put $r=\exp(-1/\xi_i)$ and $p_l=\Pr(X_i=l)$. By [Planes §§2–3](../fixed-ratios/planes.md), $p_{l+m}\le r^m p_l$ for $l,m\ge0$, so $p_0\ge(1-r)/(1+r)$ by symmetry and summation. For $k=2m$ shift the two tails by $m$ to get the upper bound $r^m[\Pr(X_i\ge0)+\Pr(X_i>0)]=r^m$. For $k=2m+1$ the bound is $r^m(1-p_0)\le r^m\,2r/(1+r)\le r^{m+1/2}$. In particular for every $k$ we have $q_i(k)\ge c\min(1,k/\xi_i)$ with an absolute $c>0$.

Define
$$
 c_i(j)=\log\frac{q_i(2^{j+1})}{q_i(2^j)},\qquad j\ge0.
$$
Then
$$
 0\le c_i(j)\le\log4,\qquad
 \sum_{j\ge N}c_i(j)=-\log q_i(2^N).                              \tag{7}
$$
For the upper bound, $r(x-y)$ on a transitive torus is a squared Euclidean distance by [Strict comparison §1](../critical-comparison/strict.md). The triangle inequality and translation invariance give $A(2x)\le4A(x)$ after taking limits. Also $d_{2k}\ge d_k$. The identity telescopes by (1), and (6) bounds the tail by $-\log(1-e^{-2})$ as soon as $2^N\ge4\xi_i$.

## 4. What different thermal powers would require

At susceptibility $s=e^v$ write $\mathcal A_J(v)=\sum_i J_i A(e_i)$ as in [Currents (7)](../fixed-ratios/current.md). All quantities are evaluated at that shape's own level temperature $b_J(e^v)$. For $U\ge v\ge1$ use either of the following choices.

* Choose any axis $i$ and set $\lambda=93/98$.
* Choose an axis $i$ attaining the least $\xi_i$ at that level and set $\lambda=49/54$.

With $N=\lceil\lambda U/\log 2\rceil$ we have uniformly in this range
$$
 \sum_{j=0}^{N-1}c_{J,i}(j;v)=-\log\mathcal A_J(v)+O_J(1).        \tag{8}
$$
In fact [Plane growth (G1)](../layer-comparison/growth.md) gives $\xi_i\le C_J s^{93/98}$ for every axis and $s\ge c_J \xi_i\xi_l^{5/49}$ near the transition for distinct axes $i,l$. The latter implies $\min_i\xi_i\le C_J s^{49/54}$. Enlarge the constants on the remaining bounded interval by monotonicity. Thus a bounded number of additional doublings suffices to reach $4\xi_i$, and (7) controls the omitted tail. The incident-bond estimate [Strict comparison (5)](../critical-comparison/strict.md) compares all three $A(e_i)$ up to fixed factors. Indeed the couplings are bounded below by $b_J(e)\min_i J_i>0$ and the row sum bounded above by $2\beta_c(J)\sum_i J_i$. Apply that estimate before taking the limit in (3). The same row bound keeps $1-G(e_i)$ uniformly positive by conditioning at the origin. This proves (8).

For two shapes choose the same rule, with axes allowed to differ. Use fixed axes under the first rule and break ties under the second by the least index. These are measurable choices by continuity of the subcritical lengths. Write
$$
 C_J(v)=\sum_{j<N} c_{J,i_J}(j;v),\qquad
 D_j(v)=c_{B,i_B}(j;v)-c_{A,i_A}(j;v).
$$
Fix $0<\delta<1$ and take $U$ large enough for $I_U=[(1-\delta)U,U]\subset[1,\infty)$. Define
$$
 F_J(U)=\int_{I_U}\frac{dv}{\mathcal A_J(v)},\qquad
 dP_{J,U}(v)=\frac{dv}{F_J(U)\mathcal A_J(v)}\quad(v\in I_U).
$$
By [Currents (7)](../fixed-ratios/current.md) the underlying measure is $2\chi\,d\beta$ over the corresponding susceptibility levels. If $\gamma_J$ exists then
$$
 \log F_J(U)=(1-1/\gamma_J)U+o(U).
$$
Indeed $H_J(U)=1+\int_0^U dv/\mathcal A_J(v)$ has this logarithmic rate by [Currents §5](../fixed-ratios/current.md). Subtract $H_J((1-\delta)U)$ when the rate is positive. At zero rate use $F_J(U)\ge\delta U/\sum_i J_i$. Conversely if $\log F_J(U)/U\to a$, then $a\ge0$ and $\log H_J(U)/U\to a$. The lower bound follows from $H_J\ge F_J$. For the upper bound sum $F_J((1-\delta)^l U)$ down to a fixed cutoff, bounding each term by $e^{(a+\epsilon)U}$ for any fixed $\epsilon>0$ above a sufficiently large cutoff. There are $O_\delta(\log U)$ terms and a bounded remainder. Thus by the same reference and the [finite upper power](../fixed-ratios/thermal.md), this band limit also implies existence of $\gamma_J$.

**Separation in probability.** Suppose both powers exist with $\Delta=1/\gamma_A-1/\gamma_B>0$. For every $\epsilon>0$,
$$
 P_{B,U}\left\{\sum_{j<N} D_j(v)\le(\Delta-\epsilon)U\right\}
 \ \le\ \exp[-\epsilon U+o(U)].                                    \tag{9}
$$
On this event (8) gives $\mathcal A_A/\mathcal A_B\le \exp[(\Delta-\epsilon)U+O_{A,B}(1)]$. Integrate against $dv/\mathcal A_A(v)$ and divide by $F_B(U)$, using $\log(F_B/F_A)=\Delta U+o(U)$. Consequently for $0<\epsilon<\Delta$ and $0<\eta<(\Delta-\epsilon)\log 2/\lambda$, except on the event in (9),
$$
 \frac{\#\{0\le j<N:D_j(v)\ge\eta\}}{N}
 \ \ge\ \frac{(\Delta-\epsilon)U/N-\eta}{\log4-\eta}.
$$
Indeed each selected summand is at most $\log4$ and all others at most $\eta$. The lower bound tends to a positive number. The positive fraction concerns spatial scales at levels sampled under $P_{B,U}$, with no assertion about every level in the band.

**A signed criterion on any fixed band.** For $0\le t\le1$ let $P_{t,U}$ have density proportional to $\exp[(1-t)C_A(v)+t C_B(v)]$ on $I_U$. Then without any exponent assumption
$$
 \sum_{j<N}\int_0^1\mathbb E_{P_{t,U}} D_j\,dt
     =\log\frac{F_B(U)}{F_A(U)}+O_{A,B}(1).                        \tag{10}
$$
Differentiate the log normalizing integral in $t$ and integrate. At each fixed $U$ the exponent is bounded by $N\log4$, and (8) compares each endpoint integral to its $F_J$ up to fixed factors. If $\gamma_A$ exists, (10) is $o(U)$ exactly when $\gamma_B$ exists and equals $\gamma_A$. A pointwise bound $\sum_{j<N}D_j(v)=o(v)$ with $U=v\to\infty$ would even transfer both lower and upper powers by (8) and [Matching §2](../fixed-ratios/matching.md). The reflection comparison gives the signs of the separate increments. It leaves cancellation of their differences at unequal fixed ratios open.
