# Free rectangles and a thermal density bound

Use the zero-field model of [Domination](domination.md), at a fixed positive shape $J$. Write $b(s)$ for the inverse temperature at $\chi=s$, $d(s)=\beta_c-b(s)$ and $\xi_i(s)$ for the axial exponential lengths at this temperature. Set
$$
 V(s)=\prod_{i=1}^3\max(1,\xi_i(s)),\qquad
 U(\alpha)=\sum_i J_i\langle\sigma_0\sigma_{e_i}\rangle_{\alpha}^{\rm free}
 \quad(\alpha\ge0).
$$
For the last expression the infinite-volume **free** limit is used, even above the transition. Each term exists by GKS. The notation $U$ in this note refers to the bond energy with positive sign.

Two issues are distinct. [Domination (1)](domination.md) bounds the conditional reverse sum at every level. Here we study the density of the level law itself. The bounds below are unconditional. Their use to rule out all narrow peaks of that density requires extra control of the displayed error terms.

## 1. A box of volume comparable to the product of the lengths

At fixed $\beta=b(s)$ put $l_i=\lceil 24\max(1,\xi_i(s))\rceil$ and
$$
 Q=\prod_i[-l_i,l_i],\qquad R=\prod_i[-2l_i,2l_i],\qquad
 Y=|Q|^{-1/2}\sum_{z\in Q}\sigma_z .
$$
Intervals in the boxes denote integer sites. We have
$$
 \boxed{\qquad \frac34 s\le \langle Y^2\rangle^{\rm free}_{R,\beta}
                    \le s,\qquad |R|\le 101^3 V(s).\qquad}       \tag{1}
$$
The constant 24 can be increased to make the first factor arbitrarily close to one. No comparison of different axial lengths is needed.

First, in the full model the ratio $\langle Y^2\rangle/s$ equals
$\mathbb E\prod_i(1-|X_i|/(2l_i+1))_+$, with $X$ of law $G/s$ and positive parts taken separately. Write $r_i=\exp(-1/\xi_i(s))$. The shift bound on plane sums in [Planes §2](../fixed-ratios/planes.md) gives $\Pr(|X_i|\ge n)\le 2r_i^n$ for $n\ge1$, so $\mathbb E|X_i|\le 2\xi_i(s)$. Thus the ratio is at least $1-3/24$. The upper bound in (1) follows directly by GKS.

We restrict the domain in directions $1,2,3$ successively, always with free boundaries. Just before cutting in direction $i$, the domain is translation and reflection invariant in that direction. In its free state, for finite linear combinations of spins $F,H$ supported at heights $\le0$ and $\ge n$ respectively, we claim
$$
 |\langle FH\rangle|\le r_i^n\|F\|_2\|H\|_2,\qquad n\ge0.        \tag{2}
$$
Here and below the norms are in the current state. For reflection $\theta_a$ about height $a$ put $c_m=\langle F\theta_{m/2}F\rangle$. Site and bond reflection positivity hold by the finite symmetric free exhaustions of [Planes §2](../fixed-ratios/planes.md). They give $c_m\ge0$ and $c_m^2\le c_{m-1}c_{m+1}$ for $m\ge1$, by testing $F$ and its translate one step down at the plane $(m-1)/2$. By GKS every pair in this expression is bounded by the full row at that displacement, hence by $r_i^m$ by the axial bound of the same reference. Taking absolute values of the coefficients gives $\limsup c_m^{1/m}\le r_i$. Log convexity gives $c_m\le c_0 r_i^m$ (a zero forces all subsequent terms to vanish), and $c_0\le\|F\|_2^2$. Apply reflected Cauchy–Schwarz at $n/2$ to $F$ and $\theta_{n/2}H$. For the second diagonal term use the reflected and translated version of the same estimate. This proves (2).

Observe the two planes $P_\pm$ at heights $\pm2l_i$ in this domain. For any spin sums $F_\pm$ on them, put $u=r_i^{l_i}\le e^{-24}$. By (2),
$$
 |\langle Y(F_++F_-)\rangle|^2
 \le 2u^2\|Y\|_2^2(\|F_+\|_2^2+\|F_-\|_2^2),\qquad
 \|F_++F_-\|_2^2\ge(1-u^4)(\|F_+\|_2^2+\|F_-\|_2^2).
$$
The squared norm of the projection of $Y$ onto the closed linear span of the plane spins is therefore at most $2u^2\|Y\|_2^2/(1-u^4)$.

Delete the bonds from these planes to the exterior in direction $i$. By the prediction inequality of [Planes §3](../fixed-ratios/planes.md), the optimal squared residual using the plane spins can only increase under this deletion. It is at most the new second moment by taking the zero predictor. Hence the second moment loses at most the squared projection just bounded.

For this last application one may first cut finite free exhaustions. The projection norms before cutting converge to the infinite-domain projection norm. Indeed, on the two planes extend each finite covariance by the identity on the missing sites. The norms are bounded by $s$ by GKS and the row-sum bound, and there is a common strictly positive lower bound by conditioning on one parity class, as in [Planes §3](../fixed-ratios/planes.md). Each column converges in $\ell^2$ by domination by the full translated row once its base site is included. This gives strong convergence, also of the inverses by the resolvent identity and the lower bound. The plane covariances with $Y$ converge in $\ell^2$ by the same domination. Apply the projection formula to these vectors. After deleting the bonds the inner component exhausts the next domain with free boundary. This justifies the comparison for each cut. Three cuts cost at most the factor $(1-2e^{-48}/(1-e^{-96}))^3$ in the lower bound, proving (1).

## 2. A local change of temperature

Fix $s$ large, $\beta=b(s)$, and use the boxes of (1) now constructed at level $2s$. In the state at $\beta$ increase **only** the bonds internal to $R$ by the factor $e^\theta$, $\theta\ge0$. With $E_R=\beta\sum_{uv\subset R}J_{uv}\sigma_u\sigma_v$ summed over nearest-neighbour bonds once, put
$$
 \Phi(\theta)=\log\langle\exp((e^\theta-1)E_R)\rangle_\beta,
 \qquad H(\theta)=\frac{d}{d\theta}\langle Y^2\rangle_\theta ,
$$
where the expectation on the right uses this normalized tilt. Then
$$
 H(0)\le\beta\chi'(\beta),\qquad
 \theta\longmapsto\log H(\theta)+2\Phi(\theta)
 \quad\text{is convex}.                                         \tag{3}
$$
For the first bound retain the full thermal derivative using GKS, and for each first spin in $Q$ sum over all second spins in the lattice. The summable covariance majorant is the one in [Currents §4](../fixed-ratios/current.md).

For convexity take finite free exhaustions. The derivative sums the covariances of spin pairs from $Q$ with bonds in $R$, with nonnegative coefficients including the factor $\beta e^\theta J_{uv}$. Multiply by the square of the tilted partition function. By switching, each resulting term is a sum of nonnegative two-current weights on the disconnected sector, with the extra marked factor $\beta e^\theta J_{uv}$. Each weight depends on $\theta$ as a constant times $e^{m\theta}$ for some integer $m\ge1$. Dividing by the square of the initial partition function leaves $H e^{2\Phi}$ in finite volume. Hölder proves log convexity. Both functions pass to the limit by convergence of bounded local observables at each fixed tilt. The derivative is strictly positive by retaining a bond wholly inside $Q$ paired with itself and using finite energy in the tilted state.

For $0<\theta_1<\theta_2$, rearranging (3) gives
$$
 \log\frac{H(\theta_1)}{H(0)}
 \le\frac{\theta_1}{\theta_2-\theta_1}
          \log\frac{H(\theta_2)}{H(\theta_1)}
       +2\theta_1[\Phi'(\theta_2)-\Phi'(0)].                     \tag{4}
$$
Indeed the partition term divided by $2\theta_1$ is the difference of the secant slopes on $[\theta_1,\theta_2]$ and $[0,\theta_1]$. The function $\Phi$ is convex by GKS and the variance formula for its second derivative. For $\theta_2\le1$,
$$
 \Phi'(\theta_2)-\Phi'(0)
 \le C_J V(2s)[\theta_2+U(\beta e^{\theta_2})-U(\beta)] .        \tag{5}
$$
In fact $\Phi'(\theta)=e^\theta\langle E_R\rangle_\theta$. Compare each tilted pair to the model with all couplings scaled by the same factor by GKS in the same finite free exhaustion, then pass to the limit. Each direction has at most $|R|$ bonds and each increment is nonnegative. This proof of (5) applies also when the uniform comparison model is critical or ordered. No susceptibility bound at or above the transition is used.

## 3. Two estimates of the reciprocal rate

Write $\delta_j=\log(b(2^js)/\beta)$ for $j=1,2$ and $\rho=\delta_1/(\delta_2-\delta_1)$. Use $[v]_+=\max(v,0)$. For large $s$,
$$
 \mathcal C(s)=2\rho[\log(16\rho)]_+
     +C_J\delta_1 V(2s)
       [\delta_2+U(b(4s))-U(\beta)],
$$
$$
 \boxed{\qquad \frac1{\mathcal A(s)}
          \le 4\beta s\delta_1\exp(\mathcal C(s)).\qquad}        \tag{6}
$$
Here $\chi'(\beta)=2s^2\mathcal A(s)$ as in [Kernel §2](../signed-drift/kernel.md). At $\delta_1$ the second moment is at least $3s/2$ by (1) and GKS, whereas initially it is at most $s$. Thus there exists $0<\theta_1<\delta_1$ with $H(\theta_1)\ge s/(2\delta_1)$. At $\delta_2$ the second moment is at most $4s$ by comparison to the subcritical state at inverse temperature $b(4s)$. On $((\delta_1+\delta_2)/2,\delta_2)$ choose $\theta_2$ with $H(\theta_2)\le8s/(\delta_2-\delta_1)$. Apply (4)–(5) and (3). The coefficient of the log ratio is at most $2\rho$. These choices prove (6).

There is an alternative without $\rho$. For any real $p\ge2$ with $p\delta_1\le1$, (6) holds with $\mathcal C$ replaced by
$$
 \widetilde{\mathcal C}_p(s)
 =\frac{C_J\log s}{p-1}
  +C_J\delta_1 V(2s)[p\delta_1+U(\beta e^{p\delta_1})-U(\beta)]. \tag{7}
$$
Use the same $\theta_1$ and take $\theta_2=p\theta_1$. The local derivative is bounded by $C_J |R|^2$ since $|Y|^2\le |Q|$ and $|E_R|\le C_J |R|$. Also $V(2s)\le(2s)^3$ by [Planes (2)](../fixed-ratios/planes.md), using the trivial bound for lengths below one. Thus the positive part of the log ratio in (4) is at most $C_J\log s$, uniformly in $p$. Now apply (5) and monotonicity of $U$.

## 4. Consequences and limitations for the original law

For either error $\mathcal E$ in (6) or (7), $\beta\delta_1\le b(2s)-\beta\le d(s)$ gives
$$
 \frac1{\mathcal A(s)}\le4s d(s)e^{\mathcal E(s)},\qquad
 \frac{d\pi_{J,\log M}}{d\log s}
 =\frac{s}{2W_J(M)(M^2+s^2)\mathcal A(s)}
 \le 2e^{\mathcal E(s)} .                                      \tag{8}
$$
Indeed $W_J(M)\ge d(s)s^2/(M^2+s^2)$ by monotonicity. In particular $\mathcal E(s)=o(\log s)$ would exclude concentration on sets of logarithmic Lebesgue measure $\le M^{-\epsilon}$ in $1<s\le M^4$ for any fixed $\epsilon>0$. The density is uniformly bounded on compact initial levels by the same width estimate and continuity. The discarded upper tail has mass $O_J(M^{-1})$ by [Thermal (2)](../fixed-ratios/thermal.md) and $W_J(M)\ge c_J/M$.

For example a sufficient condition for that error estimate is
$$
 \delta_1 V(2s)[p\delta_1+U(\beta e^{p\delta_1})-U(\beta)]
       =o(\log s)\quad\text{for every fixed }p\ge2 .
$$
First take the upper limit of the log-density bound divided by $\log s$ for fixed $p$, then send $p$ to infinity. One can equivalently use the infimum of (7) over admissible $p$ in (8).

If in addition a susceptibility power exists, the same conditions would exclude concentration on sets of probability $\le M^{-\epsilon}$ under the reference law proportional to $ds/(M^2+s^2)$. Indeed, outside $M^{1-\eta}\le s\le M^{1+\eta}$ the thermal mass tends to zero for each fixed $0<\eta<1$ by [Spatial drift §3](../signed-drift/spatial-drift.md). Inside, the reference density in $\log s$ is at least $c M^{-\eta}$, so choose $\eta<\epsilon$. Without localization one cannot make this change of reference law by (8) alone.

No estimate here shows that the heat costs in (6) or (7) are sublogarithmic for every fixed shape. Even an upper bound by $s^{o(1)}$ on the cost need not suffice inside the exponential. The unconditional bound on $B$ from [Domination](domination.md) does not require any such hypothesis. Neither estimate compares the thermal widths of two different coupling ratios.
