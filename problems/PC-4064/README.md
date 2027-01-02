# One-dimensional jellium nearer a hard wall and canonical states without uniform local energy bounds

Fix $0<\beta<\infty$. Write $g(r)=r^{-s}$ for $0<s<1$ and $g(r)=-\log r$ for $s=0$. Put the observation point at zero. Throughout, $a_N\gg b_N$ means $a_N/b_N\to\infty$. The following are partial results on [PC-4064](https://openrsi.foundation/openrsi-physics/commons/p/PC-004064/).

1. In a hard interval of length $N$ with uniform neutralizing background of density one, **every local subsequential limit is translation invariant if $D_N/\sqrt N\to\infty$**, where $D_N$ is the distance to the closer wall. For $0<s<1$ on a hard interval we improve the condition to **$D_N / N^{(1-s)/(2-s)}\to\infty$**, including $D_N=\sqrt N$. For $s=1/2$ the sufficient exponent is $1/3$. For positive $s$ the original $D_N\gg\sqrt N$ condition also works on any bounded measurable container of length $N$ containing $(-D_N,D_N)$.
2. For the one-dimensional canonical Riesz specification with $0<s<1$, it suffices that, almost surely, the centered counts obey $n(r)=\#[-r,r]=O_\omega(r^{1+\delta})$ for some fixed $0\le\delta<s/2$. In particular a bound $\mathbb E n(r)\le C r$ for $r\ge1$ suffices by Markov's inequality and Borel–Cantelli on dyadic radii. For the logarithmic specification, either $n(r)=O_\omega(r)$ or $\mathbb E n(r)^2=O(r^2)$ for $r\ge1$ suffices, assuming the canonical move energies exist. These centered hypotheses refer to a single origin. They impose no uniform estimate in the center of a unit cell.

[Yaoyao Qian (H-Freax), #4236](https://github.com/OpenRSI-Foundation/physics-commons/issues/4236) already proves stationarity for macroscopic hard-wall depth and under specific uniform local moment and energy assumptions. I use the paired localized translations in that line of work. For the hard wall I combine an interval decomposition of the global neutral energy with a one-sided single-particle trial. In a DLR box I condition on the count before estimating the singular energy. For the logarithm a slowly varying displacement uses only centered counts.

## The change of variables

For a compactly supported Lipschitz function $u$ in the interior with $\|u'\|_\infty\le 1/2$, write $T_\pm(x)=x\pm u(x)$. Use the same maps on all particles. Let $H$ be the energy, $J_\pm$ the product Jacobians, and set

$$
C=\beta(H(T_+)+H(T_-)-2H)-\log(J_+J_-).
$$

In conditional laws $H$ includes the interaction with the frozen exterior. The cost from the Jacobians is at most $2\sum_i |u'(x_i)|^2$. The paired change of a pair potential is nonnegative and at most

$$
C_s |x-y|^{-s}\left|\frac{u(x)-u(y)}{x-y}\right|^2,
$$

using $|x-y|^0=1$ at $s=0$. This follows from the second derivative on the interval of relative stretches $[1/2,3/2]$. Collisions and breakpoints have zero probability under the local densities.

For a nonnegative bounded local test $f$, changing variables twice and applying the arithmetic–geometric mean inequality gives

$$
\mathbb E[f(T_+^{-1}X)+f(T_-^{-1}X)]\ge 2\mathbb E[f(X)e^{-C/2}].
$$

Thus $C_+\to0$ in probability suffices. If the plateau equals a fixed $h$ on growing neighborhoods, both inverse images act as opposite translations on the test. Pass to the limit on bounded continuous local tests. For every such nonnegative test the expectation along integer multiples of $h$ is a bounded convex sequence on $\mathbb Z$, hence constant. This works for every fixed $h$ and yields stationarity. We need neither limiting exponential moments nor an extremality hypothesis.

## Global budget in a hard container

Let $b$ be Lebesgue measure restricted to the container and $\sigma=\sum_i\delta_{x_i}-b$. The Hamiltonian is the half quadratic energy of $\sigma$ with particle self-pairs omitted. Put $K_t(r)=(1-r/t)_+$ and

$$
Q_t=\iint K_t(|x-y|)\,d\sigma(x)d\sigma(y)
=t^{-1}\int_{\mathbb R}\sigma([a,a+t])^2\,da .
$$

The weights are $w_s(t)=s(s+1)t^{-1-s}$ for $s>0$ and $w_0(t)=1/t$. Direct integration gives $g(r)=\int_0^\infty K_t(r) w_s(t)\,dt$ for $s>0$. For $s=0$ subtract $K_t(1)$ inside this integral. Define $k(r)=\int_0^1 K_t(r)w_s(t)\,dt$. It is integrable on the line. Splitting at one gives exactly

$$
H=\tfrac12\int_1^\infty Q_t w_s(t)\,dt+
\sum_{i<j} k(|x_i-x_j|)-\sum_i(k*b)(x_i)+\tfrac12\int(k*b)\,db-c_s N ,
$$

where $c_s=(1+s)/2$ for $s>0$ and $c_0=1/2$. For the log the self subtraction integrates $(1-K_t(1))/t=t^{-2}$ above one. All terms are well defined for a bounded container and distinct particles. The mixed term has magnitude at most $N\|k\|_1$.

Under the canonical law,

$$
\mathbb E\left[\int_1^\infty Q_t w_s(t)\,dt+\sum_{i<j}k(|x_i-x_j|)\right]\le C_{s,\beta}N . \tag{1}
$$

Indeed, partition $b$ into mass-one cells, consecutive unit intervals in the log case. Independently sample one point per cell and permute uniformly. The relative entropy with respect to $N$ independent uniform samples is $\log(N^N/N!)\le N$. Cross-cell expected neutral energies vanish by independence. Each expected within-cell energy is minus half its background pair integral, nonpositive for powers, uniformly bounded for unit intervals with the logarithm. The Gibbs free energy is at most that of this trial and the Gibbs relative entropy is nonnegative. This proves (1).

For $r\ge1$, $4r\le t\le8r$, a set of starting points of length at least $t/2$ gives intervals containing $[-r,r]$. Hence $Q_t\ge(n(r)-8r)_+^2/2$, so

$$
\mathbb E n(r)^2\le C(r^2+N r^s). \tag{2}
$$

Also for $R\ge1$ and $s>0$,

$$
\mathbb E\sum_{x_i,x_j\in[-2R,2R],\,i<j}g(|x_i-x_j|)
\le C(N+R^{2-s}). \tag{3}
$$

Below scale one use (1). For $1\le t\le 4R$ integrate the squared particle count in the moving interval restricted to the box, divided by $t$. On intersecting intervals bound the restricted count by $|\sigma([a,a+t])|+t$. The resulting bound is $2Q_t+2(4R+t)t$. Integrate against the weight and use (1). Above $4R$ use (2) times the weight integral. This proves (3) without a uniform microscopic correlation estimate.

## Finite positive powers

First take $R=D_N/4$, $u=h$ on $[-R/2,R/2]$, tapering linearly to zero at $\pm R$. For a measurable container and $R\gg\sqrt N$, interior pairs in $[-2R,2R]$ cost $O_h(N/R^2+R^{-s})$ in expectation by (3). For one endpoint beyond $2R$, use $C_h |y|^{-2-s}$ and sum over dyadic shells. By (2) and Cauchy–Schwarz the expected cross counts at scales $R$ and $2^j R$ are $O(2^j(R^2+NR^s))$, giving $O_h(R^{-s}+N/R^2)$. On the support enlarged by $|h|$, the background potential has second derivative bounded by $C_s D_N^{-1-s}$: integrate explicitly on $[-D_N,D_N]$ and bound the remaining second derivative by the integral of $C_s|y|^{-s-2}$ outside. The total expected Jacobian and background cost is at most
$C_{s,h}(R+\sqrt N R^{s/2})(R^{-2}+R^{-1-s})$ by (2). All these costs tend to zero.

### First interval estimate, including square-root depth

Now let the container be an interval. Set $L=N^{1/(2-s)}$, $B=L^{1-s}$. Uniformly for particles at $|x_i|\le L$ we claim the one-particle bound

$$
P_i(x_i):=\sum_{j\ne i,\ |x_j|\le4L}|x_i-x_j|^{-s}=O_{\mathbb P}(B). \tag{4}
$$

Here the bound controls the maximum, with the empty maximum zero. Condition on all other *labeled* particles. Add a constant to the one-body energy $U_i(x)$ so the exterior contribution from $|x_j|>4L$ and the background are both referenced to $x=0$. For $|x|\le L$,
$$
|U_i(x)-P_i(x)|\le A_i
=C_s\left(B+L\sum_{j\ne i,\ |x_j|>4L}|x_j|^{-1-s}\right).
$$
For the background this follows by integrating the two absolute kernels up to $4L$ and using the derivative bound beyond. No boundary clearance of order $L$ is required. Choose a trial interval of length $L$ adjacent to zero on the longer side of the container, possible since $L=o(N)$. The average of $P_i$ there is at most $M_i=C_s L^{-s}n_{-i}(4L)$ where the count omits particle $i$. Jensen gives a conditional partition integral at least $L\exp[-\beta(M_i+A_i)]$. Thus
$$
\Pr\big(|x_i|\le L,\ P_i(x_i)>M_i+2A_i+t\mid X_{-i}\big)
\le 2 e^{-\beta t}.
$$
Use $t=3\log N/\beta$ and a union bound. The maxima of $M_i,A_i$ are bounded by the same expressions counting all particles. These have expectations $O_s(B)$ by (2): for $r\ge L$ we have $\sqrt N r^{s/2}\le r$, and the exterior sum is dyadically summable since $s>0$. Since $\log N=o(B)$, Markov's inequality proves (4).

Take $R=\min(D_N/4,L/2)$ and the same taper. Each particle in $[-R,R]$ sees every other such particle at cost at least $(2R)^{-s}$. Consequently $n(R)=O_{\mathbb P}(1+R^s B)$. All pairs with a moved endpoint and both endpoints in $[-4L,4L]$ together cost $O_{\mathbb P}(n(R) B/R^2)$ by (4) and the Lipschitz bound, in the sense that the cost divided by $\max(1,n(R))$ is $O_{\mathbb P}(B/R^2)$. For more distant endpoints, $\sum_{|y|>4L}|y|^{-2-s}=O_{\mathbb P}(B/L^2)$ by the same shell estimate. The Jacobian and background cost at most $C_{s,h} n(R)(R^{-2}+R^{-1-s})$. Hence it suffices that

$$
R^{2-s}\gg B^2,\qquad \text{equivalently}\qquad
D_N\gg N^{2(1-s)/(2-s)^2}.
$$

This implies $R\gg B$, as needed for the background term. The depth exponent is strictly less than $1/2$ by $s^2/[2(2-s)^2]$, for every fixed positive $s<1$. No uniformity in either endpoint of the power range is asserted.

### A one-sided cancellation improves the depth exponent further

In fact the interval hypothesis can be reduced to **$D_N/B\to\infty$**, with $B=N^{(1-s)/(2-s)}$. The gain comes from spreading the one-particle trial over many distances into the long side. Set $\alpha=(1-s)/2$, so $B=L^{2\alpha}$. The identity
$$
\int_0^\infty (|1-t|^{-s}-1)t^{-1-\alpha}\,dt=0
\tag{5}
$$
is absolutely convergent. On $(0,1)$ differentiate $t^{-\alpha}[(1-t)^{1-s}-1]$. Its derivative is $-\alpha$ times the integrand minus $\alpha t^{-\alpha}(1-t)^{-s}$. Thus this part is $1/\alpha-\mathrm{Beta}(1-\alpha,1-s)$. Inverting the variable above 1 gives $\mathrm{Beta}(s+\alpha,1-s)-1/\alpha$, proving cancellation.

Set $R=\min(D_N/4,L/16)$, $a=4R$. For each candidate position $|x|\le R$, move toward the longer side from zero (fixed sign for the whole argument) by $u\in[a,L]$ with density proportional to $u^{-1-\alpha}$. All trial positions lie in the container for large $N$. The normalizing multiplier is between $\alpha a^\alpha$ and $C_s a^\alpha$, so the trial density is at most $C_s/R$. For one other particle at distance $r>0$ from $x$ the trial mean change in the kernel is at most

$$
-c_s' r^{-s}\min(1,R/r)+ C_s (R/L)^\alpha r^{-s},
\qquad c_s'>0 . \tag{6}
$$

Here are the sign and size details.

* On the opposite side the change is always nonpositive and $1-(1+a/r)^{-s}\ge c_s'\min(1,R/r)$. In the forward direction for $r\le a/2$ the distance never decreases and with probability bounded below the move is at least $2a$, enlarging the distance at least threefold.
* For $r>a/2$ forward, change variables to $t=u/r$ in (5). The omitted interval up to $a/r<2$ has nonnegative integrand and contributes at least $c_s'\min(a/r,1)^{1-\alpha}$, using $0<t<\min(a/r,1/2)$ and $(1-t)^{-s}-1\ge st$. The omitted interval above $L/r$ costs at worst $(L/r)^{-\alpha}/\alpha$ in the unfavorable sign. Multiplication by the normalization and $r^{-s-\alpha}$ gives (6), decreasing the positive lower-bound constant if necessary.

Apply (6) only to the other particles in $[-4L,4L]$. Let $W_i(x)$ be their sum of $r^{-s}\min(1,R/r)$. For the farther particles the mean absolute change is bounded by
$C_s R^\alpha L^{1-\alpha}\sum_{|x_j|>4L,\,j\ne i}|x_j|^{-1-s}$
by the derivative bound and the mean displacement. The background change is at most $C_s\mathbb E_{\rm trial} u^{1-s}\le C_s R^\alpha L^\alpha$. Indeed the absolute kernel difference integrates over the full line to a constant times $u^{1-s}$ by scaling, with integrability at zero and infinity. Thus the trial mean change of the conditional energy is at most
$$
-c_s' W_i(x)+C_s(R/L)^\alpha(P_i(x)+A_i),
$$
with the same $A_i$ as above, up to constant factors.

Although this trial is centered at a candidate $x$, the partition integral is common to all candidates. Its lower bound is $(R/C_s)\exp[-\beta\mathbb E_{\rm trial}U_i]$ by the density bound and Jensen. The conditional density at $x$ is therefore at most $C_s/R$ times the exponential of $\beta$ times the preceding upper bound on the mean change. Integrating over the subset of $[-R,R]$ where that upper bound is below $-3\log N/\beta$ gives probability at most $2C_s N^{-3}$. A union bound, (4) and the bound on $A_i$ now yield

$$
\max_{i\,:\,|x_i|\le R}W_i(x_i)
=O_{\mathbb P}\big((R/L)^\alpha B+\log N\big)
=O_{\mathbb P}(H_R),\qquad H_R=(RL)^\alpha.
$$

Since the weight is at least $1/2$ within distance $2R$, $n(R)=O_{\mathbb P}(1+R^s H_R)$. For pairs with a moved endpoint inside $R$ and other endpoint within $4L$ of the **origin**, the paired cost per moved particle is bounded by $C_h W_i(x_i)/R^2$. Indeed the squared relative stretch is at most $C_h R^{-2}\min(1,R^2/r^2)$. More distant particles cost $O_{\mathbb P}(B/L^2)$ per moved particle as before, which is at most order $H_R/R^2$. The resulting total pair cost is
$$
O_{\mathbb P}(R^{s-2} H_R^2)=O_{\mathbb P}(B/R).
$$
The Jacobian and background together cost $O_{\mathbb P}(H_R/R)$ since $s<1$. This also vanishes when $R/B\to\infty$, as $H_R^2/R^2=B/R^{1+s}$. This proves the stronger claim. The preceding single-scale proof is included to isolate the gain from (5).

## Positive powers in infinite volume

Use the canonical conditional density of [Dereudre–Vasseur](https://arxiv.org/abs/2104.09408), with respect to uniform positions given the exterior and the number $m$ in $I=[-2R,2R]$. It has interior pair energy plus the exterior move potential

$$
V(x)=\sum_{y\notin I}\big(g(|x-y|)-g(|y|)\big)
$$

per particle, up to constants. The power growth hypothesis ensures absolute convergence at infinity. This is the homogeneous full-line specification. A symmetric full-line Lebesgue compensation for potential differences vanishes by integration, and no extra confining field is inserted.

Restrict the conditioning data to $n(2^jR)\le M(2^jR)^{1+\delta}$ for every $j\ge1$. This event is measurable given the exterior and $m$, and the limsup of its failure probability goes to zero as $M\to\infty$. Points $2R<|y|\le4R$ give a lower bound $-C_s M R^{1+\delta-s}$ for their contribution to $V$, and an upper bound of the same order on its **uniform mean** over $I$, since $s<1$. More distant points give an absolute bound $C_s R\sum_{|y|>4R}|y|^{-1-s}\le C_{s,\delta}M R^{1+\delta-s}$. The mean pair cost under the uniform product trial is $O_s(m^2 R^{-s})$. By the same entropy comparison as before, now using the product trial itself, the conditional expected interior pair sum is at most

$$
C_{s,\delta}(m^2 R^{-s}+m M R^{1+\delta-s})\le C_{s,\delta} M^2 R^{2+2\delta-s}.
$$

Use the previous linear taper. The interior contribution divided by $R^2$ vanishes. The exterior cost is bounded deterministically on these data by $C_h m\sum_{|y|>2R}|y|^{-2-s}=O_{h,M}(R^{2\delta-s})$, and the Jacobian by $O_{h,M}(R^{-1+\delta})$. Thus the positive cost tends to zero in probability. No unconditional expectation of a singular cell energy was used.

## The logarithmic endpoint

In the infinite-volume case assume the [logarithmic canonical density](https://arxiv.org/abs/1809.03989) with existing exterior potential differences defined by the symmetric cutoff, using the same cutoff for the two signs. The paired exterior differences then agree with their absolutely convergent sums under either stated count bound (in the second case use the first moment and Tonelli on the tails). Constants and any common linear potential cancel. In finite volume keep the actual background.

Use scales $a_j=2^j L$ for $0\le j\le k$ with $L,k\to\infty$. In finite volume take $L=\sqrt N$ and $k=\lfloor\log_2(D_N/(4L))\rfloor$. In infinite volume take, for instance, $L=k$ and condition on an interval strictly containing the support of the displacement. Use

$$
u(x)=h\left[1-\frac{\log_2(\max(L,|x|)/L)}{k}\right]_+.
$$

For the second-moment versions, $\|n(r)\|_2\le C r$ at $r\ge L$, by assumption or (2). For the pathwise version use $n(r)\le C_\omega r$ directly on each configuration. Group the core $|x|\le L$ as shell 0, then shell $j\ge1$ up to radius $2^j L$, continuing the grouping past shell $k$.

* For shells of indices $i\le j\le i+1$ the difference quotient is bounded by $C|h|/(k a_i)$ by the radial Lipschitz bound and $||x|-|y||\le |x-y|$. Each pair of shells costs $O_h(1/k^2)$ in expectation or with a path-dependent constant.
* For $j\ge i+2$ the distance is at least $a_j/4$ and the displacement difference is at most $|h|(1+j-i)/k$. Each pair of shells costs at most $C_h k^{-2}(1+j-i)^2 2^{i-j}$ in the same sense, by Cauchy–Schwarz or the pathwise bound. Only $i\le k$ matters.

Thus the total pair cost is $O_h(1/k)$. Summing the squared derivatives gives $O_h(1/(Lk^2))$. The finite interval background has second derivative $O(1/D_N)$ on the enlarged support by explicit integration. On shell $j\le k$ the squared displacement is bounded by $h^2(k-j+1)^2/k^2$. Summing against the expected counts gives background cost $O_h(a_k/(k^2 D_N))$. The paired argument now applies in all cases.

**Limits.** The finite proof spends the global $O(N)$ budget and does not cover all diverging depths. The logarithm and the general measurable-container bound still require more than square-root depth. It makes no further claim for smooth traps, for the plane, or for specifications outside the stated growth or move assumptions. Translation invariance does not imply uniqueness.

## Research record

[PC-4064](https://openrsi.foundation/openrsi-physics/commons/p/PC-004064/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The script tests kernel splitting, the self-energy constant, paired stretches the summable shell bound, the power exponents and the cancellation integrals on finite examples. The infinite-volume argument is analytic.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
