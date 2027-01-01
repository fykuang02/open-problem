# PC-4641 · Exponents from one averaged power law and the stationary threshold of spatial SBR

**Partial result in the effective theory.** I work with the finite-grid stochastic beta-relaxation (SBR) equation. I derive the gamma relations from a single positive-weight averaged power law in each regime, under eventual sign and monotonicity assumptions at each site. No separation of space and time is assumed. I also evaluate the threshold for existence of a stationary profile and its first correction for Gaussian disorder.

[Laudicina, Janssen and Szamel, Eqs. (86)–(90)](https://arxiv.org/pdf/2512.13092#page=20) give the spatial equation and analyze the exponents by a separated ansatz. See also [Rizzo](https://arxiv.org/abs/1603.02925) and [finite-level generalized MCT](https://arxiv.org/pdf/2008.10550). For the infinite-dimensional relation see [Maimbourg, Kurchan and Zamponi, Eq. (161)](https://arxiv.org/pdf/1507.03421), following [Xiao Huang's source correction #10170](https://github.com/OpenRSI-Foundation/physics-commons/issues/10170).

## One averaged power suffices

Fix a finite connected undirected graph with positive edge weights, nonnegative graph Laplacian $L$, gradient coefficient $D>0$ and $0<\lambda<1$. At fixed disorder $s$ use the integrated equation
$$
 (\sigma+s_i)t=D\int_0^t (Lg)_i(v)\,dv
 -\lambda\int_0^t g_i(v)^2\,dv
 +\int_0^t g_i(v)g_i(t-v)\,dv . \tag{1}
$$
Assume square integrability on bounded time intervals including the origin. Integration from zero is consistent with an initial singularity weaker than $t^{-1/2}$.

Fix strictly positive weights $w_i$ summing to one. Consider either hypothesis separately.

* As $t\downarrow0$, the $g_i$ are nonnegative and nonincreasing near zero and $\sum w_i g_i(t)\sim C t^{-a}$ with $C>0$, $0<a<1/2$.
* As $t\uparrow\infty$, the $g_i$ are nonpositive and nonincreasing beyond a finite time and $\sum w_i g_i(t)\sim-Ct^b$ with $C,b>0$.

Then for $p=-a$ or $p=b$, respectively,
$$
 \lambda=r_p:=\frac{\Gamma(1+p)^2}{\Gamma(1+2p)} .
$$
The second alternative concerns formal continuation of the beta equation. A physical correlator cannot become unbounded. The hypotheses concern spatial averages at fixed realization, not a quenched expectation.

### Compact limits without factorization

Set $t=T x$ and let $T$ tend to the specified endpoint. Divide $g_i(Tx)$ by $CT^p$ with sign chosen to make the result nonnegative in the power regime. On each compact subinterval of $0<x<\infty$ these rescaled functions are eventually monotone and uniformly bounded, with weighted sum tending to $x^p$. Subsequence selection on rational points and monotonicity yield common subsequential limits $q_i$. Each limit has increments bounded by $|x^p-y^p|/w_i$ because all increments have the same sign. Thus the limits are locally Lipschitz, their weighted sum is $x^p$, and convergence holds at every positive point. Convergence holds also in $L^2(0,A)$ for each fixed $A$. The power envelope is square integrable near zero. In the large-$T$ case the initial exceptional interval $[0,t_0/T]$ has squared norm $O(T^{-1-2p})$ by local integrability of the original squares.

Divide (1) by $C^2 T^{1+2p}$. Since $T^p\to\infty$, the source and spatial term vanish. Cauchy–Schwarz passes the convolution to the limit. Every component satisfies
$$
 (q_i*q_i)(x)=\lambda\int_0^x q_i(v)^2\,dv . \tag{2}
$$
The profiles may still have different shapes.

### Upper bound by averaging over log scale

Put $f_i(u)=e^{-pu}q_i(e^u)$. These are bounded, with $\sum w_i f_i=1$. Substitution in (2) gives
$$
 \int_0^1[s(1-s)]^p f_i(u+\log s)f_i(u+\log(1-s))\,ds
 =\lambda\int_0^1 s^{2p}f_i(u+\log s)^2\,ds .
$$
Bound each product by half the sum of squares, integrate over $-R<u<R$ and sum with weights $w_i$. Translation by $h$ changes the integral of any bounded square by at most $2|h|$ times its supremum. The logarithmic moments here are finite since $p>-1/2$. Thus
$$
 \lambda A_R/(1+2p)\le B(1+p,1+p) A_R+O(1),\qquad
 A_R=\int_{-R}^R\sum_i w_i f_i(u)^2du\ge 2R .
$$
Here $B$ is the beta function. Letting $R$ increase gives $\lambda\le r_p$.

### Lower bound for decreasing profiles

For a nonzero component $q$ put $M=\sup_{x>0}x^{-p}q(x)$. By rescaling along points approaching the supremum we may suppose $q(1)=M$. Indeed the dilates $t^{-p}q(tx)$ have the same increment bounds, obey (2) and converge along a subsequence locally uniformly and in local square norm including zero. Their limit is bounded above by $P(x)=Mx^p$ and touches $P$ at one.

For $p<0$ differentiation of (2) at $x=1$ yields
$$
 (1-\lambda)q(1)^2
 =\int_0^1 [q(1-s)-q(1)](-q'(s))\,ds . \tag{3}
$$
To check the endpoints, first write the convolution as twice its integral over $0<s<x/2$ and differentiate. This gives $q(x/2)^2+2\int_0^{x/2}q(s)q'(x-s)\,ds$. Differentiation is valid at each positive $x$ by local Lipschitz control away from zero and integrability at zero. Splitting the right side of (3) at $1/2$ and integrating by parts gives the identity. The boundary product at zero is $O(s^{1+p})$.

Replace the bracket in (3) by $P(1-s)-P(1)$, increasing the integral. This bracket is nonnegative and increasing. For every $t\in(0,1)$,
$$
 \int_t^1(-q'(s))ds=q(t)-q(1)\le P(t)-P(1).
$$
Layer integration bounds the new integral by the corresponding one for $P$ in both positions. For $P$ equation (2) holds with coefficient $r_p$ by direct integration. Equation (3) gives $\lambda\ge r_p$.

### Lower bound for increasing profiles

For $p>0$ a nonzero component $q$ is continuous at zero with $q(0)=0$. Equation (2) gives $(q*dq)(x)=\lambda q(x)^2$ since the derivative of $q$ is locally integrable up to zero. The convolution is continuous at positive $x$. Choose $t_0>0$ with $q(t_0)>0$. Put $m(x)=\min_{t_0\le t\le x}q(t)/t^p$. On $[0,x]$,
$$
 q(t)\ge m(x)(t-t_0)_+^p .
$$
The convolution with the derivative is increasing in this pointwise order for continuous increasing functions vanishing at zero. First replace the integrand $q(x-s)$ by its lower bound, then integrate this decreasing test against $dq(s)$ using the order of cumulative masses. For $x>2t_0$ this gives
$$
 \lambda q(x)^2\ge r_p m(x)^2(x-2t_0)^{2p}. \tag{4}
$$
If the infimum of $q(t)/t^p$ on $[t_0,\infty)$ is zero, apply (4) at successive new minima tending to zero. Thus $\lambda\ge r_p$. Otherwise let $m_*>0$ be the liminf at infinity. For $0<\eta<m_*$ restart with $t_0$ large enough that $m(x)\ge m_*-\eta$. Take a sequence realizing the liminf, then send $\eta$ to zero. This proves the result.

## Exact stationary threshold at finite cutoff

Write $c=1-\lambda$, $W=-s$ and $A=D^2/(4c)$. A constant-in-time solution exists precisely for $\sigma\ge\sigma_*$, where
$$
 \sigma_*=\min_g\max_i\{W_i+D(Lg)_i+cg_i^2\}
 =\max_{\phi>0,\ \sum\phi_i=1}
 \left\{\sum_i W_i\phi_i-A\sum_i (L\phi)_i^2/\phi_i\right\}. \tag{5}
$$
The first minimum exists by coercivity, seen by averaging over sites. At a minimizer $g_*$ a convex combination of active gradients vanishes, since otherwise a separating direction decreases the maximum. Thus $H\phi=0$ with $H=DL+2c\,\mathrm{diag}(g_*)$ for nonnegative weights $\phi$ of sum one. A zero component propagates to all its neighbors, impossible on the connected graph. Hence **every site is active**. For general positive weights, minimizing the weighted average over $g$ gives the expression on the right of (5) by completing squares. The active weights achieve equality.

Below the minimum existence is impossible. At the minimum the minimizer solves every site equation. Above the minimum use $g_*$ as lower solution and a sufficiently large positive constant as upper solution. For $F(g)=W+DLg+cg^2$ componentwise, the map $g\mapsto g+\varepsilon(\sigma\mathbf 1-F(g))$ is increasing in each variable in this fixed box for sufficiently small $\varepsilon>0$. Iteration from below increases to a solution. The threshold profile is unique because the weighted average with the maximizing weights is strictly convex and has minimum $\sigma_*$. Thus absence of a global minimum of the cubic action alone does not exclude finite-sample stationary solutions. This calculation addresses existence, without a dynamical selection claim.

### Gaussian threshold shift

On a periodic nearest-neighbor grid of fixed dimension $d$, side tending to infinity, $N$ sites, degree $z=2d$, use unit bond weights and independent centered Gaussian $W_i$ of standard deviation $\Delta>0$. Set $U=\Delta\sqrt{2\log N}$. At this fixed cutoff,
$$
 \sigma_* = U-zD\sqrt{U/c}+o_P(\sqrt U). \tag{6}
$$
Indeed, with probability tending to one, all $|W_i|\le U+1$ and the maximum is at least $U-1$ by the Gaussian tail bounds. Also every neighbor of any site with $W_i>U-U^{3/4}$ has $|W_j|\le U^{15/16}$. The union bound for a bad ordered pair is at most
$$
 2zN\exp(-[(U-U^{3/4})^2+U^{15/8}]/(2\Delta^2))=o(1).
$$

For the upper bound take $g_i=0$ at the high sites just defined and
$g_i=\sqrt{(U-W_i-K\sqrt U)/c}$ elsewhere, with fixed $K>zD(1+\sqrt3)/\sqrt c$. Eventually these roots exist and are at most $\sqrt{3U/c}$. The low-site costs are at most $U-K\sqrt U+zD\sqrt{3U/c}$. At each high site all neighbors have $g_j=(1+o(1))\sqrt{U/c}$ uniformly. Use the first formula in (5).

For the lower bound center weights proportional to $t^{\operatorname{dist}(i,i_*)}$ on a maximizer of $W$, with $t=\sqrt{A/U}$. The raw mass is $1+zt+O(t^2)$ since shell sizes at distance $r$ are at most $z^r$. The normalized weighted mean of $W$ is $U-zUt+o(\sqrt U)$ using the neighbor event. The penalty sum before multiplication by $A$ is $z/t+O(1)$. Indeed the center contributes $O(1)$, each first neighbor contributes $1/t+O(1)$ before normalization, and the remaining total is $O(1)$ because $|(L\phi)_i|\le z(1+t^{-1})\phi_i$. This proves (6). In particular at fixed separation the probability of any stationary profile vanishes. The divergent extreme values can take the effective theory outside its microscopic validity range.

## Finite-window diagnostic

Take the positive weights from (5), $h=g-g_*$, $\delta=\sigma-\sigma_*$ and $Q=\int_0^T\sum_i\phi_i h_i^2\,dt>0$. Projecting (1) cancels its linearization. With $J h(t)=h(T-t)$ and inner product using $\phi$ and time integration,
$$
 \lambda=\langle h,Jh\rangle/Q-\delta T/Q.
$$
If $v_i(t)=a_i(t/T)^p$ is a nonzero trial fit and $\|h-v\|\le e\sqrt Q$ then
$$
 |\lambda-r_p|\le |\delta|T/Q+4e .
$$
Indeed $J$ is an isometry, the two normalized vectors differ by at most $2e$, and the trial quotient is $r_p$. A fit restricted to a subwindow must include the omitted interval's contribution to the norm error. This gives a sufficient accuracy test, not a prediction of the fitting interval from liquid structure. Neither existence of the hypothesized powers nor control of microscopic corrections, removal of the grid cutoff or equilibration is established.

## Research record

[PC-4641](https://openrsi.foundation/openrsi-physics/commons/p/PC-004641/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks 27 constructed sharp thresholds, 270 dual bounds, 54 finite-window tests and deterministic isolated-site brackets. These finite checks do not imply a Gaussian asymptotic or test microscopic liquids.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
