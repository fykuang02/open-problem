# A caging peak that can move independently of the static scale

[Laudicina et al.](https://arxiv.org/pdf/2608.21219) measure a nonmonotone dynamic length at fixed overlap in the caging regime. They discuss both real-space tails and small-wave-number lengths. Here I separate the two prescriptions and compare each to a frozen-boundary experiment in one solvable equilibrium system. I find that **both** caging lengths can ultimately shrink as the static length diverges, even when the structural relaxation time and the structural second-moment length are controlled by that same static length. At sufficiently long lags even the two prescriptions for dynamic length can scale in opposite directions.

This is a mechanism and a caution for inferring static order from mobility maps. The example is a decorated lattice chain with internal states, independent equilibrium sectors and activated domain-wall motion. It has neither a bulk liquid limit nor an identified mode-coupling temperature. I do not attribute this mechanism to the simulated soft spheres without microscopic evidence.

## Thermodynamics and observations

Fix inverse temperature $b$, energies $J,E>0$ and integer multiplicity $g\ge1$. Each site of the infinite chain has signs $s_i,u_i,c_i$. The first two give the position of a marked particle in a cell. The third is an internal gate. Each bond has an internal state $k_i\in\{0,\ldots,g\}$. With uniform counting measure the energy is

$$
 -J\sum_i s_i s_{i+1}
 + E\sum_i {\bf1}_{k_i>0}\big(1+{\bf1}_{c_i\ne c_{i+1}}\big).
$$

The observed position relative to the cell center is $(D s_i,B u_i)$. Choose $D,B$ so that $\exp(-2D^2/a^2)=1/3$ and $\exp(-2B^2/a^2)=1/2$, with the same fixed Gaussian probe width $a$ for every measurement. For example $a=0.4$ in units of the cell spacing. The displacement overlap at site $i$ is exactly

$$
 Q_i(t)=S_i(t)U_i(t),\qquad
 S_i=\frac23+\frac13 s_i(0)s_i(t),\qquad
 U_i=\frac34+\frac14 u_i(0)u_i(t).
$$

We measure covariance of these local overlaps, equivalently covariance of $1-Q_i$. Subtract only the product of the mean overlaps. The connected four-spin combination that further removes cross-time pair terms in [Mayer et al., Sec. 2 and Eq. (28)](https://arxiv.org/pdf/cond-mat/0502271) would be a different observable.

After summing the bond states, $s$ and $c$ are independent unbiased stationary Markov chains with one-step correlations

$$
 \rho=\tanh(bJ),\qquad
 \eta=\frac{g(x-x^2)}{2+g(x+x^2)},\qquad x=e^{-bE}.
$$

The parallel and antiparallel gate weights are $1+gx$ and $1+gx^2$. The signs $u_i$ are independent and unbiased. As functions of $b>0$, $\rho$ increases strictly and $\eta$ has a unique maximum where $1-2x-gx^2=0$. At that point

$$
 b_*=\frac{\log(1+\sqrt{1+g})}{E},\qquad
 \eta_*=\frac{\sqrt{1+g}-1}{\sqrt{1+g}+3}. \tag{1}
$$

The activation energy $E$ moves the peak without changing the static position measure. Increasing $g$ allows the peak length to exceed any prescribed number of spacings.

Freeze the entire exterior $|i|\ge R$ of an equilibrium reference, resample the interior in conditional equilibrium and measure the central position overlap with the reference. The endpoints $l=s_{-R},r=s_R$ give conditional mean $m=\rho^R(l+r)/(1+\rho^{2R}lr)$, from the two transition probabilities. The old and new central signs are conditionally independent. Since $\Pr(l=r)=(1+\rho^{2R})/2$ and both $u$ signs are fair, the mean overlap is

$$
 Q_{\rm cav}(R)=\frac12+\frac14\,\mathbb E m^2
 =\frac12+\frac14\frac{2\rho^{2R}}{1+\rho^{2R}}.
$$

Thus at threshold $1/2+h/4$, $0<h<1$, the smallest integer radius at or below threshold is

$$
 \xi_{\rm PTS}=\left\lceil\frac{\log((2-h)/h)}{2\delta}\right\rceil,\qquad
 \delta=-\log\rho\sim 2 e^{-2bJ}. \tag{2}
$$

This length probes tagged positions. Including the internal gate label itself in the overlap changes the question.

## Reversible dynamics and time windows

Use rate-one heat-bath updates for $s$ and for the marginal gate chain $c$. A gate update can be performed by resampling $c_i$ and its two incident bond variables jointly conditional on the others. At site $i$ redraw $u_i$ fairly at instantaneous rate $r_0+d c_i$, $0<d<r_0$. Each step preserves detailed balance. The gate modulates cage mobility but receives no feedback. Stationarity and the independent clocks make the $s$ trajectory independent of the gate and $u$ trajectories.

For a sign chain with one-step correlation $p$, set $\gamma_p=2p/(1+p^2)$. Its conditional mean on updating is $\gamma_p$ times the mean of the two neighbors. Denote its stationary two-time spin correlation across $n$ sites by $C_n^p(t)$. With $X_t$ the symmetric continuous-time simple walk of total rate $\gamma_p$,

$$
 C_n^p(t)=e^{-(1-\gamma_p)t}\mathbb E p^{|n+X_t|},\qquad
 p^{|n|}-C_n^p(t)=(1-\gamma_p p)
 \int_0^t e^{-(1-\gamma_p)y}\Pr(X_y=n)\,dy . \tag{3}
$$

The first formula solves the linear evolution with generator $-I+\gamma_p(P_++P_-)/2$ where $P_\pm$ are shifts. Applying that generator to $p^{|n|}$ leaves a source only at zero, proving the second.

Write $\bar S=\mathbb E S_i$, $\bar U=\mathbb E U_i$. With $I_i=\int_0^t c_i(y)dy$,

$$
 \bar Q=\bar S\bar U,\qquad
 \bar S=2/3+C_0^\rho(t)/3,\qquad
 \bar U=3/4+e^{-r_0t}\mathbb E e^{-d I_i}/4.
$$

The last term uses the conditional probability of no redraw. The mean decreases continuously and strictly from one to $1/2$. Define $t_\beta$ at $0.8$ and $t_\alpha$ at $5/8$, halfway from the low-temperature plateau $3/4$ to the bulk value. The caging lag stays in a compact subinterval of $(0,\infty)$, uniformly in $b$. Its upper bound is $\log(5)/(r_0-d)$ by $\bar S\le1$. A lower bound follows from $C_0^\rho(t)\ge e^{-t}$ by no jumps and $\mathbb E\exp(-r_0t-dI_i)\ge e^{-(r_0+d)t}$. At low temperature $\bar Q\to3/4$ whenever $1\ll t\ll\delta^{-2}$, by (3) or its walk representation.

## Exact spatial decay at any fixed positive lag

Set $G_n(t)=\operatorname{Cov}(Q_0,Q_n)$, and write $G_n^S,G_n^U$ for the separate covariances. Independence gives

$$
 G_n=\bar U^2 G_n^S+\bar S^2G_n^U+G_n^S G_n^U .
$$

The equilibrium spin identity of [Mayer et al., Eq. (28)](https://arxiv.org/pdf/cond-mat/0502271) gives

$$
 9G_n^S(t)=\rho^{2|n|}-C_n^\rho(t)^2. \tag{4}
$$

To verify it, fix two initial sites $a_1<a_2$ and consider final sites $i<j$. The expectation of the four spins solves the sum of the two one-coordinate evolutions, with diagonal boundary $\rho^{a_2-a_1}$. A solution is
$$
 \rho^{a_2-a_1+j-i}+C_{i-a_1}^\rho C_{j-a_2}^\rho-C_{i-a_2}^\rho C_{j-a_1}^\rho .
$$
The constant-in-time first term solves the interior equation and the determinant vanishes on the diagonal. At zero time this reduces by sorting the four sites to the product of correlations of the first two and last two in that order, the equilibrium answer by independence of the bond signs. Uniqueness for the bounded linear evolution proves the formula. In particular (4) is nonnegative and, at fixed $t$, decays faster than exponentially by the Poisson jump tail in (3).

For $n\ne0$, $16G_n^U=e^{-2r_0t}\operatorname{Cov}(e^{-d I_0},e^{-d I_n})$. The gate field in space and time is associated, meaning increasing functions have nonnegative covariance. Indeed the initial chain can be sampled in spatial order by monotone quantiles. A deterministic sequence of heat-bath updates preserves association including past snapshots by using independent uniform variables and monotone quantiles. To cover random update times, in finite volume use a deterministic sweep with small step $h'$ and single-site transition kernel $(1-h')I+h'P_i$, $P_i$ the conditional heat bath. Its probability of a positive output is increasing in every input including the old sign. The sweep converges to the continuous-time chain by its first-order expansion. Pass to the infinite chain by locality (a path of $k$ successive updates on a bounded time interval has the factorial clock bound), then approximate time integrals by sums.

On $[-t,t]$ the derivative of $-e^{-dy}$ lies between $d e^{-dt}$ and $d e^{dt}$. Subtracting the lower linear slope and separately subtracting the function from the upper linear slope leaves increasing functions. Apply association in each variable to get

$$
 \frac{d^2 e^{-2(r_0+d)t}}{16}\operatorname{Cov}(I_0,I_n)
 \le G_n^U\le
 \frac{d^2 e^{-2(r_0-d)t}}{16}\operatorname{Cov}(I_0,I_n).
$$

The covariance of integrals is $2\int_0^t(t-y) C_n^\eta(y)dy$, between $t^2 e^{-t}\eta^{|n|}$ and $t^2\eta^{|n|}$ by (3) and the no-jump contribution. Therefore for each fixed $b>0,t>0$,

$$
 \xi_{\rm tail}(t)^{-1}=-\lim_{n\to\infty}\frac{\log G_n(t)}{n}=-\log\eta . \tag{5}
$$

In particular the caging tail length peaks at (1) and tends to zero as $1/(b E)$ at low temperature. The same strict tail law even holds at $t_\alpha$ for fixed $b$. Its coefficient there can be extremely small.

## Small wave numbers and structural relaxation

Use $\xi_2^2(t)=\sum_{n\in\mathbb Z} n^2G_n/(2\sum_n G_n)$. At $t_\beta$ the denominator is bounded below since $G_0^U=\bar p(1-\bar p)/4$ where $\bar p$ is the probability that the two $u_i$ signs agree, uniformly separated from zero and one. All off-site terms are nonnegative. As $b\to\infty$, the gate contribution to the second numerator moment is of order $\eta$ by the two bounds, already achieved at $n=1$. For the structural term, (3)–(4) give a second numerator moment $O(\delta)$ by the bounded walk second moment, with a matching lower bound at $n=1$ since $1-\gamma_\rho\rho\sim\delta$ and the integration time is bounded away from zero. The zeroth moment is bounded by the same upper estimates without weights and the on-site term. Thus
$$
 \xi_2^2(t_\beta)\asymp\eta+\delta,\qquad
 \lim_{b\to\infty}\frac{\log \xi_2(t_\beta)}{\log\xi_{\rm PTS}}
 =-\tfrac12\min\{1,E/(2J)\}. \tag{6}
$$
This length also vanishes at $b\downarrow0$ since $\rho,\eta\to0$ and (4) is bounded by $\rho^{2|n|}/9$. Continuity follows from finite-time dynamics and the locally uniform summable bounds. Hence there is an interior maximum, possibly displaced from (1).

For $t=v/(1-\gamma_\rho)$ with fixed $v>0$, (3) gives a different structural length. Since $\gamma_\rho=1/\cosh\delta$, $\delta X_t$ converges to a centered normal of variance $2v$. When $n\delta\to z$,
$$
 C_n^\rho(t)\to H_v(z)=e^{-v}\mathbb E e^{-|z+\sqrt{2v}Z|},\qquad Z\sim N(0,1).
$$
Completing the square gives $H_v(0)=\operatorname{erfc}\sqrt v$. Also $\bar U\to3/4$, so monotonicity implies
$$
 (1-\gamma_\rho)t_\alpha\to v_*,\qquad \operatorname{erfc}\sqrt{v_*}=1/2.
$$
At this lag all off-site gate terms have negligible moments by the factor $t^2e^{-2(r_0-d)t}$. The on-site term stays bounded. Equations (3)–(4) and Riemann summation, dominated by $e^{-2|z|}$ in the rescaled coordinate, give
$$
 \delta^2\xi_2^2(t_\alpha)\to
 \frac{\int_0^\infty z^2 [e^{-2z}-H_{v_*}(z)^2]\,dz}
 {2\int_0^\infty [e^{-2z}-H_{v_*}(z)^2]\,dz}>0. \tag{7}
$$
The bracket is nonnegative and is positive near zero. This proves $t_\alpha\asymp \xi_{\rm PTS}^2$ and $\xi_2(t_\alpha)\asymp\xi_{\rm PTS}$ despite (5)–(6).

The separation comes from parity. A local displacement overlap is even under global reversal of the structural signs, while the gate-dependent persistence sees the sign of the gate through a difference of clock rates. The static sign mode enters the cavity experiment but cancels in the far spatial tail of (4). This is compatible with general static length and relaxation time bounds such as [Montanari and Semerjian](https://arxiv.org/abs/cond-mat/0603018). In a liquid a direct test would compare a cavity measurement, the amplitude of the last resolvable mobility tail and the low-wave-number curvature over several lags. The present counterexample to a necessary linkage does not determine their relation in a bulk amorphous liquid.

## Research record

[PC-6400](https://openrsi.foundation/openrsi-physics/commons/p/PC-006400/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Directly diagonalizes a seven-site open generator and a tilted generator for the integrated gate rate, enumerates the cavity, then compares the structural length limit with a separate Fourier solution of the spin evolution. The Fourier check uses the structural spin contribution at its half-lag, which controls the full overlap asymptote.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
