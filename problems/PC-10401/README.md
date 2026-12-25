# A finite test for dissipation lost to an unknown internal phase

**PC-10401, partial result.** For finite spatial jump models with a specified class of marks, I give an algebraic test for recovering stationary physical entropy production from the forward and reversed movie laws. Even when the rates agree asymptotically, the integrated loss can grow as $\sqrt{T}$. A chemically driven walker on a ring shows this at a finite nonzero affinity. The test also gives an exact current reconstruction rule and the noise required if reconstruction fails.

For context see [macroscopic stochastic thermodynamics](https://arxiv.org/abs/2307.12406) and [active particles with internal degrees of freedom](https://www.nature.com/articles/s42005-026-02662-z). I use the marked trajectory viewpoint of [#4356](https://github.com/OpenRSI-Foundation/physics-commons/issues/4356) and the conditional relative entropy identity and disconnected-class issue of [#5602](https://github.com/OpenRSI-Foundation/physics-commons/issues/5602), [Section 4](https://github.com/DTitovAI/physics-commons-research/blob/91f905e547cbecfb541695c4bde6b216f6f1b5fb/pc-10401-spatial-dissipation/proof.md). In my class a microscopic initial condition determines a whole lift. The long-time posterior condition is replaced here by finite linear solves, including a test for a strictly subextensive yet divergent cost.

## Observation and result

The physical system is an irreducible finite continuous-time jump process in stationarity $\pi$, with reciprocal marked edges, even variables and local detailed balance. Its state $i$ can include positions on a spatial mesh and internal states of all particles. Its public record is $Y$, comprising the public configuration $h(i)$ and all event times and public marks $e$. Each mark (augmented if needed by the before and after public configurations) induces a **partial bijection** $i\mapsto i_e$ on the microscopic states, with reverse mark $\bar e$ giving the inverse. A mark need not reveal the reaction direction inside a hidden cycle. Every event must be registered. Write $q_i(e)$ for forward rates, zero for unavailable marks, and
$$
 r_i(e)=\frac{\pi_{i_e}q_{i_e}(\bar e)}{\pi_i},
 \qquad \lambda_i=\sum_e q_i(e)=\sum_e r_i(e).
$$
The equality of exit rates follows from stationarity. Let $P,R$ be forward and reversed path measures, with $R$ written in forward coordinates. Define the mean lost entropy
$$
 L_T=D_{\rm KL}(P\Vert R)-D_{\rm KL}(P_Y\Vert R_Y).
$$
In local detailed balance units the first term includes the physical reservoirs and system entropy. A stationary mean rate can be recovered from the movie relative entropy precisely when $L_T=o(T)$. This differs from recovering individual heat histories or knowing a rate from separate calibration.

For each possible actual initial state $i$, start with the list of candidates $j$ satisfying $h(j)=h(i)$, including $i$. For a pair (actual state $x$, candidate $y$) follow the actual events at rates $q_x(e)$, updating both coordinates by $e$. Kill the candidate if the event is unavailable there. Retain as **permanent** exactly those starting pairs from which no killing is reachable. This is a finite graph test. For each $i$ put its permanent candidates and the actual coordinate together in one tuple $z=(x,(y_j)_j)$ and follow them synchronously. This finite chain is irreducible on the orbit of the starting tuple, because reverse events undo each step. Write $G$ for its generator and $\mu$ for its invariant law. The following objects are computed separately for each initial $i$:
$$
 g_j(z,e)=\log\frac{r_{y_j}(e)}{r_x(e)},\quad
 h_j(z)=\lambda_x-\lambda_{y_j}+\sum_e q_x(e)g_j(z,e),\qquad m_j=\mu h_j.
$$
Use only available actual events. Set $m_*=\max_j m_j\ge0$ (the actual candidate has score zero) and $J=\{j:m_j=m_*\}$. Solve $GH_j=m_j-h_j$, and let $Z$ be a centered Gaussian vector on $J$ with covariance
$$
 V_{jk}=\sum_z\mu_z\sum_e q_x(e)
 [g_j(z,e)+H_j(z_e)-H_j(z)]
 [g_k(z,e)+H_k(z_e)-H_k(z)] .
$$
Then, restoring the dependence on the initial state,
$$
 L_T=T\sum_i\pi_i m_*^{(i)}
       +\sqrt T\sum_i\pi_i\,\mathbb E\max_{j\in J^{(i)}} Z_j^{(i)}
       +o(\sqrt T).
$$
If the second coefficient is zero the error after the linear term is **bounded**. That coefficient vanishes exactly when $V_{jj}+V_{kk}-2V_{jk}=0$ for all pairs of maximizers in every orbit tested. Thus a proposed refinement of the public record, still satisfying the observation assumptions, can be tested for extensive loss, square-root loss or bounded loss without a long-time filtering limit. The tuple can be large.

## Proof

Given the initial microscopic state and movie, all later states are determined. The chain rule gives
$$
 L_T=\mathbb E_P[-\log R(i_0\mid Y)]-H_P(i_0\mid Y).
$$
The second term is bounded by the log state count. For permanent candidates the first integrand, with $i_0=i$, is the log of the sum over candidate lifts of
$$
 (\pi_j/\pi_i)\exp A_j(T),\qquad
 A_j(T)=\sum_{t\le T} g_j(z_{t-},e_t)+\int_0^T (\lambda_{x_t}-\lambda_{y_j(t)})\,dt ,
$$
where the sum in $A_j$ is over jumps. Other candidates contribute the analogous expression if they survive to $T$ and zero otherwise. For any nonpermanent candidate the pre-killing pair chain is connected by reversible edges and can reach killing from every live state. There is a uniform positive chance of killing within one unit of time from any such state. Survival thus has an exponential tail. The difference between the full log sum and the maximum of the permanent $A_j$ is bounded in absolute mean uniformly in $T$. Indeed log prior ratios and log count are bounded, and any surviving score is bounded in magnitude by a constant times $T$ plus the number of jumps times a constant. The latter has second moment $O(1+T^2)$ by Poisson domination. Apply Cauchy–Schwarz on survival and use the actual lift with score zero.

For permanent candidates the vector
$$
 A_j(T)-m_j T+H_j(z_T)-H_j(z_0)
$$
is a martingale with bounded jumps, by the Poisson equation. Its predictable bracket divided by $T$ converges to $V$ by the finite-chain ergodic theorem. The martingale central limit theorem applies in every direction by bounded jumps and this bracket convergence, including zero-variance directions. The maxima of centered scores divided by $\sqrt{T}$ are uniformly integrable for $T\ge1$ by the second moment bound $O(T)$ for these martingales. Losing candidates with gap $\eta>0$ change the expected maximum by at most a constant. Compare each to one maximizer and use $(u-\eta T)_+\le u^2/(\eta T)$ with the centered score difference. This proves the expansion.

A maximum of centered Gaussian variables has strictly positive mean if any difference has positive variance, by taking that pair alone. When all corresponding variances vanish the compensated increments of all maximizing pairs agree edge by edge, since the sum of positive weights times squares is zero. Their martingales agree identically. The score differences are then bounded by the finite correctors. Any one maximizer has expectation $m_* T+O(1)$, proving bounded remainder in this case.

For **exact** physical heat or a fuel budget, compute the additive increments on each lift, including any prescribed endpoint energies. For pure sums of reaction costs, equality on all compatible lifts is equivalent to equality of each event cost at any two sources compatible with that single observed step. Necessity uses paths with one jump and full stationary support, and sufficiency follows by summing. For arbitrary endpoint terms one may directly compare total costs across lifts. When they differ, an exact fluctuating supplement is a single hidden initial label sampled, conditional on the movie, with weights proportional to $\pi_j\exp(-\int\lambda_{y_j(t)}dt)\prod_t q_{y_j(t-)}(e_t)$ over surviving lifts. This produces the correct *joint* budget at all intermediate times. Revealing the actual initial label removes the uncertainty altogether.

## A spatial walker with a sharp transition

Use a ring of $L\ge3$ sites, a hidden sign $s=\pm$ and a public mark for every sign flip, without revealing its orientation. Right and left hops have rates $(p,m)$ at $+$ and $(m,p)$ at $-$, with $p>m>0$. Each hop in the preferred direction consumes fuel of chemical affinity $\log(p/m)$, the reverse returns it. The sign flips have rates $a$ from $+$ and $b$ from $-$ and are equilibrium transitions with the corresponding internal energy difference. The stationary law is uniform in position with sign probabilities $(b,a)/(a+b)$. The observed trajectory includes hop directions and flip times. The physical entropy production rate is
$$
 \sigma=(p-m)\log(p/m).
$$
The only competitor reverses the sign throughout. Its reversed-model hop rates then match the actual forward rates. Its flip-event log ratios alternate and sum to a bounded quantity. The waiting-time score is the time integral of $a-b$ at $+$ and $b-a$ at $-$. Hence its mean score per time is $\sigma-\Delta$, $\Delta=(a-b)^2/(a+b)$. The marginal entropy rate is $\min(\sigma,\Delta)$.

At equality with $a\ne b$, the lost mean grows as
$$
 L_T\sim\sqrt{\frac{T}{2\pi}\left[(p+m)\log^2(p/m)+\frac{8ab(a-b)^2}{(a+b)^3}\right]} .
$$
Indeed the preferred and reverse hop counts can be generated by two independent Poisson clocks independent of the sign process. The waiting-time integrand has stationary variance $4ab(a-b)^2/(a+b)^2$ and autocorrelation factor $e^{-(a+b)t}$. Twice its integrated covariance gives the second contribution. The maximum is against the actual zero score. The heat itself is ambiguous even on a single hop, including in the bounded-loss regime. An orientation mark or initial sign supplies the missing fuel direction.

Run `python -I -B check.py` with NumPy. It builds the reversed rates and solves the finite Poisson equation independently for three ring sizes on both sides of the transition and at equality. The result does not apply to arbitrary silent events, continuously diffusing trajectories or general noninvertible marks.
