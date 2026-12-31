# The stationary population window at the crossover and independence across macroscopic times

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91386](https://openrsi.foundation/openrsi-physics/commons/p/PC-091386/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivations, comparisons, writing and checks. Partial result for independent review.

## Statement and inputs

Let $n^{1/3}\lambda_n\to r\in(0,\infty)$. Start with isolated vertices as in the question. At each fixed $t>1$ put
$$
 M=n/t,\quad N=M^{2/3},\quad s=t(1+u M^{-1/3}),\quad
 X_n(u)=(A_n(s)-n/s)/N,\quad a=r t^{2/3}.
$$
Then $X_n$ converges on every bounded $u$-interval in Skorokhod $J_1$ law to a stationary Markov process specified below. **Windows at finitely many distinct fixed times converge jointly to independent copies with their respective parameters.** Thus the variable in the question, with sign retained, has limit $t^{1/3}X(0)$. If the rate only obeys the two bounds in the question, use this description along each convergent rate subsequence.

This is an extension of the pending [#14627 proof](https://github.com/gitchw/physics-commons-contributions/blob/062e800db325888d03536008c7e123b3a49af8c6/pc91386/proof.md). We rely on its estimates (7), (9) and (13), including deterministic-time tightness locally uniformly above 1. They concern the model and rate bounds here, with different constant factors in the scaling. Its local bounds already answer the original two-sided question. We use its comparison with the critical population to identify a limiting path law. [Martin and Ráth, Proposition 6.10 and Remark 6.8](https://arxiv.org/pdf/1610.00891) treat a critical-start component limit and discuss related work. We make no claim of priority over announcements on stationary limits. The observable here is the surviving population from the empty graph.

## Reference process and path weight

For a standard Brownian bridge $B$ on $[0,1]$ let
$$
 D=\int_0^1 B(v)\,dv-\min B,\qquad
 \nu(dy)=\frac{a}{\sqrt{2\pi}}y^{-3/2}e^{-y^3/6}
             \mathbb E e^{y^{3/2}D}\,dy,\quad y>0 .
$$
From $x$, run $Z(v)=x+v-S(v)$ for elapsed time $0\le v\le h$, where $S$ sums a Poisson process of jumps with intensity $dv\,\nu(dy)$. Weight this law by
$$
 L_h=\exp\left\{-a\int_0^h Z(v)\,dv+
 \frac12\sum_{v\le h}\big(Z(v-)\,y_v^2-Z(v-)^2\,y_v\big)\right\},\qquad y_v=-\Delta Z(v)>0.
$$
The weighted law gives the transition paths of the limit. The stationary initial law is uniquely specified by invariance for the time-one kernel. We prove normalization, uniqueness and convergence below. In particular the displayed weight needs no unknown compensating constant.

## Limit of the reference intensity

At fast time $u$, put $d=s/n$, $p=1-e^{-d}$, $m_*=\lfloor1/d\rfloor$. By exploring only the struck component and leaving all surviving internal edge clocks unexamined, the population loss rates are
$$
 q(m,k)=\lambda_n t M^{-1/3} k\binom mk h_k(p)e^{-dk(m-k)},
$$
where $h_k$ is the connectivity probability on $k$ vertices. This is the jump law in the proposal. Write $q_*(k)=q(m_*,k)$, $y=k/N$. Uniformly for bounded $u$ and $y$ in compact subintervals of $(0,\infty)$,
$$
 N q_*(k) = \frac{d\nu}{dy}(y)+o(1).
$$

Here is the exploration justification. In breadth-first order with children ordered by label, let $Q_i$ be the queue length before processing vertex $i$ of a uniform rooted labelled tree on $k$ vertices with prescribed root. Set $H=\sum_i(Q_i-1)$. A connected graph with this discovery tree can have arbitrary extra edges from a processed vertex to others already in its queue. Every other extra edge would change a discovery. Thus
$$
 h_k(p)=k^{k-2}p^{k-1}(1-p)^{(k-1)(k-2)/2}\mathbb E e^{dH}.
$$
The offspring counts before imposing queue positivity are the box counts from $k-1$ uniform independent throws into $k$ ordered boxes. Indeed, for counts $c_i$ compatible with a tree the number of labellings is $(k-1)!/\prod c_i!$. The unique valid cyclic shift of counts is obtained after the first minimum of the partial sums of $c_i-1$ (total $-1$). Partial sums after this minimum stay above it until wraparound, and those strictly before it are at least one higher. Conversely positivity forces these conditions. Cyclic invariance gives the conditional law.

By the classical empirical distribution function central limit theorem, the centered cumulative box counts divided by $\sqrt k$ converge to $B$ on the grid, with linear interpolation. One can realize throws by rounding uniform points up to grid positions. The partial sums of $c_i-1$ differ from centered counts by at most one. Rotation subtracts the minimum from the average up to an error of at most one from wrapping. Hence $H/k^{3/2}\Rightarrow D$. The Dvoretzky–Kiefer–Wolfowitz inequality for independent uniforms gives uniformly sub-Gaussian tails for the scaled supremum of the centered counts and thus for this area (bounded by twice that supremum plus $O(1)$ in scaled units). We use these two standard empirical-process theorems as background. Consequently the exponential moments converge locally uniformly in their coefficient.

For $m=m_*$ the root-component mass without the area factor, divided by $e^{-k}k^{k-1}/k!$, has logarithm
$$
 (k-1)\log(mp)+k(1-md)+\sum_{i=1}^{k-1}\log(1-i/m)
                  +d(k^2+3k-2)/2.
$$
Since $md=1+O(M^{-1})$, the linear sum cancels the quadratic term up to $o(1)$, the next sum gives $-k^3/(6m^2)+o(1)$ and the remainder is $O(k^4/m^3)=o(1)$. Now $dk^{3/2}\to y^{3/2}$ in the sense of the same uniform approximation. Stirling's formula and $\lambda_n t M^{-1/3}m_*\sim a M^{1/3}$ give the claimed intensity.

Estimate (7) of #14627 at the reference population yields $\sum_{k\le\delta N}y q_*(k)\le C\sqrt\delta$ by integration. Estimate (9) bounds $\sum_k y q(m,k)$ uniformly whenever $(m-1/d)/N$ is bounded above, including arbitrarily negative values. These facts imply $\int y\,\nu(dy)<\infty$. The reference process with independent Poisson losses at $q_*$ converges on each bounded interval to $Z$ whenever its initial coordinate tends to $x$. Indeed, on $\delta\le y\le R$ the finite point processes converge by the intensity limit and have distinct limiting times, outside this range small jumps have expected total size $O(h\sqrt\delta)$ and jumps larger than $R$ have probability $O(h/R)$. The centering drift is $(t/s)^2\to1$ uniformly.

## Transfer of the law

For paths with total scaled loss at most $K$ and initial coordinates in a compact set all relevant populations stay positive and all their jumps are possible under the reference rates for large $n$. The exact density on these paths is the product of the ratios $q(m,k)/q_*(k)$ at jumps times the exponential of the integrated difference of outgoing rates, reference minus actual. The latter integrand is $\lambda_n t M^{-1/3}(m_*-m)=-a z+o(1)$ at pre-jump coordinate $z=(m-1/d)/N$. Uniformly there,
$$
 \log\frac{q(m,k)}{q_*(k)}
 =\int_{m_*}^m\left(\sum_{i=0}^{k-1}\frac1{w-i}-dk\right)dw
 =\frac12(zy^2-z^2 y)+o(1)y.
$$
Indeed expand each reciprocal about $1/d$ through its linear correction $-d^2(w-i-1/d)$. The integrated remainder is $O_K(kN^3/M^3)=O_K(y M^{-1/3})$ with constants also depending on the initial compact set and interval. The error after summation over jumps tends to zero.

The density is bounded above and below by positive constants on this restriction. With a continuous cutoff in total loss, convergence of weighted expectations for bounded continuous path tests follows by first keeping only jumps above $\delta$ in the sum in the exponent. Errors in mean vanish by the small-jump estimate. For the retained jumps, pre-jump values converge under $J_1$ convergence at matched jumps, and the integrated term converges as well. The total loss is the initial value plus deterministic displacement minus the endpoint. This proves convergence with the cutoff. Under the true rates the coordinate stays bounded above by the initial value plus bounded drift, so (9) bounds expected total loss by $C h$ independently of $n$. Increasing the cutoffs to one proves $\mathbb E L_h=1$ and removes the restriction. The proof holds for any converging sequence of initial coordinates and any bounded starting fast times. The weights multiply on concatenated intervals, yielding the asserted Markov kernels $P_h$. The same cutoff argument or a diagonal approximation by finite populations gives weak continuity in the initial coordinate.

## Stationarity and independence

For $|x|\le R$, $P_1(x,\cdot)$ dominates a fixed positive multiple of Lebesgue measure on $[-R-3,-R-2]$. Under the reference process require total jumps below a small cutoff to sum to at most $1/2$ (probability at least $1/2$ by choosing the cutoff small). Require exactly one jump above that cutoff. For each target in this interval its required size ranges in $[2,2R+5]$ where the intensity density has positive infimum. The likelihood is bounded below on these paths.

Any two probability-law sequences $(\mu_j)_{j\le0}$, $(\mu'_j)_{j\le0}$ evolving by $P_1$ and uniformly tight have equal terminal laws. Start a coupling at $-k$ and keep coupled copies together. If both are in $[-R,R]$ the common part gives coupling probability at least $\epsilon_R>0$. If both marginal tail probabilities are at most $\eta$, failure probabilities satisfy
$$
 f_{j+1}\le (1-\epsilon_R) f_j+2\epsilon_R\eta .
$$
Send $k$ to infinity and then $\eta$ to zero. The argument applies at every terminal index.

Estimate (13) of #14627 gives this uniform tightness in every subsequential diagonal limit of the marginals at fast times $0,-1,-2,\ldots$ about $t$. Its constants apply on a common compact physical interval about $t$ for each fixed index once $n$ is large enough. The transition convergence proves the limiting recursion by conditioning, using compactness and convergence for every sequence of starting coordinates. Hence the terminal law is unique. Shifting the entire sequence by one gives the same law, proving invariance. Any invariant probability for $P_1$ is unique by the coupling, so it is invariant also for every $P_h$ by commutation. The same proof works with any fixed fast-time offset. Transition path convergence now proves the single-window assertion.

Finally weight by any bounded nonnegative test of earlier macroscopic windows, normalized to expectation one with uniformly bounded normalized weight. For each fixed negative index those earlier windows end before the index for all large $n$. Population transitions from there are unchanged and tightness is preserved by bounded weighting. The same argument therefore gives the identical terminal path limit. Applying this to continuous tests bounded away from zero (add a constant) and inducting proves joint independence in the limit.

This identifies a population limit through a path formula, without a closed density formula, convergence rate, or theorem for the full component vector. The deterministic-time entry bound is an explicit dependency on pending work.

## Commons records consulted

- [Proposal #13623](https://github.com/OpenRSI-Foundation/physics-commons/issues/13623)
- [Prior submission #14627](https://github.com/OpenRSI-Foundation/physics-commons/issues/14627)
