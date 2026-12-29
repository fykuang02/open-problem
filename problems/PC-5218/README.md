# Moving the sink through the fluctuation scales of the complete-graph stochastic sandpile

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-5218](https://openrsi.foundation/openrsi-physics/commons/p/PC-005218/) · Extension of a reported solution · AI-assisted research with OpenAI Codex

Consider the driven stochastic sandpile on $n$ bulk vertices with self-loops and one sink. At each toppling dispatch two particles independently, with weight 1 at each bulk vertex and weight $\lambda_n>0$ at the sink. Drive uniformly in the bulk between stabilizations. Write $\Xi_n$ for the stationary count at drive epochs. The question has $\lambda_n=1$.

[Qingyun Qian, #6957](https://github.com/OpenRSI-Foundation/physics-commons/issues/6957) proves a Gumbel law for fixed positive sink weight and gives the exact Ehrenfest representation used here. [Campailla and Forien](https://arxiv.org/abs/2507.01572) studied the density and exact sampling. The related [complete-graph activated random walk paper](https://arxiv.org/abs/2604.04747) concerns a different microscopic rule. The extensions below treat sink weights varying with $n$ in the **two-output** model. In particular, a moving sink can change the form of the limiting law.

## 1. Statements

Write $\pi_k=2^{-n}\binom nk$ and
$$
 H(x)=x\log(2x)+(1-x)\log(2(1-x)),\qquad
 R_k=(2k-n)\pi_k\quad(k>n/2).
$$

**A. Subexponential extreme regime.** Suppose
$$
 D_n=\log\left(\frac{\sqrt{n/(2\pi)}}{\lambda_n}\right)\to+\infty,\qquad D_n=o(n).
$$
Define $x_n\in(1/2,1)$ by $nH(x_n)=D_n$ and set $b_n=nx_n$, $a_n=1/H'(x_n)$. Then
$$
 \Pr\{\Xi_n\le b_n+a_n z\}\longrightarrow \exp(-e^{-z}).
$$
Using the full entropy function avoids extrapolation of a quadratic approximation far into the binomial tail.

**B. Central regime.** If $\lambda_n/\sqrt n\to c\in(0,\infty)$ then
$$
 \frac{\Xi_n-n/2}{\sqrt n}\ \Rightarrow\
 \sup_{t\ge0}\{Y(t)-ct\},\qquad dY=-2Y\,dt+dB_t,
$$
with stationary $Y$ of variance $1/4$. If $\lambda_n/\sqrt n\to\infty$ the limit on this scale is $N(0,1/4)$.

**C. Lattice regime.** Take integers $k_n/n\to x\in(1/2,1)$ with $R_{k_n}/\lambda_n\to v\in(0,\infty)$. Put $q=(1-x)/x$. For each integer $j$,
$$
 \Pr\{\Xi_n<k_n+j\}\ \longrightarrow\
 \prod_{\ell=0}^{\infty}(1+v q^{j+\ell})^{-1}. \tag{1}
$$
This includes every subsequential phase obtained as follows. If $-\log\lambda_n/n\to\gamma\in(0,\log 2)$ choose the first $k$ on the descending tail with $R_k\le\lambda_n$. Then $k/n\to H^{-1}(\gamma)$ on the upper branch, and every limiting ratio $R_k/\lambda_n$ lies in $[q,1]$. Indeed Stirling gives the location, and the adjacent ratios tend to $q$. The product records the separate random waiting time at each successive sink level.

**D. Near capacity.** For $k_n/n\to1$, $k_n\le n$, $R_{k_n}/\lambda_n\to v\in(0,\infty)$, only $k_n-1$ and $k_n$ carry asymptotic mass, with probabilities $1/(1+v)$ and $v/(1+v)$. In particular $\lambda_n\sim c n2^{-n}$ gives limiting probability $1/(1+c)$ of full occupancy, and $\lambda_n=o(n2^{-n})$ gives full occupancy with probability tending to one. These are level-specific assertions. No convergence of the lattice phase for arbitrary sink sequences is assumed.

## 2. Exact input and excursion estimates

By the level-crossing identity of [#6957, pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/2a373c0a52830fb8eb007a74bb260701a914bb0c/problems/PC-005218-result/proof.md),
$$
 \Xi_n\ \stackrel d=\ \sup_{t\ge0}\{X(t)-N_\lambda(t)\},\qquad \lambda=\lambda_n,
$$
where $X$ is a stationary Ehrenfest chain with birth and death rates $n-i,i$ at state $i$, independent of a rate-$\lambda$ Poisson process. This finite identity applies separately at each positive $\lambda$. Briefly, keep one waiting bit per site and an undelivered queue, toppling each pair immediately into the queue. A bulk delivery toggles a bit. For bits plus queue $U$ counted after any needed reinsertion, $U'=\max(U-S,X'+1)$ where $S$ is a sink indicator. Allowing drive to hit the sink adds state-independent holding. The stationary bits are uniform and successive reverse choices are independent because each choice permutes the bits. Iterating backwards gives the displayed maximum for $U-1$. Stationary downcrossings of level $k+1$ by a sink equal upcrossings by reinsertion at bit count $k$, counting the two substeps in order. Since the sink probability is constant, this gives exactly the law of $U-1$ at a typical drive, and Poissonization yields the independent clocks above.

Let $h=\lfloor n/2\rfloor$. Start an excursion cycle on entering $h$ and include the holding time before leaving. For its duration $V$, maximum $M$ and mean time $\mu$, the entrance flux and the birth-death scale function give
$$
 \mu=1/(n\pi_h),\quad
 r_k=\Pr(M\ge k)/\mu
   =\left[\sum_{i=h}^{k-1}\frac{1}{(n-i)\pi_i}\right]^{-1}.
 \tag{2}
$$
This is also from #6957. We need uniform estimates for much shorter observation times and levels outside the Gaussian moderate-deviation range.

**Cycle variance.** The expected first hitting time of $h$ from stationarity is bounded independently of $n$. Indeed for $i>h$ the mean time down one level is
$$
 \frac{\sum_{j\ge i}\pi_j}{i\pi_i}\le \frac{C}{\sqrt n+i-h}.
$$
Use geometric successive ratios away from the center and the local central binomial estimate within $\sqrt n$. The analogous upward estimate holds below $h$ by reflection. Summing and averaging even the bound $C/\sqrt n$ per level gives $O(1)$. The stationary residual time to the next cycle entrance has mean $EV^2/(2\mu)$ by integration within each cycle. From $h$ itself use a full cycle of mean $\mu$ by memorylessness. Thus $EV^2=O(\mu)$.

**Tail flux.** Uniformly whenever $u=k-n/2\gg\sqrt n$,
$$
 r_k\sim R_k. \tag{3}
$$
To see this, write $w_i=1/[(n-i)\pi_i]$. Then $w_{k-1}=1/(k\pi_k)$ and $w_{i-1}/w_i=(n-i)/i$. For $u=o(n)$ the terms at depth $j\le K n/(4u)$ relative to the last term equal $\exp[-4uj/n+o(1)]$ uniformly for fixed $K$, by summing logarithms. Through depth $u/2$ the ratios are bounded by $\exp(-cuj/n)$, and the remainder has sum $O(u e^{-c'u^2/n})$ relative to the last term. Letting $K\to\infty$ gives relative sum $\sim n/(4u)$. For $k/n\to x>1/2$, including $x=1$, the corresponding relative sum tends to $1/(1-(1-x)/x)$ by geometric domination up to depth $u/2$ and an exponentially small remainder. These subsequences cover (3).

**Starts away from the regeneration state.** Write $E_k$ for the probability from stationarity of reaching or exceeding $k$ before first hitting $h$. For $u\gg\sqrt n$,
$$
 E_k\le C r_k[1+\log(1+u/\sqrt n)]. \tag{4}
$$
The mass initially at or above $k$ is $O(n\pi_k/u)=O(r_k)$ by (3). For $h<i<k$ the hitting probability is $r_k\sum_{l=h}^{i-1}w_l$. Averaging and interchanging summations costs at most $r_k\sum_{l=h}^{k-1}(\sum_{j\ge l+1}\pi_j)/[(l+1)\pi_{l+1}]$, bounded as in the cycle variance estimate. A stationary interval of length $T$ therefore has hit probability at most $E_k+Tr_k$, by counting all successful cycles with entrances in that interval, even counting those ending after it. The same bound with $ET$ holds for an independent random length.

## 3. Many sink arrivals per relevant observation time

In regime A abbreviate $a=a_n$, $b=b_n$ and $W=a/\lambda$. Taylor expansion at $1/2$ gives $b-n/2\sim\sqrt{nD_n/2}$, $a\sim\sqrt n/(2\sqrt{2D_n})\to\infty$, and $W\asymp e^{D_n}/\sqrt{D_n}\to\infty$. By Stirling, (3) and a first-order expansion of $nH$ at $x_n$, uniformly for bounded real $y$,
$$
 W r_{\lceil b+ay\rceil}\to e^{-y}.
$$
Indeed $a^2/n=O(1/D_n)$, and the prefactor $a(2b-n)/\sqrt{2\pi n x_n(1-x_n)}$ is asymptotic to $\sqrt{n/(2\pi)}$.

Observe the first $J=\lfloor K W/\mu\rfloor$ cycles after the first hit of $h$, with $K>0$ fixed. By (4) the initial segment crosses the target with probability $o(1)$. Its duration is $O_P(1)$. The maximal error of the first $J+1$ cycle start times from $j\mu$ is $O_P(\sqrt W+1)$ by the independent-sum maximal inequality and the cycle variance estimate. The Poisson count differs from its compensator by $O_P(\sqrt a)$ up to $(K+1)W$ by the martingale maximal inequality. Thus throughout cycle $j$, numbered from zero, the penalty differs from $\lambda j\mu$ by $o_P(a)$ simultaneously for $j<J$. This includes the duration of the current cycle by using the next start time.

Sandwich the absence of crossings of $\lfloor b+az\rfloor+1$ in these cycles using deterministic thresholds shifted by $\pm\epsilon a$ and rounded to integers. The independent cycle maxima give products of $1-\mu r_k$. Their largest omitted probability tends to zero and the sum of omitted probabilities tends to $e^{-(z\pm\epsilon)}(1-e^{-K})$ by a Riemann sum in $j\mu/W$. The sandwich subtracts the clock-error probability, without conditioning excursion maxima on duration.

For completeness, control times beyond the cycles. With high probability these cycles reach $KW/2$. On intervals $[jW,(j+1)W]$, integer $j\ge\lfloor K/2\rfloor\ge1$, the penalty is at least $ja/2$ simultaneously except with probability $\sum_j e^{-c ja}=o(1)$. For $k_j=\lfloor b+az\rfloor+1+\lfloor ja/2\rfloor\le n$, binomial successive ratios and (3) give
$$
 W r_{k_j}\le C_z(1+j)e^{-c j}.
$$
Indeed the logarithmic ratio from the first level on is at most $-1/(2a)$ for large $n$, while the linear prefactor grows by at most $C_z(1+j)$. Apply (4) and the interval estimate. The extra factor $1+C[1+\log(1+\sqrt{D_n}+j)]/W$ is bounded by $C'(1+j)$ for large $n$. The resulting tail is summable and tends to zero as $K\to\infty$. Letting $\epsilon\downarrow0$ proves A.

## 4. Central clocks

Write $Y_n=(X-n/2)/\sqrt n$. Its drift is $-2Y_n$, its martingale bracket is $t$ and jumps have magnitude $1/\sqrt n$. Stationary initialization gives $Y_n(0)\Rightarrow N(0,1/4)$. The martingale functional central limit theorem with vanishing jumps and deterministic limiting bracket, followed by the linear integral equation, gives the stationary Ornstein–Uhlenbeck process on each compact time interval. The initial value is independent of the limiting Brownian increments by the martingale limit with the initial sigma field (equivalently use independent Poisson time changes). For finite positive $c$, $N_\lambda(t)/\sqrt n$ converges uniformly on compact intervals in probability to $ct$.

To discard late times, $\sup_n E\sup_{0\le t\le1}|Y_n(t)|^2<\infty$ follows from the linear equation and Doob's inequality. By stationarity, summing the second-moment bounds on unit intervals gives probability $O(1/K)$ of exceeding $\delta j$ on some $[j,j+1]$ with $j\ge K$. For small fixed $\delta>0$ the penalty exceeds $2\delta j$ there except on an event of vanishing probability by Poisson tails when $\liminf\lambda/\sqrt n>0$. The starting value is tight, proving the compact-time reduction. If $\lambda/\sqrt n\to\infty$, on any fixed $[\epsilon,K]$ the penalty diverges uniformly. On $[0,\epsilon]$ the maximum is between $Y_n(0)$ and $Y_n(0)$ plus its modulus of continuity there, negligible as $\epsilon\downarrow0$ by compact convergence. This proves B.

## 5. A separate clock race at each lattice level

For $k/n\to x>1/2$, including $x=1$, the stationary hitting time $\tau_{\ge k}$ satisfies $r_k\tau_{\ge k}\Rightarrow\operatorname{Exp}(1)$. Indeed $r_k$ is exponentially small by (3). The first-hit error in (4) vanishes. For fixed $s>0$, the first $\lfloor s/(\mu r_k)\rfloor$ independent cycle maxima miss the level with probability tending to $e^{-s}$. Their summed durations multiplied by $r_k$ converge in probability to $s$ by the cycle variance bound. Sandwiching at $s\pm\epsilon$ proves the claim, with no independence needed between success and cycle length.

Split time into successive independent rate-$\lambda$ exponential intervals between sink arrivals. For the event $\{\Xi_n<k\}$ the thresholds in them are $k,k+1,\ldots$. A single interval with stationary initialization misses level $l$ with probability $1-E\exp(-\lambda\tau_{\ge l})$. If $r_l/\lambda\to w$ this tends to $1/(1+w)$, with the natural values at 0 and infinity.

In C and D the sink rate is exponentially small. Any fixed number of interval tests become independent up to $o(1)$. To justify this, ignore the first $n^2$ time units of each interval. Early sink arrivals cost at most $\lambda n^2$ per interval. The ignored crossing probability is bounded unconditionally by (4) plus $n^2r_l$, since sink times are independent of $X$ and $X$ is stationary. From any initial bit vector, after $n^2$ units the bit law is within $n e^{-2n^2}$ of stationarity by the independent flip representation. Couple to a fresh stationary vector, conditional on past interval histories, and use memorylessness of the remaining sink wait. This proves the product for finitely many intervals. All intervals beyond threshold $n$ are automatic.

For C, starting at $k=k_n+j$, (3) gives $r_{k+\ell}/\lambda\to vq^{j+\ell}$ at every fixed $\ell$. Beyond any fixed number of intervals the total hit probability is bounded by summing $E_l+r_l/\lambda$ over remaining levels. The $E_l$ sum is exponentially small, and successive binomial ratios give a uniform geometric majorant for $r_l/\lambda$ since $k/n$ stays strictly above $1/2$. This proves (1). For D the same tail after the first interval tends to zero because the ratio tends to zero. At the preceding level the first interval alone hits with probability tending to one, while the next higher level, if present, is missed with probability tending to one. This yields the asserted two-point mixture. When $\lambda=o(n2^{-n})$ use the first interval at $k=n$.

## Reproducible checks

[check.py](check.py) solves an exact finite recursion for the distribution and independently checks it against drive-epoch stabilization of small sandpiles. It also evaluates the near-capacity crossover. [Output](check_output.txt) · [record](log.md). The finite checks do not establish rates of convergence.
