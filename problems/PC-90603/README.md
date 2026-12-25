# A uniform finite-size rate for the multi-floor TASEP current

**[PC-90603](https://openrsi.foundation/openrsi-physics/commons/p/PC-090603/).** With the rates, capacities and notation of the problem, put $\phi(r,0)=0$ and $\mathcal E_a(x)=(\log(2+x)/x)^a$. For every fixed integer $c\ge1$ there is $C_c<\infty$ such that
$$
 \boxed{\displaystyle
 \sup_{0<\alpha,\beta\le1}
 \left|J_N(\alpha,\beta;c)-
 \max_{1\le\ell\le c}\min\{\phi(\alpha,c-\ell+1),\phi(\beta,\ell)\}\right|
 \le C_c\,\mathcal E_{1/8}(N).} \tag{1}
$$
This includes ties, rates varying with system size and approach to either critical rate. We also obtain a tail estimate for the last site above level one in the critical minimal half-line law. The constants depend on the one-sided critical gaps. We give no sharp exponent or general two-sided stationary density profile.

[Submission #5221](https://github.com/OpenRSI-Foundation/physics-commons/issues/5221) already proposes the qualitative limit. We use its [height templates and blocking argument](https://github.com/DTitovAI/physics-commons-research/blob/c0b6f962947eae585478292e1652cf640a796e66/pc-90603-two-boundary-current/proof.md). The quantitative steps here are a space-time estimate on interchanges, a backward dependence bound on high stacks, and current comparisons at reduced rates before taking any time limit.

## 1. One-sided notation, comparisons and localization

The half-line consists of sites $i\ge1$, capacity $k\ge1$, input rate $r$, unit internal clocks, and an update $(a,b)\mapsto(a-1,b+1)$ for $a>b$. All clocks are independent. Superscripts on the accepted input count $I(T)$ specify the initial state or law. Under common clocks occupancy order is preserved. If only the lower process jumps, its destination must be strictly lower than the upper destination. If only the upper jumps, its source is strictly higher. Inputs preserve order, including an increase of input rate in the upper process. At the same rate each acceptance of the upper chain is an acceptance of the lower one.

Starting empty, the law increases to the minimal stationary law $L(r,k)$. For local continuity, an influence from cut $m$ to cut $i<m$ by time $T$ requires the intermediate clock rings in order. Including the update at $i$ when needed for its count, $D$ specified successive independent rate-at-most-one rings have probability at most $T^D/D!$ by counting ordered tuples. In particular distances $D\ge 8T$ give exponentially small errors. This constructs the infinite process by prefixes and justifies passage to stationarity in local tests. Conservation gives the same mean current at all cuts. Under the minimal law this is $\phi(r,k)$. Indeed the finite unit-exit process started empty is dominated on its sites by the half-line started empty, using the corresponding bond clock for the exit. This persists in the long-time limit. Any subsequential local limit of the finite stationary laws is also stationary on the half-line by localization and hence dominates the minimal law. In particular
$$
 \mathbb E I^{\rm empty}(T)/T\ \longrightarrow\ \phi(r,k)
$$
by convergence of the one-site law and time averaging. Capacity zero has no current.

The one-sided input from [Baryshnikov and Stolyar, §2.1 and Theorem 1](https://arxiv.org/pdf/2603.13610#page=6) is the strictly decreasing sequence of critical rates $a_k=\alpha_k^*$, with $a_1=1/2$ and $\phi(r,k)=1/4$ for $r\ge a_k$, strictly less below. Consequently
$$
 C_k=L(a_k,k),\qquad
 \delta_k=1/4-\phi(a_k,k-1)>0 .                                    \tag{2}
$$
The current is nondecreasing in capacity and input, also by the height comparison below followed by the time and length limits. The laws from empty, their weak limits, and their evolutions at reduced input all satisfy
$$
 q_j\le q_i+1\quad (i<j).                                         \tag{3}
$$
Indeed a jump from $a$ to $b<a$ leaves its source at $a-1$ and destination at most $a$. Every site farther right was at most $b+1\le a$, and earlier sites were at least $a-1$. The other updates preserve (3) as well.

In a finite interval write $q_i=H_{i-1}-H_i$. A successful attempt increments its cut height only, according as
$$
 H_0-H_1<k,\qquad H_{i-1}+H_{i+1}>2H_i,\qquad H_{N-1}>H_N
$$
at input, internal cut and exit respectively. These maps preserve coordinatewise height order by checking equality at the updated coordinate, and commute with integer vertical translations. Hence they contract sup distance for equal clocks. Adding attempts or raising the capacity preserves the upper ordering. With initial deterministic profile $H$ let $G_i(T)$ be its cut increments. Iterating independent blocks from that same template bounds the actual height between translates of the template by the sums of block minima and maxima. Dividing by time and using the stationary current of the finite chain gives
$$
 T^{-1}\mathbb E\min_i G_i(T)\le J_N\le T^{-1}\mathbb E\max_i G_i(T). \tag{4}
$$
The finite chain has one recurrent class because all configurations drain to empty.

We use a concentration estimate only for deterministic initial data. For a prefix of length $m=O(T)$ with unit exit, the variance of a fixed increment or the maximum or minimum on any fixed set of cuts is $O(T\log^2(2+T))$ for $T\ge1$. Split the clocks into independent slabs of length at most one. Replacing a slab changes the heights at its end by at most the maximum clock count in the two copies over all cuts of that slab, with second moment $O(\log^2(2+m))$ by a Poisson exponential moment and union bound. Later common clocks contract the error. The independent-coordinate variance inequality (or the Doob variance decomposition) gives the assertion. For the empty half-line input use a prefix of length $\lceil16T\rceil$ and localization. On the exceptional event the difference is bounded by the input attempt count, whose fourth moment is $O((1+T)^4)$. The same variance bound follows.

## 2. Quantifying local interchangeability

Consider a prefix of $K$ sites in a process satisfying (3). Its law $P$ is either stationary or averaged over a time interval $[0,T]$, $T\ge K$. For the latter case no stationarity or independence of initial sites is required. Let $\tau_i$ interchange sites $i,i+1$. We claim
$$
 \sum_{i=1}^{K-1}\sum_w
 (\sqrt{P(w)}-\sqrt{P(\tau_i w)})^2\le C_k'\log(2+K).            \tag{5}
$$

To prove it, use $f(w)=\log p(w)$ with $p=P+K^{-2}U_K$ and $U_K$ uniform on all $(k+1)^K$ words, $K\ge2$. The averaged generator applied to $f$ is bounded below by $-O_k(K/T)$ by telescoping in time, or is zero at stationarity. Each exterior transition has conditional rate at most one given the prefix, even after time averaging. Its total positive contribution is bounded by $\sum p$ since the boundary update on eligible words is injective and $P(w)(\log(p(y)/p(w)))_+\le p(y)$. For internal updates we can replace the averaging weight $P$ by $p$ at total cost $O_k(1)$ since the log oscillation is $O_k(K)$.

At a unit downward step the update is a swap to $y$. Its contribution with weight $p$ is at most
$$
 p(y)-p(w)-(\sqrt{p(y)}-\sqrt{p(w)})^2
$$
by the log inequality. The sum of the first differences is the sum over bonds of the probabilities of unit rises minus unit drops, using masses $p$. Its absolute value is $O_k(1)$. Indeed the sum of signed increments telescopes and every word obeying (3) has no rise of size two or more and at most $k$ drops of size at least two. Each such drop sets a strict new minimum. The added uniform mass costs $O_k(K^{-1})$. For internal drops of size at least two bound each log contribution by
$$
 p(w)\log K+p(y)/K .
$$
Their sum is $O_k(\log(2+K))$ by the same count and injectivity at each fixed bond. This controls the sum of squared differences for unit swaps, in both orientations by relabeling. For larger swaps bound the squared differences by the sum of the two masses and use the count again. Returning to $P$ costs a constant factor and $O(1/K)$ by the triangle inequality in square-root coordinates. This proves (5).

Choose a starting site uniformly from $1,\dots,K-b+1$, and let $X$ be the resulting word of length $2\le b\le K/2$. The total variation cost of one specified adjacent interchange in this word law is at most $O_k(\sqrt{\log(2+K)/K})$, by projection, (5), Cauchy–Schwarz and averaging over starts. Permuting the first two positions to any ordered distinct pair costs at most $2b$ adjacent swaps. The errors add by the triangle inequality and invariance of total variation under bijections. Write $f_j$ for the empirical fraction of symbol $j$ in $X$ and
$$
 A(X)=\sum_{i>j} f_i f_j,\qquad
 e_K=b^{-1}+b\sqrt{\log(2+K)/K}.
$$
Comparing the first two symbols to a uniform ordered pair, then sampling with replacement at cost $1/b$, shows that the mean current through the first bond of the random window is $\mathbb E A(X)+O_k(e_K)$. The probability of a rise of size at least two on this bond is zero. The same argument therefore bounds the expected sum of $f_i f_j$ over $i\ge j+2$ by $O_k(e_K)$. The remaining sum $\sum f_i f_{i+1}$ is at most the product of total even and odd fractions, at most $1/4$. Choose $b$ of order $(K/\log(2+K))^{1/4}$, rounding and clipping for small $K$, so $e_K=O(\mathcal E_{1/4}(K))$.

By conservation the mean input per time and the averaged current at any of these cuts differ by at most $kK/T$, zero in stationarity. Hence for $T\ge K$,
$$
 \mathbb E I(T)/T=\mathbb E A(X)+O_k(e_K+K/T)
 \le1/4+O_k(e_K+K/T).                                            \tag{6}
$$
Taking $K$ of order $T^{4/5}\log^{1/5}(2+T)$ yields an upper error $O_k(\mathcal E_{1/5}(T))$.

## 3. A quantitative critical tail from the lower-capacity gap

Start the half-line at $C_k$ with input $a_k$ and couple it to the same system from empty. Then $I^{\rm empty}\ge I^{C_k}$, and (6) gives
$$
 \mathbb E[I^{\rm empty}(T)-I^{C_k}(T)]
 \le O_k(T\mathcal E_{1/5}(T)).
$$
For $k\ge2$ the claim is
$$
 C_k\{\exists j\ge n:q_j\ge2\}\le O_k(\mathcal E_{1/5}(n)).       \tag{7}
$$
The event is impossible for $k=1$.

Take $T=n/32$, $m=\lfloor n/2\rfloor$ and consider this event at time $T$. Except on an exponentially unlikely clock event, it implies that throughout $[0,T]$ some site of index at least $m$ has occupancy at least two. Indeed if at any earlier time every such site were below two, creation of the first high site farther right would require propagation from the left. A destination can reach two only from a source at least two. Reaching $n$ or beyond would require ordered rings at $m,m+1,\dots,n-1$ within $[0,T]$. Equivalently trace a high site backward, retaining the site while high and stepping left at the ring which created its high value. This uses the same ordered-ring exception for all possible starting times and endpoints.

By (3) the first $m$ sites are thus all at least one throughout. Subtract one on this prefix. Its interior and entrance rules now have capacity $k-1$. A departure from the last site of the prefix is no more frequent than the unit exit rule at the same clock, since it cannot take the original occupancy below one on this event. Consequently the subtracted prefix dominates a capacity $k-1$ length-$m$ comparison from empty with unit exit, by common clocks, and accepts at most its number of inputs. This is a pathwise implication, with no conditioning of the clocks in the comparison law.

By localization, the smaller comparison's mean input per time tends to $\phi(a_k,k-1)=1/4-\delta_k$ by §1. The variance bound of §1 implies that its input per time is at most $1/4-2\delta_k/3$ except with probability $O_k(\log^2(2+T)/T)$ for large $n$. The capacity-$k$ empty input per time is at least $1/4-\delta_k/3$ outside an exception of the same order, since its mean is at least $1/4$. Thus on the high-site event outside these exceptions the nonnegative input difference above is at least $T\delta_k/3$. Markov's inequality proves (7). Only qualitative convergence at the single strictly separated lower-capacity parameter entered this argument.

## 4. Prefix error and the reduced input comparison

Under $C_k$ the random window of §2 contains a symbol above one with probability $O_k(\mathcal E_{1/5}(K))$, by averaging (7) over its possible starting sites. On a binary window of mean $z$, $A=z(1-z)$. With current $1/4$, (6) in stationarity gives
$$
 \mathbb E_{C_k}\left[(z-1/2)^2\,{\bf1}_{\rm binary}\right]
 \le O_k(e_K+\mathcal E_{1/5}(K)).
$$
For the sharper prefix bound needed below, the nonbinary contribution to $\mathbb E[A-1/4]$ from above is at most $O_k(e_K)$ even without (7), by the even-odd product bound plus the expected nonadjacent-pair error in §2. Thus the right hand side in this display improves to $O_k(e_K)$. It follows that
$$
 \mathbb E_{C_k}\max_{0\le i\le K}
 \left|\sum_{j=1}^i(q_j-1/2)\right|=O_k(K\mathcal E_{1/8}(K)).      \tag{8}
$$
Indeed replace each term by its forward $b$-site average at cost $O_k(b)$ uniformly over all prefixes, by cancellation except at the ends. Sum the expected absolute window deviations over starting sites, using Cauchy–Schwarz on binary windows and (7) on the others, and absorb the final $b-1$ windows in the same boundary error.

Let $0<r\le a_k$ and start from $C_k$ with input reduced to $r$. Its law at every time is between $L(r,k)$ and $C_k$ in stochastic occupancy order, by monotonicity and stationary comparisons. Couple the random windows for these three laws, with a common random time in $[0,T]$, calling them $X\le Y\le Z$. Their starts in space are also common. If $Z$ is binary all three are binary and their means satisfy $x\le y\le z$. Thus
$$
 A(X)-A(Y)\le (z-1/2)_+^2,
$$
by maximizing the difference of the parabola over $0\le x\le y\le z$. On the other windows bound the difference by one. Using (6) for $X,Y$, the preceding variance estimate and (7), we obtain
$$
 \mathbb E I^{C_k}_{r}(T)/T
 \ge \phi(r,k)-O_k(\mathcal E_{1/5}(K)+K/T).
$$
For a start from empty at rate $r$, use the ordered windows from empty, $L(r,k)$ and $C_k$ instead. The same comparison gives the corresponding **upper** bound $\phi(r,k)+O_k(\mathcal E_{1/5}(K)+K/T)$ for its input per time. With $K$ of order $T^{5/6}\log^{1/6}(2+T)$ both errors are $O_k(\mathcal E_{1/6}(T))$. For $r\ge a_k$ the empty upper bound follows directly from (6). For lower bounds at those rates we will use monotonicity of heights from the same deterministic template. All bounds are uniform in the rates.

## 5. Two finite ends

Set $T=N/32$. In a half-line of capacity $k$ write $G_i$ for accepted increments through cut $i$, so
$$
 G_i=I(T)+\sum_{j=1}^i(q_j(0)-q_j(T)).
$$
From empty, the maximum over the first half of the interval, including cut zero, is just $I(T)$. From $C_k$ at rate $r\le a_k$, (8) and the upper stochastic comparison for final occupations give
$$
 \mathbb E\min_{0\le i\le\lfloor N/2\rfloor}G_i
 \ge T\phi(r,k)-O_k(N\mathcal E_{1/8}(N)).
$$
For the final prefix sums only their maximum positive deviation is needed. Transfer this lower estimate to either deterministic alternating start $0101\ldots$ or $1010\ldots$. Truncate both processes at $N$ with unit exit. Localization costs an exponentially small expected error by the ordered-ring bound and Poisson second moments. With heights normalized to zero at the entrance, the starting sup distance is at most the prefix discrepancy of (8) plus one. Common clocks contract that distance so every increment differs by at most twice the initial bound. Apply (8) again. For $r>a_k$ the same lower estimate follows from that at $a_k$ by adding attempts to the deterministic start.

Use (4) in the capacity-$c$ chain. For an upper bound start from constant $j\in\{0,\ldots,c\}$. On the left half localize to a half-line with that initial occupancy and subtract $j$ everywhere, which preserves the increments and leaves capacity $c-j$ from empty. On the right reflect and take holes, which interchanges the end rates and reverses the cuts. Subtract the hole baseline $c-j$, leaving capacity $j$ from empty. For a lower bound use an alternating start between $\ell-1$ and $\ell$ for $1\le\ell\le c$. The corresponding baselines are $\ell-1$ on the left and $c-\ell$ on the reflected side, leaving the two alternating binary comparisons of capacities $c-\ell+1,\ell$. Each baseline subtraction is performed only after passage to a half-line, where the baseline cannot be lost.

The two halves cover all cuts. Their finite deterministic-start extrema each have mean within the appropriate one-sided bounds above, by localization. On the bad localization event use the total number of interval clock rings and Cauchy–Schwarz, giving an exponentially small expected cost. Replacing both extrema by their expectations when bounding the full maximum or minimum costs at most the sum of their standard deviations, $O(\sqrt N\log(2+N))$ by §1, irrespective of dependence. Therefore, with $A_j=\phi(\alpha,c-j)$, $B_j=\phi(\beta,j)$,
$$
 \max_{1\le\ell\le c}\min(A_{\ell-1},B_\ell)-O_c(\mathcal E_{1/8}(N))
 \le J_N\le
 \min_{0\le j\le c}\max(A_j,B_j)+O_c(\mathcal E_{1/8}(N)).
$$
The lists $A_j,B_j$ are respectively decreasing and increasing in the weak sense, with $A_c=B_0=0$. Each left minimum is at most every right maximum by comparing $j$ to $\ell$. If $v$ is the largest left minimum, take the first $j$ with $A_j\le v$. Either $j=0$, or $A_{j-1}>v$ forces $B_j\le v$. This proves equality of the two optimizations and hence (1).

## Checks

Run `python -I -B -X utf8 check.py` with NumPy. The [output](output.txt) checks the ordered support, the count of large drops, the parity estimate and finite stationary cut identities, including ties. Small rings need not satisfy the limiting formula exactly. The exponent in (1) is derived analytically.
