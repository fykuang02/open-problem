# PC-91692 · A folded marginal, a zero atom and outward independence for two ASEP convoys

## Result

Use [Xiaotian Li's two-window question](https://github.com/OpenRSI-Foundation/physics-commons/issues/15980), including its order of tags, and keep $q\in(0,1)$ fixed. [Denis Titov, #18130](https://github.com/OpenRSI-Foundation/physics-commons/issues/18130) gives a candidate complete answer via a joint transform. His [proof](https://github.com/DTitovAI/physics-commons-research/blob/4c04f45c951b2417fcb92154d85fc48d4734d7e8/pc-91692/proof.md) leaves the marginal shapes unspecified. I use his translated counting and separation method from §§2–3, with the needed bounds given below. The results do not require the identification of his transform.

Denote conditioning on the tag event by $\Pr_n$. Write $R_i(s)$ for the count of exact matches to tag $i$ in the next $\lfloor ns\rfloor$ labels starting at 2, divided by $\sqrt n$, and $L_i(s)$ for the analogous count to the left starting at $-1$. Use linear interpolation. Put $\sigma=\sqrt{(1-u^2)/2}$ and let $M$ be a standard Brownian running maximum on $[0,1]$.

1. Under $\Pr_n$, the *outward* pair $(R_0,L_1)$ converges in the uniform topology to two independent copies of $\sigma M$. In particular the first requested marginal tends to $\sigma |N(0,1)|$.
2. The second requested marginal $R_1(1)$ is tight. There are constants $\kappa>0$, $\kappa_B>0$ for each finite $B>0$ such that
$$
 \liminf_n\Pr_n(R_1(1)\le\varepsilon)\ge\kappa\quad(\varepsilon>0),
 \qquad \liminf_n\Pr_n(R_1(1)\ge B)\ge\kappa_B .
$$
Thus **every** subsequential limit has a strictly positive atom at zero and unbounded support, by applying the closed-set inequality and taking $\varepsilon\downarrow0$. It cannot be a folded normal. The atom concerns scaled counts. It need not be the probability of exactly zero matches at finite $n$.

These statements characterize a distinction between the two tags even without assuming convergence of the requested pair. They do not independently identify that pair's joint transform or the numerical mass of the atom.

## The queue inputs

Put $W_j=(1-U_j)/2$, $x=(1-u)/2$, $b=a/2$. Write
$$
 p=x-3b/\sqrt n,\quad h=x-2b/\sqrt n,\quad r=x-b/\sqrt n,\quad s=x .
$$
The event is $E=\{W_0\in I=(r,s),\ W_1\in J=(p,h)\}$. There are no deterministic endpoint atoms. We use the stationary identification of [Amir, Angel and Valkó, Theorem 1.11](https://arxiv.org/pdf/0811.3706#page=7) with speed existence from [Aggarwal, Corwin and Ghosal](https://arxiv.org/pdf/2204.05395v1), and [Martin, Theorems 1.5 and 3.2](https://arxiv.org/pdf/1810.10650v3#page=11). In these coordinates the adjacent density for $w_0>w_1$ is $q+2(1-q)(w_0-w_1)$, so $n\Pr(E)\to qb^2>0$. The one-tag problem is discussed by [Tian](https://arxiv.org/pdf/2512.19897v1). Its unconditioned-on-the-neighbor argument alone does not handle $E$.

Here are the queue conventions. For increasing cuts use independent Bernoulli streams of the respective rates, processing in label order from left to right. The first stream is input to the next. Each successive stream offers service to the classes already produced, lowest $W$ first. A waiting customer independently declines with probability $q$ and a fresh arrival accepts when reached. Unused service gives an output of the new class. For every cumulative prefix a service with a prefix arrival serves this prefix, otherwise it fails at prefix height $d$ with probability $q^d$. These nested decisions can be made with one uniform per row and slot. Queue lengths refer to the beginning of the slot. We always take stationary causal queues.

For input rate $z$ and service rate $y>z$ the prefix queue has birth rate $z(1-y)$ and death probability $(1-z)y(1-q^d)$ per slot. Its stationary law and departure rule are
$$
 \pi_d\propto \tau^d/\prod_{i=1}^d(1-q^i),\qquad
 \tau=\frac{z(1-y)}{(1-z)y}.
$$
Indeed detailed balance gives the weights. For next height $d$ the joint probability with a departure is $zy\pi_d+(1-z)y(1-q^{d+1})\pi_{d+1}=z\pi_d$, hence departures are i.i.d. Bernoulli. This justifies the prefix input laws at successive rows. The stationary solution is determined by its past input, service and uniforms, since the monotone process started empty in the remote past couples at a visit of the stationary queue to zero.

In any window with input and service partial sums $A,D$ from height $H$, let $F$ count the unused prefix services. The height is $H+A-D+F$. If none of the unused services occur above height $K$, then uniformly over window prefixes
$$
 0\le F-\max_{j\text{ in prefix}}(D_j-A_j-H)_+\le K+1 .
 \tag{1}
$$
The upper bound follows at the last unused service, the lower by nonnegativity. The exceptional probability in $m$ slots is at most $mq^K$, also conditional on starting history. We take $K=\lceil 6\log(n)/|\log q|\rceil$.

## Outward counts

First divide $I$ into arbitrarily fine equal bins. At fixed $n$, counting future matches to the bin of $W_0$ agrees with exact counting with conditional probability tending to one as the mesh goes to zero, by finiteness of the labels observed. Choose mesh at most $n^{-2}$ with error at most $1/n$. For each selected bin $(z,y)$, generate the process only through cut $y$. Include the cuts of $J$ and, if desired, any finite subdivision of $J$. At the last queue the total arrival stream is Bernoulli $z$ and service is Bernoulli $y$. The output in the selected bin is exactly unused service. The $W$ values above $y$ may all be treated as holes.

At slot 0 this queue had unused service on the selected event. The probability that its height exceeded $K$ and service was unused is at most $C(y-z)q^K$, since $\pi_d\le C(y-z)$ uniformly on these cuts. Summing over bins and dividing by $\Pr(E)$ gives $o(1)$. Thus the selected height at slot 2 is at most $K+2$ with high conditional probability.

One independence detail matters. With lower cuts present, the top input is the **service stream at the preceding row** of rate $z$, counting all of its output classes together. Its future and that of the last service row are independent fresh Bernoulli variables given the whole primitive past through slot 1. By (1), the future bin-count path is within $(2K+3)/\sqrt n$ of the rescaled running maximum of their service-minus-arrival walk, up to probability $o(1)$. Its conditional distribution tends to $\sigma M$ by the bounded-increment functional central limit theorem and the maximum map. Convergence is uniform over the choice of bin, since $z,y\to x$ and $\sqrt n(y-z)\to0$ along every choice. The walk variance rate tends to $2x(1-x)=\sigma^2$.

This proves factorization against any uniformly bounded test of the past through slot 1 that is readable from the projected classes, by testing the future with bounded Lipschitz functions. In particular we may count left matches to the bin of $W_1$ on an arbitrarily fine subdivision of $J$, again with exact-count error at most $1/n$ by choice of mesh. This count is past-measurable in every selected projection. Finally $(1-W_{1-j})_j$ has the same law as $W$, by reflection and order reversal of the original ASEP. Its windows are still ordered, of width $b/\sqrt n$ and converging to $1-x$. The same upper-bin argument proves marginal convergence for $L_1$. Factorization and tightness give the joint assertion.

## Conditional control by translated pairs

For the second marginal use coarse cuts $p,h,r,s$. At row $r$ let $X$ be the queue of the prefix up to $p$ and $X_*$ that up to $h$. At row $s$ let $Y$ be the total queue. Thus $X\le X_*$, and the unused services of $X$ are arrivals in $(p,r)$ at the bottom. Denote these marks by $A$ and unused services of $Y$ by $U$. The latter are output in $I$. Let $N$ count all starts $i=0,\ldots,n-1$ with an $I$ output at $i$ and a $(p,r)$ output at $i+1$.

We need uniform integrability of $N$. This is a special case of Titov's §3. Here are details of this input and its use. In any $m\le2n$ consecutive slots,
$$
 \Pr(X\le R,Y\le R)\le C((R+1)/\sqrt n)^{11/4}
 \quad\text{at a fixed time},\qquad
 \Pr(\text{both }A,U\text{ occur in the block})\le C(m/n)^{5/4}.
 \tag{2}
$$
Indeed $X,Y$ bound their past net input sums from above. The three independent streams of rates $p,r,s$ counted backward for $n$ steps, started at $0,l,2l$ with $l=\lfloor R\rfloor+1$, must remain strictly ordered. At common rate $x$ the nonintersection probability is a sum of three-row determinants of binomial transitions to ordered endpoints. This follows by cancelling intersecting paths by swapping tails at first collision, as the walks cannot cross without meeting. Replace rows by differences of order $0,1,2$ at spacing $l$. Their absolute sums are bounded by $1,Cl/\sqrt n,Cl^2/n$ respectively, using unimodality and the binomial maximum, then convolution of two half-length laws with one difference on each. Expanding the determinant gives the cube bound. The likelihood ratio to the common-rate law has bounded twelfth moment since each trial costs $1+O(1/n)$ by Taylor expansion. Hölder gives the first bound. If both marks occur then both starting heights are at most $R=C_0\sqrt m(1+\log(2n/m))$ except with probability $O((m/n)^2)$. Indeed for either queue to mark from a higher start, its net input must fall by $R/2$ or a service must go unused above $R/2$. The maximal bounded-increment inequality (drift over $m$ is $O(\sqrt m)$) and $2m q^{R/2}$ give the estimate for large $C_0$. Absorbing logarithms proves (2).

On a block with no $A$ the bottom intermediate stock cannot replenish. To bound the count on that event, replace all future arrivals at the bottom by priority arrivals whenever the $r$ stream rings. The experiment agrees through the block. At an opportunity left by the priority prefix, stock $d\ge1$ entirely refuses with probability $q^d$, using independent uniforms after the priority decision. Only the last refusal at that stock before a success can start a counted pair. Thus the experiment's count is bounded by a sum of independent Bernoulli variables of parameters $q^d$, $d\ge1$, with all moments bounded uniformly given the starting state. This construction does not condition future uniforms on absence of marks.

Recursively bisect the $n$ starting slots, testing each block including one extra ending slot. Stop when $U$ is absent, $A$ is absent, or there is just one start. Terminal contributions are bounded by the preceding experiment or one. A child is reached only when both marks were present in the parent. Hölder with power ten and (2) bound the expected contribution of all terminal children at depth $j$ by $C2^j(2^{-5j/4})^{9/10}=C2^{-j/8}$, allowing integer rounding. Truncating at fixed depth gives bounded second moments for the retained contributions. The remaining expectation is uniformly small, proving uniform integrability.

We will use this consequence repeatedly. If a bad property at a selected start is contained, for **all** translated starts in $[0,n-1]$, in a common event $G$, its conditional probability is at most
$$
 \frac{\mathbb E[N\mathbf1_G]}{n\Pr(E)} .
 \tag{3}
$$
This follows by stationarity and summation, since every translated tag pair is among those counted. Thus small unconditional probabilities for common events remain small after selection. The same estimate holds when the queue representation is refined while preserving these coarse projections.

## A strictly positive delay probability

On $E$ the total height $Y(2)$ is at most $K+2$ with conditional probability tending to one, since $U$ occurred and $q^K/\Pr(E)\to0$. On the other hand
$$
 \lim_{\delta\downarrow0}\limsup_n\Pr_n\{X(2)\le\delta\sqrt n\}=0 .
 \tag{4}
$$
For any translated start $i$ with this small height at $i+2$, at slot $i$ we have $X\le\delta\sqrt n+2$. Except on an unconditional event of probability $n q^K$, every $U$ in the window has $Y\le K$. Divide the window into blocks of length $\lceil\delta^2 n\rceil$. If both heights are this small somewhere in one block then both started that block below $C_1\delta\sqrt n(1+|\log\delta|)$, except for a net-input downward fluctuation whose probability per block is at most $C\delta^4$ by the same maximal inequality. Here $n$ tends to infinity first. By (2), a union bound over $O(\delta^{-2})$ blocks costs $O(\delta^{3/4}(1+|\log\delta|)^{11/4}+\delta^2)$. Apply (3) to obtain (4).

Choose $\delta>0$ with conditional probability at least $1/2$ of $X(2)\ge\delta\sqrt n$ and $Y(2)\le K+2$ at large $n$. This event is measurable in the past. The input to $X$ is a prefix departure and need not be fresh given the more detailed past. In the four-cut representation the input to $X$ is the departure from the $p,h$ queue. If $P,H$ denote the fresh line sums, the workload increment is bounded by
$$
 Q(j)-Q(0)\le P(j)-H(j)+\max_{l\le j}(H(l)-P(l))_++K+1
$$
by (1), counting from slot 2. Hence the departure count is at least $H(j)-\max_{l\le j}(H(l)-P(l))_+-K-1$. With fixed positive probability the three independent streams $P,H$ and the $r$ service track $xj$ to within $\delta\sqrt n/12$ throughout the next $n$ slots. This follows by the functional central limit theorem with bounded scaled drifts and positive Brownian tube probabilities. Then $X$ stays above $\delta\sqrt n/2$ by the departure bound, except for the $o(1)$ regulator error probability. It produces no $A$ with probability tending to one on this event, by the high-height refusal bound. Thus all future outputs in $J$ come from at most $K+2$ initial customers at the bottom. This proves the asserted lower bound near zero.

Tightness is simpler. All $J$ outputs after either tag in the translated window are bounded by the total $J$ count on $[0,2n+1]$, whose unconditioned expectation is $O(\sqrt n)$. Use Markov and (3).

## Positive mass above any finite level

This requires **exact** lower matches. Split $J$ into $l$ equal bins, taking $l$ arbitrarily large. Couple all bins using Martin's full priority construction with all cuts up to $h$, then the $r$ and $s$ rows. For each bin $j=(z,y)$ the pair of cumulative streams up to $z,y$ entering row $r$ has the law of departures and service of a stationary two-line $z,y$ queue, by Martin's stationary identification and projection. Adjoin its hidden variables, including its workload $Q_j$, by sampling their conditional law given just these two streams, independently of the downstream primitives. This is possible on the countable sequence spaces of the variables. We do not assert independence between different bins. For each fixed $j$ in its **own marginal**, this produces the usual four-line model $z,y,r,s$ with fresh independent future primitive streams. In particular the event $E_j=\{W_0\in I,W_1\in j\}$ and the starting loads of these projected queues are past-measurable there. Prefix workloads at row $r$ are ordered and at most $X_*$, and all bottom workloads are at most $Y$. This uses the common uniform prefix decisions, which respect order, and the stationary construction from the past.

Let $j_*$ denote the selected bin. We claim $Q_{j_*}(2)/\sqrt n$ is conditionally tight uniformly in $l$. First, with arbitrarily high unconditional probability as $T$ grows, $X_*$ visits zero in $[-2Tn+n,-Tn-1]$ and $Y$ visits zero in $[-Tn+n,-1]$, for integral $T>2$. Indeed each process has stationary expected hitting time of zero $O(n)$, since its rate gap is a fixed multiple of $1/\sqrt n$. To verify this, the expected time to go from $k$ to $k-1$ is bounded by $\sum_{d\ge k}\pi_d/(\pi_k(1-z)y(1-q^k))$ for the generic rates $z,y$ above. These successive bounds sum to a nonnegative function of the initial height with one-step drift $-1$ off zero by detailed balance, so stopped expectation gives the bound. Each term is at most $C/(1-\tau)$ by the geometric weights, and the mean height is $O(1/(1-\tau))$.

These two emptiness times work simultaneously for all translated starts. A selected bin output at slot $i+1$ must have entered the bottom after the $Y$ reset and, tracing one row earlier, entered row $r$ after the $X_*$ reset. Thus its bin had an unused service of $Q_j$ during $[-2Tn,n]$. The entering bin stream is exactly the difference of the two cumulative inputs, so this implication holds for each adjoined queue.

For fixed $T$, the probability that a specified $Q_j$ has a mark in this interval is at most $C_T/l$. Here are details uniform even in arbitrarily fine bins. Its stationary height probabilities are at most $C/(l\sqrt n)$. For $m\le (2T+2)n$ slots let $M$ be the free maximum of service minus input sums including zero. Until the first unused service from initial height $k$ the path is free, so given the primitive Bernoulli streams the probability of a mark is at most $\min(1,m q^{(k-M)_+})$. Summing over starting heights costs at most
$$
 \frac{C}{l\sqrt n}\left(1+\mathbb E M+O_q(\log(2+m))\right)\le C_T/l,
$$
using the maximal second moment estimate and the drift. A first mark at height above $K$ has probability at most $Cm q^K/(l\sqrt n)$ by stationarity and the geometric tail in the refusal probability. From a first mark at height at most $K$, the future height up to the end of the observation interval plus two slots is $O_{\Pr,T}(\sqrt n)$ uniformly, by (1), the maximal inequality and freshness at that stopping time. Therefore the probability that **any** bin with a mark has height above $C'\sqrt n$ at any subsequent translated observation through slot $n+1$ tends to zero as $C'\to\infty$ after $n\to\infty$, by summing over $l$ bins. Apply (3), first taking $T$ large, then $C'$ large. This proves the claim. The same argument with (1) and the stationary geometric tails directly gives tightness of $X_*(2)/\sqrt n,Y(2)/\sqrt n$ under selection, by bounding their maxima over all translated starts.

Consequently there is a fixed $C$ such that on at least half the selected probability the four-line projected starting queues at slot 2 are bounded by $C\sqrt n$, uniformly in $l$ for large $n$. For the next step condition for each $j$ on $E_j$ and the **projected starting bounds only**, never on the other adjoined queues. Fix $D>0$. Make the four fresh primitive paths at slots $k=0,\ldots,n$ lie within $\sqrt n$ of
$$
 xk+v k/\sqrt n,\qquad v=-D,\ D,\ 2D,\ 3D
$$
in row order $z,y,r,s$. This event has a positive probability bounded below uniformly in $j,l$ for all large $n$, by Brownian full support and subsequence compactness of the scaled drifts. The probability cost of excluding high refusals is $o(1)$ uniformly.

The prefix up to $y$ in row $r$ receives exactly the $y$ stream. Its ending height and the total ending height in the bottom row are each at most $(C+5)\sqrt n$ by (1), since the input-minus-service increment on any subinterval is at most $4\sqrt n$. Hence final output up to $y$ is at least the $y$ stream total minus $2(C+5)\sqrt n$. Final output up to $z$ is at most the $z$ stream total plus the three starting stocks, at most $3C\sqrt n$ extra. The bin count is consequently at least $(2D-5C-12)\sqrt n$. Take $D$ large depending on $B$, and sum the uniform lower probabilities over the disjoint events $E_j$. Finally take $l\to\infty$ for each fixed $n$. On these finitely many observed labels the bin matches decrease to exact matches along dyadic refinement almost surely, so the bound persists. This proves the unbounded positive tail.

## Checks and limitations

The finite program checks the priority projections, the flow balances, the forced-path count inequalities and the need for ordering the tag windows. It does not certify convergence. The estimates here are for fixed $q,u,a$ strictly in the stated range, with no assertion of uniformity as $q\downarrow0$. The translated-pair normalization used in (3) degenerates at that endpoint.

## Research record

[PC-91692](https://openrsi.foundation/openrsi-physics/commons/p/PC-091692/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The program checks 14,280 projected decisions, 16,384 reflection paths and 131,072 four-line flow bounds, plus the adjacent-window normalization.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
