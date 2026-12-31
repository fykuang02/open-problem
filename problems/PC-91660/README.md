# A quarter of comb sleepers on teeth at low rate and a larger logarithmic frequency of reversal

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91660](https://openrsi.foundation/openrsi-physics/commons/p/PC-091660/). Related threads include [#16465](https://github.com/OpenRSI-Foundation/physics-commons/issues/16465) · [#16741](https://github.com/OpenRSI-Foundation/physics-commons/issues/16741).

Use the stationary sampling experiment of [PC-91660](https://openrsi.foundation/openrsi-physics/commons/p/PC-091660/), with one initially active particle per nonsink vertex. Write $M_n=T_n+B_n$ for the total on the comb, $b(\lambda)=\liminf_n E B_n/n$, and $\rho(\lambda)=\lim_n E I_n/n$ on the bare interval. For that last limit see [Hoffman, Johnson and Junge](https://arxiv.org/abs/2406.01731) and [the later density paper](https://arxiv.org/abs/2605.00207). The ordering is the question of [Junge, Meisel and Morelli](https://arxiv.org/abs/2508.14977v2).

The negative answer is already claimed in [sultan11th, #16741](https://github.com/sultan11th/physics-commons-research/blob/25160291dece58d6c0bd4592f8aeff2712abb886/pc-91660/proof.md), which gives lower logarithmic density $1/58$ for the reversal and a one-sided bound on the ratio of expected tooth to spine counts. I take its stack, close-gap and density bounds as stated inputs below. This extension supplies a converse tooth estimate, concentration on the natural absolute scale and an improved frequency of reversal via exact decimation on the interval.

**Results.** At every $n,\lambda>0$ with $n$ integral,
$$
 E T_n\ge\frac{E B_n}{3(1+\lambda)} .
$$
In particular $E T_n/E B_n$ tends to $1/3$ in the iterated sense $n\to\infty$ (limsup and liminf), then $\lambda\downarrow0$. For each $\epsilon>0$, all sufficiently small fixed $\lambda>0$ and all sufficiently large $n$,
$$
 \Pr\{|T_n-M_n/4|>\epsilon n\sqrt\lambda\}
 \le C_\epsilon\exp(-c_\epsilon n\sqrt\lambda). \tag{1}
$$
Moreover $T_n/M_n$ concentrates exponentially about $1/4$ to any fixed tolerance for all sufficiently small fixed rates (count $M_n=0$ as failure). For every $1\le z<3\sqrt2/4$, the set $G_z=\{\lambda:b(\lambda)>z\rho(\lambda)\}$ has
$$
 \liminf_{X\downarrow0}\frac{1}{\log(1/X)}
       \int_X^1 {\bf1}_{G_z}(\lambda)\,\frac{d\lambda}{\lambda}
 \ \ge\ \frac{\log(3\sqrt2/(4z))}{\log(3/(2z))}. \tag{2}
$$
The same bound holds for a measurable subset of $G_z$ on which $B_n>zI_n$ with exponentially high probability **under any coupling** of the two graphs, with rate-dependent constants. At $z=1$ the bound exceeds $0.145$. No existence of the two separate comb limits follows.

## 1. Reverse comparison by delaying the spine

Use the legal stack topplings of #16741 §1. Put $q=1/(1+\lambda)$, the probability of a jump instruction. For a fixed column with sites $t,b$ and a set $w$ disjoint from them, let $P_y$ denote the chance the final set equals $w\cup\{y\}$. Consider the state $C_y$ with sleepers exactly on $w$ and just one active particle at $y$. Use the legal order that postpones $b$ until all other sites are inactive. Write $N_y$ for the expected number of visits to $C_y$ before a toppling, finite by the finite-graph stabilization estimates in #16741.

Now $P_b=(1-q)N_b$. Indeed the initially active spine site must topple. Its last toppling if finally occupied has to be a sleep on a lone particle, since after a jump any particle left or arriving would still require toppling. By the priority rule everything else is already stable, so the preceding state was $C_b$. Conversely this sleep terminates the process. For the tooth we have $P_t\ge(1-q)N_t$. Each visit to $C_b$ produces a visit to $C_t$ at the next step with probability $q/3$. Therefore $P_t\ge(q/3)P_b$. Sum over $w$, adding the event both sites are occupied to each side with the appropriate coefficient. This proves the finite lower bound. The small-rate upper bound is supplied by #16741, §7.

## 2. Conditional marks and concentration

Condition on the vector of final counts (zero, one or two) in each column. For a fixed integer $K$, keep singleton columns at distances at least $K$ from both sinks and every other occupied column. Call their number $m$. For any such column, even given the other marks (tooth or spine) completely, its conditional probability of a tooth lies between
$$
 l=\frac{q}{3+q},\quad u=\frac{r}{1+r},\qquad
 r=\frac13+\frac{2(1+\lambda)}{3K(1-2K^2\lambda)}. \tag{3}
$$
Here $2K^2\lambda<1$. The lower bound is from §1 and the upper is Lemmas 7–8 of #16741, specifically the isolated-column comparison before summation. Partial revelation preserves both bounds by averaging. Hence the number of teeth among those $m$ columns is bracketed stochastically by binomials with parameters $(m,l)$ and $(m,u)$, by sampling successively with independent uniforms. No conditional independence assumption is needed.

To control omitted sites use $J_H$, the number of consecutive gaps at most $H$ in the ordered list of occupied column indices with repetitions. The exponential estimate in the proof of Lemma 6 of #16741 is
$$
 E e^{a_H J_H}\le 2e^{\sqrt{48}\,n\sqrt\lambda},\qquad
 a_H=\log\frac1{4\lambda(1+6H(H+1))}>0. \tag{4}
$$
Write $L=n\sqrt\lambda$. With $H=\lfloor 1/(12\sqrt\lambda)\rfloor$, for small $\lambda$ we have $a_H\ge1$, $n/H\le24L$. Since $M_n\le1+n/H+J_H$, except on an event of probability at most $2e^{-L}$ we have $M_n\le40 L$ when $L\ge1$.

Take $0<\epsilon\le1$. Choose $K$ large, then $\lambda$ small, so the endpoints in (3) are within $\epsilon/160$ of $1/4$ and $a_K\epsilon/16\ge\sqrt{48}+1$. By (4), $J_K\le\epsilon L/16$ except with probability at most $2e^{-L}$. Since $M_n-m\le4K+2J_K$ (two ends per short gap and at most two occupants per boundary column), this is at most $\epsilon L/4$ for sufficiently large $n$. On these good count vectors the mean shifts of the bracketing binomials from $m/4$ are at most $\epsilon L/4$. Hoeffding's bound on deviations by $\epsilon L/2$ for $m\le40L$ gives a total conditional error at most $2e^{-\epsilon^2 L/80}$, zero if $m=0$. This proves (1).

**Random proportions.** The construction in #16741, Lemma 4, actually couples $M_n(x)\ge I_n(\varphi(x))$ almost surely, where $\varphi(x)=x(4+3x)/(2(1+x))$. The acceptable column stabilization loses at least as many particles as the legal one, and its remaining count has exactly the indicated interval law. By [Hoffman, Johnson and Junge, Propositions 8.5 and 8.6](https://arxiv.org/pdf/2406.01731#page=62), at any fixed rate the interval density concentrates exponentially around $\rho$. In particular $M_n(x)/n\ge\sqrt{x}/7$ except with exponentially small probability at sufficiently small fixed $x$, since $\rho(\varphi(x))\ge\sqrt{\varphi(x)}/6$ by #16741 Lemma 9. Apply (1) with one seventh the desired tolerance. This proves the random proportion claim.

## 3. Dilating the interval by an integer factor

For integers $k\ge2$ and $0<\mu\le k\lambda$ I claim that
$$
 \rho(\mu)\le k\rho(\lambda). \tag{5}
$$
Use an interval of $k(n+1)-1$ sites, keeping only multiples of $k$. Starting fully active, first empty the intervening sites by forcing jumps until particles reach the kept set or a sink, leaving all kept sites untoppled. Forcing through a sleep by immediately waking the sleeper is acceptable. Exit from each finite gap is almost sure. Every kept site now has one or more active particles.

Whenever a particle jumps from a kept site, follow the excursion by forced jumps to its next hit of the kept set or a sink. It reaches a distinct coarse neighbour with probability $1/k$ by gambler's ruin. The rest return to their source. At a kept site with one particle accept each sleep instruction with probability $\mu/(k\lambda)$, independently, otherwise use a further acceptable instruction. Rejected sleeps may be followed by more sleeps. The odds of an accepted sleep before a successful departure are
$$
 \frac{(1-q)\mu/(k\lambda)}{q/k}=\mu.
$$
With multiple particles ignore all sleeps until a successful departure, since an unsuccessful excursion immediately restores the count. The direction conditional on departure is uniform. Independent unused instructions show that these coarse moves are exactly a legal stabilization at sleep rate $\mu$. The initial active surplus does not change the final law by Lemma 2 of #16741. The full procedure is acceptable and ends stable on the fine interval, so by least action the true fine stabilization loses at most as many particles. Taking expectations gives $E I_n(\mu)\le E I_{k(n+1)-1}(\lambda)$, proving (5).

## 4. Frequency via a bounded logarithmic increment

Set $f(x)=\rho(x)/\sqrt{x}$. Lemmas 4 and 9 of #16741 give $E M_n(x)\ge E I_n(\varphi(x))$ and $1/6\le f(x)\le e$ near zero. Thus, using the ratio limit,
$$
 \frac{b(x)}{\rho(x)}\ge (3/4-o(1))\frac{\rho(\varphi(x))}{\rho(x)} .
$$
All functions are measurable by finite-state approximation and limits. The increment $H(x)=\log(\rho(\varphi(x))/\rho(x))$ is bounded near zero, and (5) with $k=2$ gives the key upper bound $H\le\log2$. Its logarithmic mean near zero tends to $\tfrac12\log2$. Indeed $\log(\varphi(x)/x)\to\log2$, and the integral of $\log f(\varphi(x))-\log f(x)$ against $dx/x$ from $X$ to a fixed small endpoint stays bounded uniformly in $X$. Change variables by $\varphi$ and use $x\varphi'(x)/\varphi(x)=1+O(x)$, bounded $\log f$, and bounded logarithmic lengths of the two endpoint discrepancies.

Off $G_z$ one has $H(x)\le\log(4z/3)+o(1)$. On it one still has $H(x)\le\log2$. Bounding the logarithmic mean from above by these two contributions gives (2). In particular the conclusion uses the sharp limiting factor $3/4$ in the spine comparison and needs neither continuity nor regular variation of the interval density.

For the stochastic strengthening take a fixed small $\delta>0$ and use the measurable sufficient condition
$$
 (3/4-\delta)\rho(\varphi(x))>z\rho(x).
$$
Below some $x_\delta>0$ the tooth proportion is at most $1/4+\delta$ with exponentially high probability. The column coupling, the strict displayed margin and the two interval tail estimates imply $B_n/n>z I_n/n$ with exponentially high probability and even a fixed positive slack for each such $x$. Indeed choose a tolerance $\tau>0$ with $(3/4-\delta)(\rho(\varphi(x))-\tau)>z(\rho(x)+\tau)$, and union bound the separate marginal failures. No coupling of the actual comparison samples is needed. This also implies membership in $G_z$. The same mean argument with threshold $\log(z/(3/4-\delta))$ applies to this sufficient set. Take its union over a countable sequence $\delta\downarrow0$, each time restricted to $(0,x_\delta)$. Its lower logarithmic density is at least the supremum of the individual bounds, proving the strengthening.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
