# PC-11505 · Two-sided bounds on physical-time ageing in directed ARW

**Partial answer to [the waiting-time question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011505/).** Write $p=\lambda/(1+\lambda)\in(0,1)$ and start with independent Poisson counts of mean $p$, all awake. Jumps are strictly rightward, at rate one when active. Let $J(t)$ count arrivals at 0 from $-1$ by physical time $t$ and $H_t(x)=\mathbb P(J((1+x)t)=J(t))$. I get, for every fixed $x>0$,
$$
 0<\frac{2}{\pi}\arctan\sqrt{\frac{2p(1-p)}{p(2-p)[32(1+x)-1]}}
 \ \le\ \liminf_{t\to\infty}H_t(x)
 \ \le\ \limsup_{t\to\infty}H_t(x)<1. \tag{1}
$$
The arrival epochs $T_i$ are of order $i^2$ in probability. A gap of order $i^2$ among the first $i$ gaps has probability bounded away from zero. I do not establish convergence of $H_t$ or a limiting law at a prescribed gap index.

The time variable matters here. [Cabezas and Rolla](https://arxiv.org/pdf/2008.05783) treat progressive releases with full stabilization between releases and identify a coalescing flow. [Theorem 7 of the criticality paper](https://arxiv.org/pdf/1307.4450#page=11) treats physical time for the particle-hole case. For the simultaneous finite-rate system posed by [Dickman, Rolla and Sidoravicius](https://arxiv.org/abs/0910.2725), we compare finite spatial stabilizations and real time with **two different couplings**. The constants in (1) are conservative.

## 1. Truncating the physical system

Let $J_m$ start with the same particles on $[-m,-1]$ and none to their left. A departure from $-1$ is counted and removed. For $m\ge8t$, there is a coupling with
$$
 \mathbb P\{J_m(s)\ne J(s)\text{ for some }0\le s\le t\}
 \le p\sum_{r\ge m+1}\frac{(2t)^r}{r!}. \tag{2}
$$

To prove this first compare two finite truncations. Use common rate-one jump clocks at each positive integer level at a site. A ring at level $j$ moves a particle if the active count is at least $j$. Use one common rate-$\lambda$ sleep clock per site whenever the state is one active particle. This is the correct count dynamics. Let $B_z(s)$ count rings through edge $(z,z+1)$ by $s$ causing a jump in only one copy. Put $I_z$ equal to the initial absolute count difference.

At a site, the current absolute difference in **total** counts is bounded by $I_z+B_{z-1}(s)$. In fact matched arrivals and departures preserve the signed difference. Unmatched departures decrease its absolute value if nonzero, since the larger population is then at least as active as the smaller one. Starting at equality an unmatched departure can create a difference of one only if an earlier discrepancy has already affected the site. If $I_z+B_{z-1}=0$ the copies are identical there. These facts give the bound by induction at event times. The absolute difference in active counts is therefore at most $2(I_z+B_{z-1})$, since each site has at most one sleeper. This bounds the instantaneous rate of unmatched departures. Iterating the integrated inequality for $\mathbb E B_z$ from the leftmost site to $-1$ proves (2), since each omitted initial site has mean $p$. The series decays exponentially in $m$ for $m\ge8t$ by the factorial bound. This also constructs the local limit on compact time intervals, applying the same reasoning to every fixed edge and summing the errors along increasing cutoffs.

## 2. A second coupling for the finite interval

Write $Q_m=J_m(\infty)$. Use common stacks of independent instructions, one stack per site, with probability $p$ of a sleep attempt and otherwise a jump. Ring level clocks at rate $1+\lambda$ and consume the next instruction when a level is active. A sleep attempt with more than one occupant has no effect. This gives exactly the physical rates. For $n\le m$ the longer initial interval consumes at least as many instructions at every site at every time, hence
$$
 J_n(s)\le J_m(s)\le Q_m .
$$
Indeed at a potential first overtaking the two instruction counts at that site must be equal. Upstream jumps in the longer system are at least as numerous by the stack prefix order. With equal local instruction counts, a larger total input gives a larger population, hence at least as many active particles. At equal total input the local states coincide. To see the latter, the mass is fixed by input minus consumed jumps. If the final mass is one, a last sleep instruction must leave it asleep, since a legal instruction cannot act on an empty site and later arrivals would give mass at least two. A last jump or an unused stack leaves a singleton awake. Thus every ring consumed by the shorter copy at a tie is also consumed by the longer one. This argument orders instruction counts, without requiring the instantaneous occupations to be ordered.

The smaller process finishes with high probability if $n=\lfloor t/4\rfloor$. To see this in its marginal law, regard each activation or arrival as starting an active episode. Its lifetime is bounded by a fresh exponential of rate one for its next jump, because a successful sleep ends the episode sooner. A jump can start at most two episodes at the next site, one for the arriving particle and one for a newly awakened sleeper. A sleeper reactivated later starts a new episode attributed to the waking jump. Dominate the resulting trees by binary trees with independent potential exponential lifetimes assigned at birth, using independent jump clocks and ignoring unsuccessful sleep attempts. There are at most $n$ levels. A union bound over paths extended to level $n$ and an exponential moment at $1/2$ give
$$
 \mathbb P(J_n(t)\ne Q_n)\le pn\,4^n e^{-t/2}. \tag{3}
$$
In particular the finite intervals stabilize almost surely. This estimate concerns only one marginal and so applies in the stack coupling too.

## 3. Coalescence and the lower bound in (1)

At a site with total input $u>0$, counting its initial particles, the first $u-1$ jumps must occur eventually. The output is $u-B(u)$, where $B(u)$ is the indicator that the first instruction following these jumps is sleep. For $u=1$ inspect the first instruction. For zero input the output is zero. Indeed an earlier sleep before all arrivals is undone by the next arrival. In one stack the $B(u)$ for distinct positive $u$ are independent Bernoulli variables, by the independent runs before successive jumps. This is the spatial queue description underlying the stabilized flow in [Cabezas and Rolla, pp. 7–8](https://arxiv.org/pdf/2008.05783#page=7).

For a single truncation the queue therefore starts at zero and iterates $q\mapsto(q+\eta-B)_+$ with fresh independent Poisson and Bernoulli variables of mean $p$. By reversing the increments, $Q_m$ has the law of a maximum up to step $m$ of a centered walk of variance per step $\sigma^2=p(2-p)$. Consequently
$$
 Q_m/\sqrt m\ \Rightarrow\ \sigma |Z|,\qquad
 \mathbb E Q_m^2\le 4\sigma^2 m, \tag{4}
$$
by the invariance principle with Brownian reflection and the martingale maximal inequality. Here $Z$ is standard normal.

For $m>n$ run the two queues on their common last $n$ sites. Their entering gap has law $Q_{m-n}$ independent of these sites. While the gap is positive, the two cuts in the stack are different. If both inputs are positive the gap changes by the difference of independent Bernoulli variables. If the smaller input is zero the gap can only be smaller than the update using an extra independent Bernoulli in place of its missing indicator. At zero the two queues stay together. Thus the gap is dominated by a lazy symmetric walk from $Q_{m-n}$ absorbed at zero, of step variance $2p(1-p)$. The coupling uses fresh Bernoulli pairs while the actual gap is positive and can be continued independently after meeting.

The probability of equality of the outputs is at least the probability that the maximum of an independent such *unabsorbed* walk from zero in $n$ steps reaches $Q_{m-n}$. For $n=\lfloor t/4\rfloor$, $m=\lceil8(1+x)t\rceil$, (4) and the same maximum limit for the lazy walk give the lower limit
$$
 \mathbb P\!\left(\sqrt{2p(1-p)}\,|Z_1|
 \ge \sigma\sqrt{32(1+x)-1}\,|Z_2|\right)
$$
with independent standard normals. This is the arctangent in (1) by polar symmetry. If $Q_n=Q_m$ and $J_n(t)=Q_n$, the stack comparison enforces no arrivals in the larger truncation throughout the window. Subtract (3), and then (2) at the **end** of the window to transfer its probability to physical time on the full line.

## 4. Why the waiting probability stays below one

We first need $\mathbb E J(t)^2\le40t$ for large $t$. Use (2) with $m=\lceil8t\rceil$ and (4). The rare discrepancy costs $o(1)$ by Cauchy–Schwarz, since the fourth moment of $J(t)$ is $O(1+t^4)$. Indeed label the particles and give each an independent rate-one Poisson jump clock in active time. From $-j$ a particle must have at least $j$ potential jumps by $t$ to contribute, and can contribute only once. Independent thinning of the initial counts gives a Poisson upper bound of mean $p\sum_{j\ge1}\mathbb P(\operatorname{Pois}(t)\ge j)=pt$. This bound on the marginal holds first for truncations and then in the limit. In particular $\mathbb E J(t)\le7\sqrt t$ for large $t$.

The second ingredient is a fixed-time sleeper bound. Condition on the **whole initial field** and expose sites from left to right on any finite interval, including the incoming stream from its left. Given all upstream histories, a site has probability at most $p$ to be asleep at time $t$. If there is no input this is immediate. Otherwise just after the last arrival up to $t$ it has only active particles, also true at time zero if only the initial population contributes. From that instant until $t$ there are no more arrivals. Once down to one active particle its chance to sleep before departure is $p$, and requiring sleep by $t$ only reduces it. This argument uses strict directionality so the incoming stream is independent of the local clocks. By sequential conditional coupling, the sleeper indicators on any such interval can be dominated by iid Bernoulli $B_z$ of parameter $p$ independent of the initial field. For example use fresh uniforms to sample the conditional sleeper indicator and then complete the local history from its conditional law. This domination concerns a single time only.

Write $D(t)$ for the expected number active per site. Conservation in $[-l,-1]$, discarding nonnegative incoming flux, gives
$$
 \mathbb E J(t)+lD(t)\ \ge\
 \mathbb E\left(\sum_{z=-l}^{-1}(\eta_z(0)-B_z)\right)_+
 \ \ge\ a\sqrt l,\qquad a=\sigma/(2\sqrt{2\pi}),
$$
for all sufficiently large $l$, by the central limit theorem and bounded normalized second moments. Take $l=\lceil(14/a)^2t\rceil$. The current upper bound forces $D(t)\ge a^2/(30\sqrt t)$ for all sufficiently large $t$. The predictable intensity at edge $(-1,0)$ is its active count, so
$$
 \mathbb E[J((1+x)t)-J(t)]\ge
 \frac{a^2}{15}(\sqrt{1+x}-1)\sqrt t.
$$
The second moment of this nonnegative increment is at most $40(1+x)t$. Cauchy–Schwarz now bounds $1-H_t(x)$ below by $a^4(\sqrt{1+x}-1)^2/[9000(1+x)]$, proving (1).

## 5. Implications for arrival epochs

Equations (2)–(4) bound the law of $J(t)/\sqrt t$ from below and above, up to vanishing probability errors, by stabilized counts at lengths $\lfloor t/4\rfloor$ and $\lceil8t\rceil$ divided by $\sqrt t$. In particular both $T_i/i^2$ and its reciprocal are tight as $i\to\infty$, using $\{T_i>t\}=\{J(t)<i\}$ and absence of an atom at zero in (4).

Set $T_0=0$. Take $x=1$, $t=\delta i^2$ with $\delta>0$ small enough that $40\delta$ is below half the positive lower bound in (1). The probability of $J(t)\ge i$ is at most $40\delta$. Thus with probability bounded away from zero a gap among the first $i$ covers the entire interval $[t,2t]$ and has length at least $\delta i^2$. The maximum is also bounded above by $T_i$. These statements about extrema leave the marginal law of $T_i-T_{i-1}$ unresolved.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` using the standard library. The exact checks compare the gap distributions under prescribed integer inputs and the auxiliary walk. A separate finite physical-time experiment checks instruction order and terminal flow on common stacks. Neither estimates a limiting ageing function.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
