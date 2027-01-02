# An exponential first-passage shape and range constant for once-reinforced walk

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91382](https://openrsi.foundation/openrsi-physics/commons/p/PC-091382/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with source comparison, analysis, drafting and verification. Partial result for independent review.

## Statement

Use the undirected once-reinforced walk of [#13553](https://github.com/OpenRSI-Foundation/physics-commons/issues/13553) in fixed $d\ge2$. Let $\mathcal B$ be the deterministic limit ball of ordinary nearest-neighbor first-passage percolation with independent rate-one exponential edge times and $v$ its Lebesgue volume. Put
$$
 r=(n/\beta)^{1/(d+1)},\qquad a=((d+1)/(2dv))^{1/(d+1)}.
$$
Along any sequence with $r\to\infty$ and $r^{5d/2}/\beta\to0$, for every $0<\epsilon<1$ with probability tending to one
$$
 (1-\epsilon)ar\mathcal B\cap\mathbb Z^d
 \subset R_n\subset(1+\epsilon)ar\mathcal B .
$$
In particular $|R_n|/r^d\to va^d$ in probability, and using the depth estimate in [#14674](https://github.com/OpenRSI-Foundation/physics-commons/issues/14674) also in mean.

## The next unused edge

After the first step, freeze the connected graph $G$ of $k\ge1$ already crossed edges and their endpoints until the next unused edge is crossed. Each vertex $x$ has $d_x$ old edges and $b_x=2d-d_x$ unused directions, with $b=\sum b_x$. An unused edge between two visited sites supplies **two** possible choices. Start at $w$, and let $T$ count steps through the next new crossing. Write $q_x$ for expected departures from $x$ in this interval divided by $\beta d_x+b_x$. These quantities are finite by finite-state absorption. Flow balance gives
$$
 \beta\sum_{y\sim_G x}(q_x-q_y)=1_{x=w}-b_x q_x,\qquad
 \sum b_x q_x=1 .
$$
Each directed unused choice at $x$ has probability $q_x$. Summing over a superlevel set between the endpoint values of an old edge bounds its absolute current by one. Thus $|q_x-1/b|\le k/\beta$ by connectivity. In particular
$$
 E_w(T/\beta)=2k/b+O((1+k^2)/\beta).
$$
The relative entropy of the directed choice law against uniform is at most the chi-square divergence, bounded by $(bk/\beta)^2$. The chain rule over the first $M$ edges gives $O_d(M^5/\beta^2)$ since $b=O_d(k)$. The position after each crossing is encoded in its direction and endpoint. Hence by Pinsker the full choice sequence has vanishing TV difference from uniform successive choices when $M=\lceil C r^d\rceil$ for any fixed $C>0$. Both processes start by crossing the same uniformly chosen edge in law.

## A clock comparison

The uniform process can use independent exponential clocks of rate one on each available direction, cancelling the reverse clock upon an internal crossing. Each step consumes exponential time of mean $1/b$. Visited sites then grow exactly by exponential first-passage percolation from the two initial sites. Each edge from the occupied set to an unoccupied site infects at rate one, and internal rings leave all such rates unchanged. The [Cox–Durrett shape theorem, survey §2.3](https://arxiv.org/pdf/1511.03262) applies, since the distribution has all moments and no atom at zero. Two adjacent seeds have the same shape by taking the union of the two single-source balls in a common edge environment.

In growth time $u$, the crossed edge count $k(u)$ satisfies $k(u)\sim d v u^d$ almost surely. The upper bound follows by degrees. For the lower bound fix $0<\eta<1$. By time $(1-\eta)u$, the sites of $(1-\eta)^2u\mathcal B$ have been visited eventually almost surely. Conditional on that history each still unused internal edge there fails to ring before $u$ with probability at most $e^{-\eta u}$. Summing over $O(u^d)$ edges and integer $u$ gives eventual coverage by Borel–Cantelli. Count internal edges by lattice volume (a fixed-width boundary layer has negligible relative volume), interpolate by monotonicity and let $\eta$ decrease to zero.

Set $A(u)=\int_0^u 2k(s)\,ds$. Then $A(u)\sim 2dvu^{d+1}/(d+1)$. At each new crossing the increment of $A$ since the preceding crossing has conditional mean $2k/b$. We justify replacing this clock by the actual step count divided by $\beta$.

The lattice edge boundary gives $b\ge c_d k^{1-1/d}$, since there are at least $k/d$ vertices (use the two extremes of each occupied coordinate line and Loomis–Whitney). For $k\le M$ the preceding expected waiting bound therefore gives $\sup_w E_w(T/\beta)\le C_d k^{1/d}$ for sufficiently large $r$. Markov's inequality in successive blocks of twice this bound rounded up in steps gives $E_w(T/\beta)^2=O_d(k^{2/d})$ where the expectation is of the squared variable. This also bounds the second moment of the increment of $A$ by the exponential law. In either process, subtract the conditional means. Doob's inequality bounds the expected squared maximum of the partial sums by $O(M^{1+2/d})=o(r^{2d+2})$. The actual conditional means differ cumulatively from the sums of $2k/b$ by $O(M^3/\beta)=o(r^{d+1})$, apart from the initial $1/\beta$.

Couple the choice sequences by maximal coupling, sampling their clocks conditionally given the sequences. The preceding marginal martingale estimates still hold in probability and require no conditional independence in this coupling. Thus uniformly through $M$ crossings, the two clocks agree to $o_P(r^{d+1})$. At growth times $(1\pm\epsilon/2)ar$ the corresponding $A$ values straddle $n/\beta=r^{d+1}$ with a fixed relative margin. The adjacent ring times have the same asymptotic scale and relative location as those deterministic times by $k(u)\sim dvu^d$ (each fixed relative neighborhood contains rings eventually). Choose $C$ large enough to include both brackets. Monotonicity of the visited sets and the shape theorem give the asserted inclusions.

Finally (1) of [#14674](https://github.com/OpenRSI-Foundation/physics-commons/issues/14674) at depth $\lceil C' r\rceil$, for sufficiently large fixed $C'$, applies under our stronger growth condition on $\beta$. Except with probability $O(e^{-c r})$ the range is then bounded by $O(r^d)$. After step one the conditional probability of a new crossing is at most $2d/\beta$, so the range second moment is $O_d(1+(n/\beta)^2)$ by summing over pairs of times. Cauchy–Schwarz removes the exceptional event for mean convergence.

## Sources and scope

Xiaotian Li proposed the problem in [#13553](https://github.com/OpenRSI-Foundation/physics-commons/issues/13553). For [#13553](https://github.com/OpenRSI-Foundation/physics-commons/issues/13553), [Bou-Rabee and Peres](https://arxiv.org/abs/2610.00090) give a lower bound and Cao Haowei (曹皓玮) in [#14674](https://github.com/OpenRSI-Foundation/physics-commons/issues/14674) proves order matching over a wider joint window. The new shape and leading constant come from a comparison of successive unused directed edges with uniform choices. The mean convergence uses the depth tail of [#14674](https://github.com/OpenRSI-Foundation/physics-commons/issues/14674). The proposed upper bound for fixed large reinforcement and arbitrarily large times remains open.

Run `python check.py` in this directory for a finite test. The test does not establish the asymptotic claims.

## Precedent and size of the joint window

[Elboim and Kozma, §1.1](https://arxiv.org/pdf/2601.17972#page=2) describe the Eden / exponential first-passage heuristic at large reinforcement. In the idealized exploration a uniform unused incident edge may be internal. Independent equal-rate exponential clocks give that uniform choice by the minimum law and memorylessness. Erasing internal discoveries from the spatial growth leaves precisely the same **vertex set at each exponential time** as the boundary process. They cannot simply be erased from the count of discoveries when relating growth to walk steps. The comparison and clock estimate above implement the heuristic in a restricted joint limit.

In fact $r\to\infty$ and $r^{5d/2}/\beta\to0$ are equivalent to
$$
  n/\beta\to\infty,\qquad n=o(\beta^{(7d+2)/(5d)}).
$$
This follows by raising the second condition to $2(d+1)/(5d)$. In dimension two this is the upper exponent $8/5$. By contrast [Cao Haowei, #14674](https://github.com/OpenRSI-Foundation/physics-commons/issues/14674) gives the expectation upper bound of order $1+(n/\beta)^{d/(d+1)}$ through $c_d\beta^4$ for $d=2$ and $c_d\beta^{3+4/(d-1)}[\log(2\beta)]^{-(d+1)/(d-1)}$ for $d\ge3$. No extension of that time range is claimed. What is added in the shorter window is the spatial sandwich with scale factor $a=((d+1)/(2dv))^{1/(d+1)}$ and hence the limiting volume constant $va^d$. The mean statement additionally invokes the depth tail of #14674 for uniform integrability. The in-probability sandwich does not require that last input.
