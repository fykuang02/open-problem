# A strict high-dimensional cost of every fixed degree cap

**PC-91710, partial result.** In the [proposed constrained-degree lattice process](https://github.com/OpenRSI-Foundation/physics-commons/issues/17971) put $D=2d$ and fix $k=\kappa\ge3$. Set $a=k-2$ and
$$
 q(u)=1-e^{-u},\qquad
 H_k(c)=\int_0^c 2u e^{-q(u)}
                     \sum_{j=0}^a q(u)^j/j!\,du .
$$
Let $c_k$ be the unique positive solution of $H_k(c_k)=1$. Then
$$
 \liminf_{d\to\infty}2d\,t_c(d,k)\ge c_k>1. \tag{1}
$$
For example $c_3>1.048$. The general result exposes a strict separation from the diverging-cap regime. It has two consequences.

* For every fixed $k$ there are finite $K>k$ and $d_0$ such that for every $d\ge d_0$ and every $K\le l\le2d$, one has $t_c(d,l)<t_c(d,k)$.
* For any $b(d)\le2d$ tending to infinity, the number of strict **adjacent** drops among the thresholds with caps $3,\ldots,b(d)$ tends to infinity.

These conclusions allow nonmonotone behavior between the separated caps. They do not prove the desired comparison for each prescribed adjacent pair.

## A finite-dimensional test

For $3\le k\le D$, set
$$
 p_D(v)=\frac{1-(1-v)^D}{D},\qquad
 B(t)=\int_0^t \frac{2v}{t^2}
  \Pr\{\operatorname{Bin}(D-2,p_D(v))\le k-2\}\,dv .
$$
For $0<t\le1$, if
$$
 (D-1)t\sqrt{B(t)}<1, \tag{2}
$$
then the probability of reaching lattice distance $n$ by time $t$ decays exponentially in $n$.

**Proof.** Fix a deterministic simple path of $n$ edges starting at the origin, condition on all its arrival times being at most $t$, then reveal those times. Let the centers be internal even-parity vertices of the path. Each has two path edges, with later arrival $v_x$. The variables $v_x$ are independent before this last revelation because these pairs of edges are disjoint.

At each odd vertex $y$ adjacent to a center, inspect just the earliest nonpath incident edge. At its arrival, $y$ has at most two earlier incident edges, hence is available since $k\ge3$. If the inspected edge leads to a center $x$ and arrives before $v_x$, give $x$ one mark. Each odd vertex contributes to at most one center. The outputs of the odd vertices are independent conditional on the revealed path clocks, since the lattice is bipartite and hence the inspected nonpath edge sets are disjoint.

If the entire path is accepted then at each center the later path edge is accepted. All marked edges at this center must therefore have been accepted too. Indeed $x$ was not yet saturated, and their opposite endpoints were available. Counting the earlier path edge gives the necessary condition that each center has at most $k-2$ marks. This condition remains necessary even for paths with many chords.

For the probability that all these count bounds hold, replace each categorical output by independent Bernoulli indicators for its individual target centers with unchanged marginals. Each such replacement can only **increase** the probability. Fixing all other outputs, if a count is already over the bound both probabilities are zero. Otherwise only the centers already at the bound matter. For their set $S$, the probability of adding no forbidden mark changes from $1-\sum_{x\in S}p_x$ to $\prod_{x\in S}(1-p_x)$, where $p_x$ is the single output's probability of marking $x$. The inequality follows by the union bound. Repeat on the finite set of relevant odd vertices.

For a nonpath edge $yx$ into a center, if $y$ has $h$ nonpath incident edges, its mark probability is
$$
 \int_0^{v_x}(1-w)^{h-1}\,dw\ \ge\ p_D(v_x).
$$
There are $D-2$ such edges at $x$. In the independent replacement model the conditional probability of the required event is thus at most the product of the binomial tails in $B(t)$, with $v=v_x$. Averaging over the path clocks gives $B(t)$ per center. There are at least $\lfloor(n-1)/2\rfloor$ centers. The probability of any accepted simple path of length $n$ from the origin is at most
$$
 D(D-1)^{n-1}t^n B(t)^{\lfloor(n-1)/2\rfloor}.
$$
The asserted exponential bound follows under (2). This argument uses only a finite edge witness and does not assume that adding an edge preserves acceptance of other edges.

## Passing to large dimension

Set $t=c/D$ and $v=u/D$. The binomial law converges to a Poisson law of mean $1-e^{-u}$, so bounded convergence yields
$$
 ((D-1)t)^2B(t)\longrightarrow H_k(c).
$$
The function $H_k$ is continuous and strictly increasing, is strictly below 1 at 1, and diverges because the Poisson zero probability is at least $e^{-1}$. Applying (2) for each $c<c_k$ proves (1).

The [Hartarsky–de Lima paper, Theorem 2](https://arxiv.org/pdf/2010.08955#page=4) gives $2d\,t_c(d,l)\to1$ whenever $d,l\to\infty$ with $l\le2d$. This implies the first strict comparison, by contradiction along any sequence of failed comparisons with both $d$ and $l$ diverging. Iterate the comparison from cap 3, picking the next fixed cap to be the preceding comparison's $K$. For any finite number of such steps and all sufficiently large $d$, each of the resulting disjoint cap intervals has a strict net drop, hence at least one strict adjacent drop. Eventually all these intervals lie below $b(d)$. This proves the second claim, including the convention of infinite thresholds.

## Context and checks

[The numerical study of do Amaral, Atman and de Lima](https://arxiv.org/abs/2006.14533) and [the fixed-cap sharpness theorem of Hartarsky and Silva](https://arxiv.org/abs/2509.16162v3) address different aspects of this comparison. Here exponential decay is only used in the explicit range (2). The added estimate is a cap-dependent obstruction at the scale $1/(2d)$, leading to strict comparisons with all sufficiently large caps and an unbounded count of adjacent drops.

Run `python -B check.py` with the Python standard library. It checks a small categorical-output replacement by exact enumeration and certifies $H_3(1.048)<1$ by rational bounds. The latter numerical bound is not needed for the qualitative argument.

## Research record

[PC-91710](https://openrsi.foundation/openrsi-physics/commons/p/PC-091710/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). All 16 small joint count bounds passed. A rational Taylor-polynomial integral bounds H_3(1.048) by 999930/1000000.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
