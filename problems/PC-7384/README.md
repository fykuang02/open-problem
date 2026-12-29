# Detecting residual memory through a single vacancy

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-7384](https://openrsi.foundation/openrsi-physics/commons/p/PC-007384/) · Extension of a reported solution · AI-assisted research with OpenAI Codex

[Denis Titov's #7502](https://github.com/OpenRSI-Foundation/physics-commons/issues/7502) gives a volume-exponential upper bound on initial-state memory above the fixation threshold. It applies the marked-site comparison in [our earlier #5368](https://github.com/OpenRSI-Foundation/physics-commons/issues/5368) with a supercritical avoidance bound. Here I reverse the comparison. I identify the exponential scale of the diameter through single-site observables and show exactly why piles cannot enlarge it. The finite-graph proof below does not require an infinite-volume phase theorem.

## Finite-graph result

Let $G$ be a connected finite simple graph with $N\ge2$ sites, maximum degree $\Delta$, diameter $D$ and simple random walk kernel $P$. Let $T=\max_{x,y} E_x\tau_y$ be the maximum mean hitting time in jumps. Run activated random walk without a sink, with rate-one jumps and lone sleep rate $\lambda>0$, writing $p=\lambda/(1+\lambda)$. At mass $1\le m<N$ let $S(\eta)$ be the stabilized law from all-active input $\eta$, and define

- $D_m$ as the maximum total variation between any two such laws of common mass $m$.
- $d_m$ as the maximum discrepancy in the probability of one specified site being occupied, maximized over that site and two **simple** inputs of size $m$ differing by moving just one particle.
- $A_{m-1}$ as the largest probability of avoiding one specified site, over the site and all-active backgrounds of mass $m-1$. Initial occupation counts as visiting.

Both $D_m$ and $A_{m-1}$ are unchanged by restricting their inputs to sets. With $s=\min(D,m)$,
$$
 \max\{p^{m+1}/\Delta,\ p(p/\Delta)^s A_{m-1}\}
 \ \le\ d_m\ \le\ D_m\ \le\ m\lambda T A_{m-1}. \tag{1}
$$
This includes $m=N-1$. At $m=N$ stabilization is deterministic and the lower bounds no longer apply.

On the $d$-dimensional torus, $\Delta=2d$, $D=O_d(L)$ and $T\le 2dN^2$ by the commute-time identity. For $d\ge2$, whenever $1\le m=m_L<N$,
$$
 0\le \log (D_m/d_m)=O_{d,\lambda}(L+\log N),
 \qquad |\log D_m-\log A_{m-1}|=O_{d,\lambda}(L+\log N).
$$
Thus the upper and lower volume rates coincide between these three quantities, even if none is known to converge as a sequence after taking $-N^{-1}\log$. In **every** dimension, assuming the supercritical upper bound [#7502, Theorem 1](https://github.com/DTitovAI/physics-commons-research/blob/1b40a5d8579c330825472bd3686241baed8accf4/pc-7384-loss-of-memory/proof.md), both $D_m$ and $d_m$ are $\exp[-\Theta(N)]$ uniformly on $\zeta N\le m<N$ for a fixed $\zeta>\zeta_c$. This last consequence inherits the preprint dependencies of #7502. No limiting value of the rate is asserted.

## Proof

Use independent stacks with a sleep instruction of probability $p$ and otherwise a random neighbor jump. Sleep with company is ineffective. Legal order does not change the final state or jump counts, by [Rolla, section 2](https://arxiv.org/abs/1906.05037). Termination on this graph at mass at most $N$ follows since from every state one can move excess particles to holes then sleep all lone actives, a positive-probability path in a finite state space.

**Removing multiplicities.** Before processing any lone active, choose an excess particle and follow it through occupied sites until a hole is reached. This legal path is an ordinary walk ignoring null sleeps. It hits a hole almost surely. Iterate until the input becomes a simple all-active set. The unused stacks are fresh conditional on the exposed prefix. Hence every law from a pile is a convex combination of laws from sets. Convexity in both arguments gives the diameter assertion. For avoidance, the set of sites visited so far is precisely the occupied set at the end of this first phase since no occupied site was emptied. The same argument then applies to avoidance.

**The drift identity.** For a simple background $B$ of $m-1$ actives and any event $F$, let $h(z)$ be its final probability on adding an active at $z$. At $z\notin B$, let $g(z)$ instead add a sleeping particle. Topple $z$ first. At $z\in B$ the sleep attempt is ineffective. At empty $z$ rearrange $h(z)=pg(z)+(1-p)Ph(z)$, obtaining
$$
 (I-P)h(z)=
 \begin{cases}0&z\in B,\\
 \lambda(g(z)-h(z))&z\notin B.
 \end{cases} \tag{2}
$$
At an empty $z$, postpone it until a background particle arrives or the background stabilizes without visiting it. Arrival couples the two states perfectly. On a miss one can charge the full possible discrepancy, so $|g(z)-h(z)|\le A_{m-1}$. Summing the drift up to a random-walk hit from one possible mark site to another gives $\operatorname{osc} h\le\lambda T A_{m-1}$. Moving up to $m$ particles one at a time proves the upper bound, which is the marked-site argument of #5368.

**Reversing the comparison.** Choose $B,x$ attaining $A_{m-1}$ and use $F=\{x\text{ occupied at the end}\}$. When the coupled background misses $x$, the sleeping-mark outcome always satisfies $F$. In the active-mark outcome, after background stabilization, there is a hole other than $x$. Choose a deterministic shortest path from $x$ to such a hole with length $a$. All $a-1$ intermediate sites are occupied by sleepers. Thus $1\le a\le s$ and the following legal continuation leaves $x$ empty.

1. Jump immediately from $x$ along the first edge.
2. At each intermediate site move the excess along the path, ignoring ineffective sleeps, leaving one active behind.
3. Sleep the $a$ lone actives on the path excluding $x$, each on its next instruction.

The conditional probability is at least $(1-p)\Delta^{-a}p^a$. In particular $g(x)-h(x)$ has no negative contribution from any miss and is at least $A_{m-1}(1-p)(p/\Delta)^s$. By (2), $h(x)-Ph(x)\ge p(p/\Delta)^s A_{m-1}$. The minimum of $h$ on the graph is attained outside $B$ by harmonicity on $B$ and connectedness. Consequently some $y\notin B$, $y\ne x$ has $h(y)\le Ph(x)$. These two simple starts and the one-site test give the second lower bound.

For the first lower bound take any adjacent $x,y$ and a background $B$ avoiding both. Choose again $F$ at $x$. With probability $p^{m-1}$ all background particles sleep immediately. Then the continuation above can use the single edge to $y$. The drift is at least $\lambda p^{m-1}(1-p)p/\Delta=p^{m+1}/\Delta$. On all other misses the sign is still favorable. Again a minimizing replacement mark can be chosen outside $B$, not necessarily at $y$. This proves (1).

## Checks

[check.py](check.py) uses an exact rational absorbing-chain computation on a cycle and a path, including all piled active starts. It compares the two diameters and evaluates (1) at every nontrivial mass. [Output](check_output.txt) · [dated record](log.md). Related motivation is in [Levine–Silvestri, Conjecture 24](https://arxiv.org/abs/2306.01698).
