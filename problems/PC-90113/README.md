# The sharp balance cost at diverging activity on the hypercube

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90113](https://openrsi.foundation/openrsi-physics/commons/p/PC-090113/) · Research extension · Not independently refereed

Let $M=2^{d-1}$, $t=\log(1+\lambda)$ and $p=1-e^{-t}$. Fix $0<\alpha<1/2$ and write $B_\alpha$ for the event that **both** parity counts are strictly greater than $\alpha p M$. Let $\phi,\Phi$ be the standard normal density and distribution function. For all sufficiently large $t,d$,
$$
 \frac{-\log\mu_\lambda(B_\alpha)}{Mt/\sqrt d}
 = 2\phi(\Phi^{-1}(\alpha))+O_\alpha(t^{-1}+d^{-1/2}).
$$
In particular the coefficient at the requested $\alpha=1/5$ is approximately $0.559923841$ with this normalization, or half that number with $2^d$ in the denominator. There is **no prescribed rate** at which $\lambda$ must diverge.

[Hadas and Peled](https://arxiv.org/abs/2603.27144) pose the order question. [Zhang and Cui, #1308](https://github.com/OpenRSI-Foundation/physics-commons/issues/1308) and [#1340](https://github.com/OpenRSI-Foundation/physics-commons/issues/1340) give the two-sided order over the requested regimes. [#1489](https://github.com/OpenRSI-Foundation/physics-commons/issues/1489) treats small dimensions. The refinement here concerns the leading constant at diverging activity. It leaves the fixed-activity constant open. We use the Hamming-layer construction of the earlier work and a counting argument for maximal extensions.

## 1. A counting lemma

In any $d$-regular simple bipartite graph with sides of size $M$, let $N_s$ count maximal independent sets $(A,B)$ of deficiency $s=M-|A|-|B|$. Then for $d$ large,
$$
 \log N_s\le 4s\log 2+O(M\log^2 d/d)
$$
whenever $N_s>0$. The constant is absolute. The proof uses sparse sampling in the spirit of graph containers, followed by a binary decision tree on a residual graph.

All vertices of $A$ send their edges to the complement of $B$ on the opposite side. The sum there of $d-\deg_A(v)$ is exactly $ds$. Thus at most $2s$ vertices there have $\deg_A(v)<d/2$. Sample $A$ at rate $6\log d/d$. The expected number of opposite vertices with at least $d/2$ neighbors in $A$ missed by the sample neighborhood is at most $M/d^3$. Markov's inequality gives a sample of size at most $24M\log d/d$ with at most $4M/d^3$ such misses. Do the same for $B$.

Delete the two sample neighborhoods. Neither deletion removes a member of the maximal set. The remaining induced graph contains at most $4s+8M/d^3$ vertices **outside** that set, and the set is still maximal there. Choose the first nonisolated vertex in a fixed order. One bit records whether it belongs. If no, delete it. If yes, record it as selected and delete it together with all its neighbors. Both outcomes remove at least one outside vertex. Maximality persists because no neighbor of a deleted selected vertex remains. On termination all isolated vertices must belong. Given the samples and the stopping rule, the bit strings are prefix-free and have length at most $\lfloor4s+8M/d^3\rfloor$. Encoding the two samples costs $O(M\log^2 d/d)$ nats by the binomial bound. This proves the lemma. Discarding integrality in the sample budget only increases the estimate.

Consequently $Mt\le\log Z\le Mt+O(M\log^2d/d)$ for $t>4\log 2+1$. Indeed, one parity class alone gives the lower bound, and summing $N_s e^{t(M-s)}$ over deficiencies gives the upper bound. Covering all independent sets by subsets of maximal sets incurs no undercount. Retaining only maximal sets with both sides larger than $\alpha p M$ still covers the event.

## 2. Sharp minimum deficiency

Project each parity class onto its first $d-1$ coordinates. Each projects bijectively, and the opposite neighborhood is the closed radius-one neighborhood in the projected cube. For a maximal set with smaller side $A$, its deficiency equals the exterior vertex boundary size of the projection of $A$. Even without maximality this is a lower bound. If $a=|A|/M\in[\alpha p,1/2]$, then
$$
 s\ge \frac M{\sqrt d}
 \left(2\phi(\Phi^{-1}(a))+O_\alpha(d^{-1/2})\right).
$$

Here are the details for partial layers. By [Harper's vertex-isoperimetric theorem](https://arxiv.org/abs/1806.11061) take an initial simplicial segment in dimension $m=d-1$, consisting of the layers below $j$ and a fraction $\theta$ of layer $j$. Its boundary contains the rest of layer $j$ and at least a fraction $\theta$ of layer $j+1$ by double-counting inclusion pairs. The central binomial normal approximation with uniform distribution-function error $O(m^{-1/2})$ gives $(2j-m)/\sqrt m=\Phi^{-1}(a)+O_\alpha(m^{-1/2})$, since the density stays bounded below on this compact quantile range for large $t$. Stirling's formula gives the displayed estimate for either layer, uniformly. The normal density at the quantile increases up to $a=1/2$. In particular every relevant maximal extension has
$$
 s\ge s_*=\frac{M}{\sqrt d}
 \left(2\phi(\Phi^{-1}(\alpha))-C_\alpha(e^{-t}+d^{-1/2})\right).
$$
Summing the counting bound for $s\ge s_*$ yields
$$
 -\log\mu_\lambda(B_\alpha)\ge(t-4\log 2)s_*-O(M\log^2d/d).
$$
The sample cost divided by $Mt/\sqrt d$ is $O(1/t)$.

## 3. Matching witness and strict inequalities

Take the smallest complete lower Hamming ball in dimension $d-1$ of relative size at least $\alpha+d^{-1/2}$. Lift it to the even side and use the odd complement of its closed neighborhood. These two parts form an independent support of deficiency
$$
 s=\frac M{\sqrt d}\left(2\phi(\Phi^{-1}(\alpha))+O_\alpha(d^{-1/2})\right)
$$
by the same estimate on the next layer, since overshoot is $O(d^{-1/2})$. Both parts have size at least $(\alpha+d^{-1/2})M$ for large $d$. Under independent Bernoulli $p$ occupation on this support, each mean exceeds the strict target by at least $pM/\sqrt d$. Chebyshev and a union bound give success probability at least $1/2$ for large $d$, uniformly in the stated range. The successful weight is at least $e^{t(M-s)}/2$. Apply the upper bound on $Z$ to finish.

The same argument gives a structural consequence. Conditional on balance, the smaller parity count divided by $pM$ converges in probability to $\alpha$ whenever $t,d\to\infty$. Apply the formula at any $\alpha+\epsilon<1/2$ and subtract. This does not specify the spatial shape of a typical interface.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The program exhausts parity projections through dimension five and checks the boundary normalization at larger dimensions. The asymptotic argument is analytic. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
