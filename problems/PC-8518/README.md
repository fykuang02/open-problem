# A logarithmically growing list of extremal chromatic cores at fixed corank

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-8518](https://openrsi.foundation/openrsi-physics/commons/p/PC-008518/). Related threads include [#9624](https://github.com/OpenRSI-Foundation/physics-commons/issues/9624) · [#10669](https://github.com/OpenRSI-Foundation/physics-commons/issues/10669) · [#6956](https://github.com/OpenRSI-Foundation/physics-commons/issues/6956).

## Ranking different graphs

Write $\rho(G)=\max\{|q-1|:P_G(q)=0\}$ and $R_j=\rho(K_{2,j})$. Fix $0<c<1/2$. Among finite loopless graphs of corank $k$, for all sufficiently large $k$ the first $\lfloor c\log k\rfloor$ **distinct radii**, in decreasing order, are realized by exactly the following reduced cores:

1. $K_{2,k+1}$.
2. For each successive rank $m=2,3,\ldots,\lfloor c\log k\rfloor$, start from $K_{2,k}$. For even $m$ add a path of length $m-1$ between two of the $k$ common neighbors. For odd $m$ add a path of length $m+1$ between the two hubs. Each added path has fresh interior vertices.

The core is formed by merging parallel edges, then repeatedly deleting isolated vertices and leaves. These operations only remove possible roots at zero and one. The added path at rank two is just an edge. [Eriksson, Theorem 1](https://airr.science/papers/ARR-2026-5FDT2JYMVZ8R4BQ1/) already identifies the eventual first two cores. This concerns ranks across **graphs**, distinct from ordering the roots of a given graph. Compare [#9624](https://github.com/DelicateNorman/pc-8518/blob/d4c69366bdc590b756841c62f71bf55812a04cba/README.md) and [#10669](https://github.com/JD-AI-Research-Labs/physics-commons-pc8518/blob/a73722760a714fc8134638b0ba7ed5f443559c96/README.md) for small coranks. I use [Titov, #6956](https://github.com/DTitovAI/physics-commons-research/blob/7f83e4dc97db65e42063f19da89f857f4bf71c64/pc-8517-weighted-corank/proof.md) for the high-degree partition estimate. The result is asymptotic and leaves the intermediate finite coranks open.

## Reduction at the lower threshold $R_k$

Set $L=\log k$, $w=q-1$, $z=1/w$, $F(z)=-\log(1-z)$. By §1 of #6956 the least-modulus solutions of $z\exp(kF(z))=-1$ are the conjugate pair with upper solution $z_0=r_0 e^{i\theta_0}$, $r_0=1/R_k\sim L/k$, $\theta_0\sim\pi/L$. Indeed modulus gives $k\Re F(z_0)=\log(1/r_0)$ and phase gives $\theta_0+k\Im F(z_0)=\pi$.

Any graph with $\rho\ge R_k$ must have two nonadjacent vertices with at least $k$ common neighbors. To detail the threshold shift from §§3–5 of #6956, take an outer zero and split degrees at $D=\lfloor k/L^6\rfloor$. Those sections through (6) apply unchanged with lower bound $R_k$ since they use only $|w|\ge(1-o(1))k/L$ up to that point. In brief the $O(L^6)$ high vertices admit a color-partition expansion. Terms of rank at least two total at most $k^{-1+o(1)}$ by absolute values. One pair has $a\sim k$ common low neighbors and all other pairs have $o(k)$, hence are negligible. Its equal-color multiplier must be nonzero, so it is a nonedge. With $d=k+1-a$, separating degree-two neighbors from the at most $2d$ with higher degree gives
$$
                -1=z\exp(aF(z)+E),\qquad |E|=o(d/k).
$$
Indeed #6956 (6) costs $o(d/(|w|L))$ with $|w|\sim k/L$, and the replacement of $1/w$ on the exceptional vertices adds $O(d/|w|^2)$. The bound is uniform even for bounded positive $d$.

If $d\ge2$, the deficit $k-a=d-1\ge d/2$. Conjugate so $\theta=\arg z\in[0,\pi]$. For $\theta\ge\theta_0$ and $|z|\le r_0$, $\Re F(z)\le\Re F(z_0)$ by the modulus of $1-z$ and radial monotonicity at $\theta_0$. The missing real exponent is at least $(d-1)\Re F(z_0)$, larger than the error. For $\theta\le\theta_0$ we have $0\le\Im F(z)\le\Im F(z_0)$ by monotonicity in both coordinates on that sector. The absolute phase is then below $\pi$ since $(d-1)\Im F(z_0)\sim(d-1)\pi/k$. Both cases contradict the equation. This proves the reduction.

The subgraph $K_{2,k}$ costs corank $k-1$. After contracting it, the one remaining cycle allowance gives either a separate cycle, a cycle attached at a single vertex, possibly by a stem, or a path between two distinct vertices of the subgraph. Indeed outside the contracted vertex there are no leaves, so any branches off a unique cycle can only form the path to that vertex. The case of no extra cycle has radius $R_k$. A separate or singly attached cycle adds only radius one by the cycle formula and one-vertex product rule. A path joining a hub and a common neighbor has endpoints already forced different and contributes a fixed-different path count, with no roots at $|w|>1$ by the transfer formula below. A direct hub edge precludes the dominant pair. A two-step hub path gives the first core, strictly above the second by Eriksson's theorem.


## The two competing paths

A path of length $\ell$ with fixed endpoint colors has count $w^\ell[1+s(q\delta-1)]/q$, where $s=(-z)^\ell$ and $\delta$ tests equality. This follows by diagonalizing the off-diagonal all-ones matrix. Divide the equal-hub contribution by the different-hub contribution. At $|w|$ large the new zero equation is $-1=z\exp(kF(z))H(z)$. There are two possibilities:

* Hub path $\ell\ge3$: $H=(1+ws)/(1-s)$, $m=\ell-1$, $\sigma=(-1)^\ell$.
* Common-neighbor path $\ell\ge1$: $H=(1+s/w)/(1+2s/(w-1))$, $m=\ell+1$, $\sigma=(-1)^{\ell+1}$. Indeed the two endpoint colors are independently chosen from $w$ or $w-1$ colors before the path is added, so the two conditional averages of $q\delta-1$ are $1/w$ and $2/(w-1)$.

For each $m\ge2$ there is one positive and one negative sign. Uniformly for all these paths near zero,
$$
                 \log H(z)=\sigma z^m+O(|z|^{m+1}).
$$

### Ordering even exponentially small differences

For any upper-half solution with $r=|z|\le r_0$, modulus gives
$kr\cos\theta\ge kr_0\cos\theta_0-O(kr_0^2)$.
Thus $\theta\le(1+o(1))\theta_0$, since $r_0=o(\theta_0^2)$. The only possible odd multiple of $\pi$ in the phase is $\pi$, by $kr_0\theta_0\sim\pi$. With $G(z)=\operatorname{Log}z+kF(z)-i\pi$ we have $G(z)=-\log H(z)$. Along the segment to $z_0$ the real part of $G'$ is at least $k/2$. Integration shows $|z-z_0|\le C r_0^m/k$ with an absolute constant, even for arbitrarily long paths. Thus any improvement over $R_k$ is at most $O(r_0^{m-2}/k)$.

For $2\le m\le cL$, on the circle of radius $C' r_0^m/k$ about $z_0$ with sufficiently large constant $C'$, the log perturbation has size at most $(1+o(1))r_0^m$ uniformly since $m r_0^{m-1}/k=o(1)$. The linear term of $G$ dominates both this and the quadratic remainder, using $G'(z_0)=k(1+O(1/L))$ and $G''=O(k+r_0^{-2})$ there. Rouché gives one zero in the disk, taking $C'>C$ as well. Substitution gives
$$
 z-z_0=-\sigma z_0^m/k+O(r_0^m/(kL)),\qquad
 1/|z|-R_k=\frac{r_0^{m-2}}k\left(\sigma\cos((m-1)\theta_0)+O(1/L)\right).
$$
The cosine is bounded below by a positive constant depending on $c$. Only the positive signs improve the radius, and these improvements strictly decrease by order $r_0$ per rank. All subsequent indices, using the absolute estimate above, fall strictly below the last listed improvement. This proves the classification without an expansion of the baseline $R_k$ to exponentially many orders.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
