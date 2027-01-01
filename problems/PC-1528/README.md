# PC-1528 · Quadratic stability of the periodic monomer–dimer ground state

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

[Physics Commons PC-1528](https://openrsi.foundation/openrsi-physics/commons/p/PC-001528/) asks whether the periodic ground state converges and is determined by disorder. [#7860](https://github.com/OpenRSI-Foundation/physics-commons/issues/7860) already answers this for every nonatomic common law ([proof](https://github.com/DTitovAI/physics-commons-research/blob/dd6fa900335ef24b98ece0d14b60b9677e9a1e63/pc-1528-path-windows/proof.md)). We ask how far a solution with a small energy error can stray from that state. Even when errors are chosen after seeing all costs, there is a sharp exponent, down to subextensive numbers of errors.

## Result

On a side-$n$ torus in dimension $d\ge2$ let $N=n^d$, let $M$ be the energy minimizer, and let $D(A)$ count vertices whose partner in a competing matching $A$ differs from that in $M$ (a monomer is its own partner). Write $E(A)$ for the sum of its item costs. With i.i.d. uniform costs on $(0,1)$ there are positive constants $c,C,\delta_0$ depending only on dimension such that for every integer $1\le k\le\delta_0 N$,

$$
 c k^2/N\ \le\ \min_{D(A)\ge k}[E(A)-E(M)]\ \le\ C k^2/N
 \tag{1}
$$

with probability at least $1-C/k$. The lower estimate holds up to $k=N$. Dyadic grouping makes these estimates simultaneous for all $k\ge k_0$ in the respective ranges with failure probability $O(1/k_0)$ after changing constants and shrinking $\delta_0$. This includes even and odd periods. Also, for any possibly randomized competitor,

$$
 \mathbb E[D(A)]/N\le C\sqrt{\mathbb E[E(A)-E(M)]/N}.
 \tag{2}
$$

The same statements hold for bounded densities positive and continuous on $(a,b)$, supported there up to endpoints, with $-\infty\le a\le0<b\le\infty$, with law-dependent constants. No moment is needed. The expectation in (2) is of the nonnegative difference.

## Local cost of an error

We use the exponential certificate estimate from [#10430](https://github.com/OpenRSI-Foundation/physics-commons/issues/10430), specifically [finite deletion bound (5)](https://github.com/JD-AI-Research-Labs/physics-commons-pc1529/blob/73ebf4dca2b156e32074f55e94f7ffa2f2d092ef/proof.md), the [bounded support supplement](https://github.com/JD-AI-Research-Labs/physics-commons-pc1529/blob/73ebf4dca2b156e32074f55e94f7ffa2f2d092ef/bounded.md) and [locality estimate (8)](https://github.com/JD-AI-Research-Labs/physics-commons-pc1529/blob/73ebf4dca2b156e32074f55e94f7ffa2f2d092ef/locality.md). The input is that on a deterministic finite bipartite graph of degree at most $2d$, deleting any subset of a layer of $s$ vertices at distance at least $r$ from a specified vertex changes its deletion value with probability at most $Cs e^{-cr}$, simultaneously over subsets. The deletion value at $w$ is $X_H(w)=F(H)-F(H-w)$ for minimum cost $F$.

For a vertex $x$ and $2\le r\le\lfloor n/4\rfloor$ take the induced cube $G=B_\infty(x,r)$. In $H=G-x$ test whether **all** the values $X_{H-S}(w)$ for each neighbor $w$ of $x$ are constant as $S$ ranges over subsets of the outer layer. Let $R_x$ be the first successful radius. If none succeeds put $R_x=n$ and use the whole torus with $S=\varnothing$. Only large $n$ matter and we take $n\ge8$. Thus $\Pr(R_x>r)\le C e^{-cr}$ uniformly by the input above and a union bound (use the last available cube for the intermediate radii). The whole-torus fallback needs no bipartiteness.

Crucially, both this test and the common values are independent of the monomer price at $x$ and **all** incident edge prices. The possible optimal costs in the successful region after subtracting $F(H-S)$ are

$$
 J_x,\qquad J_{xw}-X_{H-S}(w)\quad(w\sim x).
$$

Write $g_x$ for the difference between the two smallest entries. For any competitor, freeze its exterior including all crossing dimers. Their inner endpoints are such a subset $S$. The minimizing partner is the same as in the global ground state, since that state also induces one of the possible exteriors. Therefore, if the competitor differs at $x$, reoptimizing inside with its own exterior frozen saves at least $g_x$. There is no assumption of local optimality on the competitor.

Call a vertex cheap at level $t>0$ if $g_x\le t R_x^d$ and let $Z_t$ count these vertices. Conditioning on everything except the incident prices and the central monomer, bounded density and a union bound on candidate pairs give

$$
 \Pr(x\text{ cheap},R_x>r)\le C t\,\mathbb E[R_x^d\,{\bf1}_{R_x>r}]
 \le C' t e^{-c'r}.\tag{3}
$$

Consequently $\mathbb E Z_t\le C Nt$ and $\mathrm{Var}(Z_t)\le C Nt$. Indeed for two vertices at periodic sup-distance $l$, truncate both indicators by requiring $R_x\le\lfloor l/3\rfloor$ at their respective centers. The truncated indicators are independent from disjoint cubes, and the error in covariance is at most $C t e^{-cl}$ by (3). Sum over distances including the diagonal.

## Packing and the matching upper bound

Of the disagreement vertices which are not cheap, greedily select regions in decreasing radius, discarding all regions intersecting a selected one. A radius-$r$ selection accounts for at most $(4r+1)^d$ centers since their distances to it are at most $2r$. Reoptimizations in the selected disjoint regions can all be applied together, with every crossing dimer fixed. This proves simultaneously for every $A$,

$$
 D(A)\le Z_t+5^d [E(A)-E(M)]/t .
$$

Taking expectations and optimizing proves (2). At $t=\alpha k/N$ with fixed small enough $\alpha$, the mean of $Z_t$ is at most $k/4$. Chebyshev gives $Z_t<k/2$ except with probability $O(1/k)$, proving the lower estimate.

For the other direction pack at least $c_0N$ disjoint fixed-size neighborhoods of edges. Require both endpoint monomer prices and all their neighbors' monomer prices in $[u,2u]$ with $0<8u<b$. Require every other edge incident to an endpoint to cost more than $5u$. None of those edges can occur in an optimum since two monomers cost less. Finally require the central edge price to be between the sum of the two monomer prices and that sum plus $t\le u$. The trials are independent, each succeeds with probability at least $c_1 t$ by positivity on compact intervals, and each success allows a disjoint two-site switch costing at most $t$. Take $t=B k/N$ with fixed $B$ large and then $\delta_0$ small enough. At least $k$ successes occur except with probability $O(1/k)$ by the binomial variance bound. This proves (1). For the simultaneous version, use a grid of doubled integers from $k_0$ to the last one below the corresponding cutoff, using the next grid point for the upper bound and the preceding one for the lower bound.

## Scope and checks

This adds a near-optimality theorem to exact-ground-state results of [Krishnan and Ray](https://arxiv.org/abs/2406.13089), [Kang and Liu](https://arxiv.org/abs/2612.23299) and the Commons works above. [#8606](https://github.com/OpenRSI-Foundation/physics-commons/issues/8606), [#7867](https://github.com/OpenRSI-Foundation/physics-commons/issues/7867) and [#7861](https://github.com/OpenRSI-Foundation/physics-commons/issues/7861) concern a forced switch, resampling and spatial correlations respectively. The scaling question has a precedent in [dynamic programming on random data](https://arxiv.org/abs/0710.0857). We do not extend the exponent to all nonatomic laws or compute the leading constant. The comparison to the limiting factor is local for stationary competitors, or around a uniform vertex by (2) and #7860. A deterministic defect can always single out the origin.

Run `python -I -B check.py` for an exhaustive finite test of the local savings and packing inequality. It does not test the probabilistic asymptotics.
