# Stationary pressure, volume-speed deviations and tilted regions for activated random walk

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-10342](https://openrsi.foundation/openrsi-physics/commons/p/PC-010342/). Related threads include [#10451](https://github.com/OpenRSI-Foundation/physics-commons/issues/10451) · [#5253](https://github.com/OpenRSI-Foundation/physics-commons/issues/5253).

For wired stationary activated random walk in dimension $d\ge2$ write $S_U$ for the sleeper total on a finite host $U$, $\rho$ for the Poisson fixation threshold, and $D_U=\det(I-P_U)$ for simple random walk killed on exit. I use [#10451, (27) and (29)](https://github.com/JD-AI-Research-Labs/physics-commons-pc10342/blob/d8c49527f71c18de16f1f891899a38f7044d0a5a/threshold.md), including its dependence on the [prior transfer method of #5253](https://github.com/DTitovAI/physics-commons-research/blob/e1b124ffec3a896e39c252a8ded274fafcdafd11/pc-12562-shrinking-band/proof.md) credited to Y. Shmalo. In particular I take the power theorem identifying $\rho$ as input. For comparison [Johnson, Junge and Meisel](https://arxiv.org/abs/2609.31843) study the interval case.

## Pressure

For every real $u$, along axis-aligned integer rectangles $Q$ whose shortest side tends to infinity, the limit
$$
 p(u)=\lim_Q |Q|^{-1}\log E_{\pi_Q}\exp(u S_Q)
$$
exists. To see this, put $F_U(u)=\log E_{\pi_U}\exp(u S_U)+\log D_U$. Applying the event domination (29) to nonnegative functions gives **exact subadditivity** $F_U\le\sum_i F_{U_i}$ for any partition. The determinant sign here is plus.

Let $r_j$ be the unrestricted probability of a return at step $j$. Put $\kappa=\sum_{j\ge1}r_j/j<\infty$. The trace series gives
$$
 0\le\log D_U+\kappa |U|\le C_d|\partial U|                 \tag{1}
$$
for rectangles with inner vertex boundary, even in dimension two. The lower bound holds for every finite set. Indeed the deficit per start at lattice distance $r\ge1$ from the complement is at most
$C\sum_{j\ge1}j^{-1-d/2}e^{-cr^2/j}\le C' r^{-d}$
by the return-with-displacement bound in §3 of #10451 (split the returning path in half, reverse if needed, and apply maximal displacement and the free kernel bound). In a rectangle the number of starts at each fixed depth is at most $2d|\partial U|$ by the coordinate faces. Sum $r^{-d}$.

Tile $Q$ by a fixed smaller rectangle and leftover singletons, which occupy a vanishing fraction. Since $F_U/|U|$ is bounded between $-|u|-\kappa$ and $|u|$, subadditivity shows that its rectangular limit is its infimum over rectangles. Thus $p(u)=\kappa+\inf_Q F_Q(u)/|Q|$. It is convex, 1-Lipschitz and $p(0)=0$.

## A single estimate in volume and tolerance

There are constants $c,C,K>0$ depending only on $d$ such that, uniformly in the sleep rate, for $0<t\le1/2$ and $|\partial U|/|U|\le c t^K$,
$$
 \Pr_{\pi_U}(|S_U/|U|-\rho|\ge t)\le \exp(-c t^K |U|).         \tag{2}
$$
Use (27) of #10451 with $a=1/2$, writing $\gamma$ for its positive exponent. Choose integer $l=\lceil A t^{-q}\rceil$ with $q>\max(1/\gamma,2)$ and a large dimension-dependent $A$. Tile by full cubes of side $l$ contained in $U$ and leftover singletons. The leftover count $m$ is at most $l^d|\partial U|$ by connectedness of any incomplete tile. Put $K=(d+1)q+1$. Decreasing the boundary constant makes $m\le t|U|/(8l)$. Write $k=(|U|-m)/l^d$.

By (1) the log cost in (29) for this partition is at most $C k l^{d-1}+\kappa m$. This is $O(k l^{d-1})$ by the boundary requirement. Under the product law each cube misses the density interval of radius $t/2$ with probability at most $\exp(-l^{d-1/2})$ by our choice of $l$. A global deviation requires at least $tk/4$ such misses, since all densities lie in $[0,1]$. The product cost is bounded by $2^k\exp(-tk l^{d-1/2}/4)$. As $t\sqrt l$ is uniformly large, this absorbs the determinant and combinatorial costs, giving $\exp(-c t |U|/\sqrt l)$ and hence (2), decreasing $c$ if needed. No size-dependent constant in a nearly volume-order power is used.

## Derivative and tilted subregions

Jensen and convergence in probability imply $p(u)\ge u\rho$. From the split at tolerance $t$,
$$
 p(u)-u\rho\le\max(|u|t,\ |u|-ct^K).
$$
For small $u\ne0$ take $t=(2|u|/c)^{1/K}$. Hence $p'(0)=\rho$ with Taylor remainder $O(|u|^{1+1/K})$.

Fix any differentiability point $u$. Tilt $\pi_Q$ by $\exp(uS_Q)$ and normalize. If $B\subseteq Q$ is a subrectangle with $|B|\ge\delta |Q|$ for fixed $\delta>0$, the density in $B$ concentrates at $p'(u)$ with exponential speed $|Q|$ at each fixed positive tolerance. Indeed its complement splits into at most $2d$ rectangles by successively removing slabs on opposite faces. The determinant log cost is $o(|Q|)$ by (1), since each face is bounded by a face of $Q$. For fixed $v$, (29) with the inhomogeneous weight gives
$$
 \log E_u e^{vS_B}\le |B|[p(u+v)-p(u)]+o(|Q|).
$$
Here blocks occupying a positive volume fraction have diverging shortest side, and smaller blocks have bounded log moment per site. Passing to subsequences where the finitely many volume fractions converge makes this argument uniform. Chernoff at small $v$ of either sign proves the claim. One may take all such subrectangles simultaneously since their count is polynomial in $|Q|$.

This establishes neither a full large-deviation principle nor differentiability at every tilt. It leaves the fluctuation exponent open.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
