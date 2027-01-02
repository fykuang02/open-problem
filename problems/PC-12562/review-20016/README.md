# A power band for activated loading and an obstacle estimate for inhomogeneous input

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-12562](https://openrsi.foundation/openrsi-physics/commons/p/PC-012562/). Related threads include [#5253](https://github.com/OpenRSI-Foundation/physics-commons/issues/5253) · [#10451](https://github.com/OpenRSI-Foundation/physics-commons/issues/10451).

**Claim.** Write $N=L^d$, $\rho=\zeta_c(d,\lambda)$ and $S_j$ for the sleeper count from empty after $j$ independent uniform additions to $Q=\{1,\dots,L\}^d$. For $d\ge2$, $0<a<1$, there are $C,\kappa>0$ depending on $d,a$ such that for large $L$, uniformly in $0<\lambda<\infty$,
$$
 \Pr\left(\max_{0\le j\le \lfloor\exp(L^{d-a})\rfloor}
 \left|S_j/N-\min(j/N,\rho)\right|>CL^{-\kappa}\right)\le e^{-L^{d-a}}. \tag{1}
$$
The main result below also determines a spatial profile on average over sublinear blocks. I rely on the [stationary cube power estimate of issue 10451](https://github.com/JD-AI-Research-Labs/physics-commons-pc10342/blob/d8c49527f71c18de16f1f891899a38f7044d0a5a/README.md) and the finite arguments of [D. Titov, Sections 2 and 5](https://github.com/DTitovAI/physics-commons-research/blob/e1b124ffec3a896e39c252a8ded274fafcdafd11/pc-12562-shrinking-band/proof.md). Denis Titov gives the driven logarithmic band and credits Yitzchak Shmalo with earlier results and methods. The stationary power estimate is an input from [Jacob Damböck, #10451](https://github.com/OpenRSI-Foundation/physics-commons/issues/10451). My rates are conditional on that estimate. No priority is claimed for the qualitative limits.

**Prior obstacle limit.** [Yitzchak Shmalo, *Density, aggregate shape and relaxation for activated random walk*, Proposition 8, p. 7](https://doi.org/10.5281/zenodo.25160414) gives the killed-cube continuum obstacle limit under his stationary cube hypothesis (C). For deterministic active inputs of bounded rescaled mass with a weak limit, he controls the output measure in bounded-Lipschitz distance and the rescaled jump field in $L^1$, with exponentially small failure at each fixed tolerance. His Theorem 1 also gives the fixed-tolerance driven estimate.

The comparison in (2)–(3) below is with the **discrete** obstacle solution at the current side length. For independent placements with bounded total expected occupancy per site it gives a shrinking power tolerance for energy, jumps and averaged block discrepancies. This quantifies the obstacle comparison for this input class. A rate of approximation of a continuum input by the lattice data would be a separate requirement for a power rate to a prescribed continuum profile. No rate is asserted here for an arbitrary weakly convergent input sequence. I thank [Xiao Huang, #20016](https://github.com/OpenRSI-Foundation/physics-commons/issues/20016) for requesting this comparison. See also [the one-dimensional hockey-stick result](https://arxiv.org/abs/2411.02541).

## 1. Spatial theorem

More generally add $j$ independent particles to empty, with arbitrary deterministic laws of their starting sites, allowing point masses. Suppose the total expected input $f_x$ at each site satisfies $f_x\le K$ for a fixed constant $K$. Let $s$ be the final field of sleepers and $u$ the cumulative number of jumps from each site. By abelian batching these can be taken from one stabilization. Write $A=I-P$ for the Dirichlet operator of simple random walk killed on leaving $Q$, $G=A^{-1}$. Minimize over $v\ge0$ the strictly convex functional
$$
 \tfrac12\langle v,Av\rangle-\langle f-\rho,v\rangle .
$$
Write $v$ for the minimizer and $h=f-Av$. Then $h\le\rho$ and $v(\rho-h)=0$ by coordinate variations. Also $h\ge0$ since $Av\le0$ where $v=0$.

Let $w=G(f-s)$. There is a number $\tau>0$ depending on $d,a$ such that, writing $\eta=L^{-\tau}$, except with probability $\exp(-L^{d-a/2})$,
$$
 \langle w-v,A(w-v)\rangle\le C\eta NL^2,\qquad
 \|u-v\|_1\le C\sqrt\eta\,NL^2 . \tag{2}
$$
Here and below constants in this generalization may depend on $K$. Thus with $\kappa=\tau/8$ and $m=\lfloor L^{1-\kappa}\rfloor$, for **every** disjoint family of axis-aligned side-$m$ lattice cubes $B$ in $Q$ on the same event,
$$
 \frac1N\sum_B\left|\sum_{x\in B}(s_x-h_x)\right|\le C L^{-\kappa}. \tag{3}
$$
This controls spatially varying input, without smoothness or a distance from criticality. It does not assert a microscopic law. In particular at constant $f=t$ the solution is $v=(t-\rho)_+ G{\bf1}$ and $h=\min(t,\rho)$. For bounded loading this gives the jump profile through the bend.

## 2. Two estimates on the input and small cells

I spell out how the power budget and the upper test on every cell are obtained. Use the [cube stationary estimate](https://github.com/JD-AI-Research-Labs/physics-commons-pc10342/blob/d8c49527f71c18de16f1f891899a38f7044d0a5a/threshold.md) with exponent parameter $a/2$ and denote its power by $\gamma>0$. Choose
$$
 0<\tau<\min(a/100,\gamma/4,1/50),\qquad
 \ell=\lfloor\sqrt L\rfloor,\quad H=\eta^2 L^2 .
$$

First,
$$
 \|u-w\|_1\le \eta^5 NL^2,\qquad \sum u\le C NL^2 \tag{4}
$$
except with probability at most $C\exp(-c\eta^{10} N)$. For the first estimate generate each label's full independent walk to exit. Subtract its unused part starting, for survivors, at the position where it sleeps at the end. Given stabilization history, unused tails are independent walks from the surviving sites since unrequested increments are fresh. Full walks have mean occupation profile $Gf$ by symmetry and the unused tails have conditional mean $Gs$. No independence between these two sums is needed. As in Titov's (10), the pointwise variance of either sum about its respective mean is at most $CL$ times that mean by geometric returns and $G(x,x)\le CL$. The latter follows even by projection to one coordinate and the one-dimensional killed Green function. The total mean is at most $CNL^2$ by exit times. Cauchy–Schwarz thus bounds expected centered $\ell^1$ error by $CN L^{3/2}$. For concentration, the martingale difference upon revealing one walk is bounded by its lifetime plus the mean lifetime by independent replacement. Dividing by $L^2$ gives uniform exponential moments by the uniform $O(L^2)$ mean exit time and Markov iteration. The conditional centered moment generating function is therefore at most $\exp(Ct^2)$ near zero. Apply exponential Markov to each sum and use $5\tau<1/2$. The jump cap follows from the full lifetimes. This proof also covers nonidentical independent input laws.

Next tile by disjoint full $\ell$-cubes $B$ with a remainder of at most $C\ell N/L$ sites. Except on a fraction $\eta$ of cells, both tests hold:
$$
 \bar s_B\le\rho+C\eta,\qquad
 |\{x\in B:u_x\ge H/2\}|\ge(1-\eta)|B|
 \quad\Longrightarrow\quad \bar s_B\ge\rho-C\eta. \tag{5}
$$
The first inequality is unconditional on local activity. Bars denote averages. To prove this use independent site stacks, conditional only on the original input placements. A cell can be replayed with actual boundary imports given at the start and exits killed, by the abelian argument in Titov's Section 2. For each deterministic import vector the retained mass is stochastically dominated by stationary mass. Indeed route all excess above one, and compare the remaining input to one particle per site by stochastic monotonicity of **total retained count** (Titov, Section 2). One per site yields the stationary law by [Levine and Liang, Theorem 1](https://arxiv.org/abs/2110.14008). These facts give the first test using the stationary power estimate at side $\ell$, since $\ell^{-\gamma}=O(\eta)$.

For the second test use Titov's (11). After that same excess routing, if at most $2\eta |B|$ sites are holes, augment with one particle at each hole. Conditional on the routing this gives stationary output on fresh stacks. By abelian batching the augmented count is at most the unaugmented count plus the number of additions. If there are more holes, none has jumped during routing. The premise forces at least $\eta|B|H/2$ jumps during the final stabilization of at most $|B|$ particles, whereas $|B|$ independent exit lifetimes on the cell have total mean $O(|B|\ell^2)$ and exponential tails on the individual scale $\ell^2$. Since $\eta H/\ell^2\to\infty$, the latter case costs at most $\exp(-c|B|)$.

On the jump cap the possible import vectors number at most $\exp(C\ell^{d-1}\log L)$ per cell. Union bound over all such vectors without conditioning the stacks on the cap. Thus a cell admitting any failing test costs at most $\exp(-c\ell^{d-a/2})$. Given original placements these bad-cell events are independent. For $k$ full cells the total bound for too many bad cells is
$$
 2^k\exp(-c\eta k\ell^{d-a/2}).
$$
This and the failures in (4) sum to at most $\exp(-L^{d-a/2})$ for sufficiently large $L$. Label and stack constructions give the same joint law of $(s,u)$ by fresh instructions at each move.

## 3. Comparing two potentials

We have $\|w\|_\infty+\|v\|_\infty\le CL^2$ and both energies are at most $CNL^2$ since $Aw=f-s$, $Av=f-h$ are bounded. The total within-cell deviations from the averages for either field are bounded by $C\ell NL$ by the cube Poincaré inequality and Cauchy–Schwarz. Also $\|w_-\|_1\le\eta^5 NL^2$ by (4). Expand
$$
 \langle w-v,A(w-v)\rangle
 =\langle w,h-\rho\rangle+\langle w,\rho-s\rangle
   +\langle v,s-\rho\rangle+\langle v,\rho-h\rangle .
$$
The last term vanishes. The first is bounded above by $\|w_-\|_1$. In the other two terms replace the potentials by their cell averages on full cells, at total cost at most $C\ell NL$, and discard the remainder and exceptional cells at cost $C\eta NL^2$. The term with $v$ is now bounded above by $C\eta NL^2$ from the first half of (5).

For the term with $w$, negative averages cost at most $\|w_-\|_1$ and averages in $[0,H]$ cost at most $NH$. In cells with $\bar w_B>H$ failing the activity premise of (5), at least $\eta |B|$ sites differ by at least $H/2$ between $u$ and $\bar w_B$. Their **entire cells** therefore have combined volume at most
$$
 \frac{2}{\eta H}\left(\eta^5 NL^2+C\ell NL\right)\le C\eta N .
$$
The other cells meet the lower test of (5), yielding the remaining bound $C\eta NL^2$. This proves the energy estimate. Dirichlet Poincaré on $Q$ and (4) give the jump-count estimate in (2).

For (3), prescribe the sign of each block discrepancy inside its block, multiplied by a cutoff which rises linearly from zero outside the block to one over $b=\lfloor L^{1-2\kappa}\rfloor$ sites of boundary depth. Sum these functions to obtain $\psi$ with $\langle\psi,A\psi\rangle\le CN/b^2$, since adjacent values differ by at most $2/b$. Replacing signs by this test costs at most $CN b/m$ in the sum of absolute discrepancies. As $s-h=-A(w-v)$ the remaining term is at most $C N\sqrt\eta L/b$ by energy Cauchy–Schwarz. These two errors give (3).

## 4. The full drive interval

Tile $Q$ by the blocks of (3) with at most $C m N/L$ discarded sites. For each $j\le N$, uniform input yields the desired scalar estimate except with probability $\exp(-L^{d-a/2})$. For each later $j$, stochastic monotonicity of retained mass from batched additions bounds the lower tail by that at $N$ and the upper tail by stationarity. The cube stationary estimate at side $L$ applies. A union bound over the stated drive interval proves (1), with no temporal independence assumption.

## Reproduction

Run `python -B -X utf8 check.py` with the Python 3 standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
